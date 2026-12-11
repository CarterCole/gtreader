use crate::error::IoContext;
use crate::record::{Record, parse_line};
use crate::region::norm_chrom;
use crate::{Error, Header, Region, Result, SampleFilter};
use noodles::bgzf;
use noodles::bgzf::io::Seek as _;
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::thread::JoinHandle;

/// Container format of the input, detected from its first bytes (not its name).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// Uncompressed VCF.
    Vcf,
    /// VCF compressed with plain gzip (not seekable).
    Gzip,
    /// VCF compressed with BGZF (`bgzip`), the usual `.vcf.gz`.
    Bgzf,
    /// BGZF-compressed BCF.
    Bcf,
}

const DEFAULT_BATCH_BYTES: usize = 16 << 20;

/// Options for opening a [`Reader`]. Create with [`Reader::builder`].
#[derive(Clone, Debug)]
pub struct ReaderBuilder {
    threads: Option<usize>,
    decompress_threads: Option<usize>,
    region: Option<Region>,
    samples: SampleFilter,
    batch_bytes: usize,
    use_index: bool,
    ploidy: u8,
}

impl Default for ReaderBuilder {
    fn default() -> Self {
        ReaderBuilder {
            threads: None,
            decompress_threads: None,
            region: None,
            samples: SampleFilter::all(),
            batch_bytes: DEFAULT_BATCH_BYTES,
            use_index: true,
            ploidy: 2,
        }
    }
}

impl ReaderBuilder {
    /// Total thread budget. Without this the reader parses on rayon's global pool
    /// and decompresses with one BGZF worker per core.
    ///
    /// With `threads(n)` the reader builds its own parse pool and splits `n` between
    /// it and BGZF decompression (a quarter for decompression, at least one; see
    /// [`decompress_threads`](Self::decompress_threads) to set the split). One more
    /// light thread feeds the pipeline.
    pub fn threads(mut self, n: usize) -> Self {
        self.threads = Some(n.max(1));
        self
    }

    /// Number of BGZF decompression workers (default: a quarter of [`threads`](Self::threads), at least one).
    /// With `threads(n)` set, the parse pool gets the remaining `n - k` threads (at least one).
    pub fn decompress_threads(mut self, k: usize) -> Self {
        self.decompress_threads = Some(k.max(1));
        self
    }

    /// Only return records in `region`. A BGZF VCF or BCF with a `.tbi` or `.csi`
    /// index next to it (`file.vcf.gz.tbi`, `file.bcf.csi`, ...) is read from the
    /// first indexed block of the region; anything else is streamed and filtered.
    pub fn region(mut self, region: Region) -> Self {
        self.region = Some(region);
        self
    }

    /// Which samples to keep (default: all).
    pub fn samples(mut self, filter: SampleFilter) -> Self {
        self.samples = filter;
        self
    }

    /// Approximate uncompressed bytes per batch (default 16 MiB). Larger batches
    /// parallelize better; smaller ones use less memory.
    pub fn batch_bytes(mut self, n: usize) -> Self {
        self.batch_bytes = n.max(1);
        self
    }

    /// Allele slots per sample (default 2). Calls with fewer alleles are padded
    /// with [`ABSENT`](crate::ABSENT); a call with more is an error. Use 1 for
    /// haploid-only data (mitochondria, bacteria) to halve the genotype memory, and
    /// the largest ploidy in the file for polyploid data. Ploidies 1 to 4 have
    /// specialised parsers; higher ones work at somewhat lower speed.
    pub fn ploidy(mut self, n: u8) -> Self {
        self.ploidy = n.max(1);
        self
    }

    /// Use a `.tbi`/`.csi` index for region queries when one exists (default true).
    pub fn use_index(mut self, yes: bool) -> Self {
        self.use_index = yes;
        self
    }

    /// Open a VCF (plain, gzip or BGZF) or a BGZF-compressed BCF.
    pub fn open(self, path: impl AsRef<Path>) -> Result<Reader> {
        Reader::open_with(path.as_ref(), self)
    }
}

/// Streaming reader of VCF/BCF records in batches, parsed in parallel.
///
/// A background thread decompresses and cuts the input into line-aligned chunks
/// while the previous chunk is parsed on a rayon pool. Records come out in file order.
///
/// ```no_run
/// use gtreader::{Reader, Region, SampleFilter};
/// let mut reader = Reader::builder()
///     .threads(8)
///     .region(Region::parse("22:16050000-17000000")?)
///     .samples(SampleFilter::include(["HG00096", "HG00097"]))
///     .open("ALL.chr22.phase3.vcf.gz")?;
/// while let Some(batch) = reader.next_batch()? {
///     for rec in &batch {
///         let (a, b) = rec.genotype(0);
///         println!("{}:{} {a}{}{b}", rec.chrom, rec.pos, if rec.phased[0] { '|' } else { '/' });
///     }
/// }
/// # Ok::<(), gtreader::Error>(())
/// ```
pub struct Reader {
    header: Header,
    kept: Vec<String>,
    keep: Vec<Option<u32>>,
    format: Format,
    region: Option<Region>,
    used_index: bool,
    pool: Option<rayon::ThreadPool>,
    rx: Option<mpsc::Receiver<io::Result<Vec<u8>>>>,
    feeder: Option<JoinHandle<()>>,
    seen_region_chrom: bool,
    done: bool,
    n_lines: u64,
    ploidy: u8,
    path: PathBuf,
}

impl Reader {
    /// Options for opening a reader.
    pub fn builder() -> ReaderBuilder {
        ReaderBuilder::default()
    }

    /// Open with default options: all samples, whole file, rayon's global pool.
    pub fn open(path: impl AsRef<Path>) -> Result<Reader> {
        ReaderBuilder::default().open(path)
    }

    fn open_with(path: &Path, opts: ReaderBuilder) -> Result<Reader> {
        let (parse_threads, bgzf_threads) = match (opts.threads, opts.decompress_threads) {
            (Some(n), Some(k)) => (Some(n.saturating_sub(k).max(1)), k),
            (Some(n), None) => {
                let k = n.div_ceil(4);
                (Some((n - k).max(1)), k)
            }
            (None, Some(k)) => (None, k),
            (None, None) => (None, std::thread::available_parallelism().map_or(4, |n| n.get())),
        };
        let bgzf_threads = NonZero::new(bgzf_threads.max(1)).unwrap();
        let pool = match parse_threads {
            Some(n) => Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .thread_name(|i| format!("gtreader-parse-{i}"))
                    .build()
                    .map_err(|e| Error::Io { context: "building thread pool".into(), source: io::Error::other(e) })?,
            ),
            None => None,
        };

        let format = sniff(path)?;
        let region = opts.region;
        let mut used_index = false;
        let shown = path.display().to_string();
        let (header, src): (Header, Box<dyn BufRead + Send>) = match format {
            Format::Vcf => {
                let mut r = BufReader::with_capacity(1 << 20, File::open(path).ctx(|| format!("opening {shown}"))?);
                let h = Header::parse(&read_header_text(&mut r, &shown)?)?;
                (h, Box::new(r))
            }
            Format::Gzip => {
                let f = File::open(path).ctx(|| format!("opening {shown}"))?;
                let mut r = BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f));
                let h = Header::parse(&read_header_text(&mut r, &shown)?)?;
                (h, Box::new(r))
            }
            Format::Bgzf => {
                let f = File::open(path).ctx(|| format!("opening {shown}"))?;
                let mut r = BufReader::with_capacity(
                    1 << 20,
                    bgzf::io::MultithreadedReader::with_worker_count(bgzf_threads, f),
                );
                let h = Header::parse(&read_header_text(&mut r, &shown)?)?;
                let seek = match (&region, opts.use_index) {
                    (Some(rg), true) => index_seek(path, rg, None)?,
                    _ => None,
                };
                let src: Box<dyn BufRead + Send> = match seek {
                    Some(Some(vp)) => {
                        let mut inner = r.into_inner();
                        inner.seek_to_virtual_position(vp).ctx(|| format!("seeking in {shown}"))?;
                        used_index = true;
                        Box::new(BufReader::with_capacity(1 << 20, inner))
                    }
                    Some(None) => {
                        used_index = true;
                        Box::new(io::empty())
                    }
                    None => Box::new(r),
                };
                (h, src)
            }
            Format::Bcf => {
                let (h, src, used) = open_bcf(path, bgzf_threads, region.as_ref().filter(|_| opts.use_index))?;
                used_index = used;
                (h, src)
            }
        };

        let mut keep = Vec::with_capacity(header.samples.len());
        let mut kept = Vec::new();
        for s in &header.samples {
            if opts.samples.keeps(s) {
                keep.push(Some(kept.len() as u32));
                kept.push(s.clone());
            } else {
                keep.push(None);
            }
        }

        let (tx, rx) = mpsc::sync_channel(1);
        let batch_bytes = opts.batch_bytes;
        let feeder = std::thread::Builder::new()
            .name("gtreader-feed".into())
            .spawn(move || feed(src, tx, batch_bytes))
            .ctx(|| "spawning reader thread".into())?;

        Ok(Reader {
            header,
            kept,
            keep,
            format,
            region,
            used_index,
            pool,
            rx: Some(rx),
            feeder: Some(feeder),
            seen_region_chrom: false,
            done: false,
            n_lines: 0,
            ploidy: opts.ploidy,
            path: path.to_path_buf(),
        })
    }

    /// The parsed header (with all samples, before filtering).
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Kept sample names, in output order (header order).
    pub fn samples(&self) -> &[String] {
        &self.kept
    }

    /// The detected input format.
    pub fn format(&self) -> Format {
        self.format
    }

    /// The region filter, if any.
    pub fn region(&self) -> Option<&Region> {
        self.region.as_ref()
    }

    /// True if an index was used to jump to the region.
    pub fn used_index(&self) -> bool {
        self.used_index
    }

    /// Allele slots per sample in every record (see [`ReaderBuilder::ploidy`]).
    pub fn ploidy(&self) -> u8 {
        self.ploidy
    }

    /// Record lines read so far, including lines outside the region.
    pub fn lines_read(&self) -> u64 {
        self.n_lines
    }

    /// Next batch of records, in file order, or `None` at the end. Batches are never empty.
    pub fn next_batch(&mut self) -> Result<Option<Vec<Record>>> {
        loop {
            if self.done {
                return Ok(None);
            }
            let Some(rx) = &self.rx else { return Ok(None) };
            let buf = match rx.recv() {
                Ok(Ok(b)) => b,
                Ok(Err(e)) => {
                    self.finish();
                    return Err(Error::Io { context: format!("reading {}", self.path.display()), source: e });
                }
                Err(_) => {
                    self.finish();
                    return Ok(None);
                }
            };
            let (out, stop) = self.parse_chunk(&buf)?;
            if stop {
                self.finish();
            }
            if !out.is_empty() {
                return Ok(Some(out));
            }
        }
    }

    fn parse_chunk(&mut self, buf: &[u8]) -> Result<(Vec<Record>, bool)> {
        let mut lines: Vec<&[u8]> = Vec::with_capacity(1024);
        let tail = (!buf.is_empty() && buf.last() != Some(&b'\n')).then_some(buf.len());
        let mut start = 0;
        for nl in memchr::memchr_iter(b'\n', buf).chain(tail) {
            let l = &buf[start..nl];
            start = nl + 1;
            let l = l.strip_suffix(b"\r").unwrap_or(l);
            if !l.is_empty() && l[0] != b'#' {
                lines.push(l);
            }
        }
        self.n_lines += lines.len() as u64;
        let n_out = self.kept.len();
        let ploidy = self.ploidy;
        let keep = &self.keep;
        let region = &self.region;
        let work = || -> Vec<Result<Option<Record>>> {
            lines
                .par_iter()
                .with_min_len(32)
                .map(|l| {
                    if let Some(rg) = region {
                        // cheap pre-filter on CHROM/POS before decoding genotypes
                        let (c, p) = chrom_pos(l);
                        if !rg.contains(c, p) {
                            return Ok(None);
                        }
                    }
                    parse_line(l, keep, n_out, ploidy).map(Some)
                })
                .collect()
        };
        let recs = match &self.pool {
            Some(p) => p.install(work),
            None => work(),
        };
        let mut out = Vec::with_capacity(recs.len());
        for r in recs {
            if let Some(rec) = r? {
                out.push(rec);
            }
        }
        // Records are sorted by position within a chromosome, so stop once a line is
        // past the region's end. After an index seek the file is also known to keep
        // each chromosome contiguous, so leaving the region's chromosome ends it too.
        let mut stop = false;
        if let Some(rg) = region {
            for l in &lines {
                let (c, p) = chrom_pos(l);
                if rg.same_chrom(c) {
                    self.seen_region_chrom = true;
                    if p > rg.end {
                        stop = true;
                        break;
                    }
                } else if self.used_index && self.seen_region_chrom {
                    stop = true;
                    break;
                }
            }
        }
        Ok((out, stop))
    }

    /// Read everything that is left into one vector.
    pub fn read_all(&mut self) -> Result<Vec<Record>> {
        let mut all = Vec::new();
        while let Some(b) = self.next_batch()? {
            all.extend(b);
        }
        Ok(all)
    }

    fn finish(&mut self) {
        self.done = true;
        self.rx = None; // the feeder sees a closed channel and exits
        if let Some(h) = self.feeder.take() {
            let _ = h.join();
        }
    }
}

impl Drop for Reader {
    fn drop(&mut self) {
        self.finish();
    }
}

impl Iterator for Reader {
    type Item = Result<Vec<Record>>;
    fn next(&mut self) -> Option<Self::Item> {
        self.next_batch().transpose()
    }
}

impl std::fmt::Debug for Reader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Reader")
            .field("path", &self.path)
            .field("format", &self.format)
            .field("samples", &self.kept.len())
            .field("region", &self.region)
            .field("ploidy", &self.ploidy)
            .field("used_index", &self.used_index)
            .finish_non_exhaustive()
    }
}

#[inline]
fn chrom_pos(line: &[u8]) -> (&str, u32) {
    let mut it = line.splitn(3, |&b| b == b'\t');
    let c = std::str::from_utf8(it.next().unwrap_or(b"")).unwrap_or("");
    let p = it.next().and_then(|x| std::str::from_utf8(x).ok()).and_then(|x| x.parse().ok()).unwrap_or(0);
    (c, p)
}

/// Background thread: read `src` into chunks of about `batch_bytes` that end on a newline.
fn feed(mut src: Box<dyn BufRead + Send>, tx: mpsc::SyncSender<io::Result<Vec<u8>>>, batch_bytes: usize) {
    let mut pending: Vec<u8> = Vec::new();
    let mut want = batch_bytes;
    loop {
        let mut buf = std::mem::take(&mut pending);
        buf.reserve(want.saturating_sub(buf.len()) + (1 << 16));
        let mut eof = false;
        while buf.len() < want {
            match src.fill_buf() {
                Ok([]) => {
                    eof = true;
                    break;
                }
                Ok(avail) => {
                    let n = avail.len().min(want - buf.len());
                    buf.extend_from_slice(&avail[..n]);
                    src.consume(n);
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
        }
        if !eof {
            match memchr::memrchr(b'\n', &buf) {
                Some(i) => {
                    pending = buf.split_off(i + 1);
                    want = batch_bytes;
                }
                None => {
                    // no complete line yet (a line longer than the batch): read more
                    want = buf.len() + 1;
                    pending = buf;
                    continue;
                }
            }
        }
        if (!buf.is_empty() && tx.send(Ok(buf)).is_err()) || eof {
            return;
        }
    }
}

fn sniff(path: &Path) -> Result<Format> {
    let shown = path.display();
    let mut f = File::open(path).ctx(|| format!("opening {shown}"))?;
    let mut buf = [0u8; 18];
    let mut n = 0;
    while n < buf.len() {
        let k = f.read(&mut buf[n..]).ctx(|| format!("reading {shown}"))?;
        if k == 0 {
            break;
        }
        n += k;
    }
    if n >= 2 && buf[0] == 0x1f && buf[1] == 0x8b {
        let is_bgzf = n >= 16 && buf[3] & 4 != 0 && buf[12] == b'B' && buf[13] == b'C';
        if is_bgzf {
            // peek at the decompressed magic to tell BCF from VCF
            let mut r = bgzf::io::Reader::new(File::open(path).ctx(|| format!("opening {shown}"))?);
            let mut m = [0u8; 3];
            r.read_exact(&mut m).ctx(|| format!("reading {shown}"))?;
            return Ok(if &m == b"BCF" { Format::Bcf } else { Format::Bgzf });
        }
        return Ok(Format::Gzip);
    }
    if n >= 3 && &buf[..3] == b"BCF" {
        return Err(Error::Unsupported(format!("{shown}: uncompressed BCF; compress it with bgzip")));
    }
    Ok(Format::Vcf)
}

fn read_header_text<R: BufRead>(r: &mut R, shown: &str) -> Result<String> {
    let mut text = String::new();
    loop {
        let mut line = String::new();
        let n = r.read_line(&mut line).ctx(|| format!("reading header of {shown}"))?;
        if n == 0 {
            break;
        }
        if !line.starts_with('#') {
            return Err(Error::Header(format!("{shown}: header ended without a #CHROM line")));
        }
        let is_chrom = line.starts_with("#CHROM");
        text.push_str(&line);
        if is_chrom {
            break;
        }
    }
    Ok(text)
}

/// Find the first BGZF virtual position for `region` using `<path>.tbi` or `<path>.csi`.
///
/// Tabix indexes carry their own sequence names. CSI indexes for BCF do not, so
/// `bcf_contigs` (the BCF header's contig names, in order) maps the name to an id.
/// Returns `Ok(None)` if there is no usable index (so the caller streams and filters),
/// `Ok(Some(None))` if the index says the region holds no records, and
/// `Ok(Some(Some(vp)))` with the position to seek to otherwise.
fn index_seek(
    path: &Path,
    region: &Region,
    bcf_contigs: Option<&[String]>,
) -> Result<Option<Option<bgzf::VirtualPosition>>> {
    use noodles::csi::binning_index::BinningIndex;
    let with_ext = |ext: &str| {
        let mut p = path.as_os_str().to_owned();
        p.push(ext);
        PathBuf::from(p)
    };
    let (tbi, csi) = (with_ext(".tbi"), with_ext(".csi"));
    let idx: Box<dyn BinningIndex> = if tbi.exists() {
        Box::new(noodles::tabix::fs::read(&tbi).ctx(|| format!("reading index {}", tbi.display()))?)
    } else if csi.exists() {
        Box::new(noodles::csi::fs::read(&csi).ctx(|| format!("reading index {}", csi.display()))?)
    } else {
        return Ok(None);
    };
    let want = norm_chrom(&region.chrom);
    let rid = match (idx.header(), bcf_contigs) {
        (Some(h), _) => {
            h.reference_sequence_names().iter().position(|n| norm_chrom(&String::from_utf8_lossy(n)) == want)
        }
        (None, Some(names)) => names.iter().position(|n| norm_chrom(n) == want),
        (None, None) => None,
    };
    let Some(rid) = rid else {
        // the chromosome is absent from the index, so the file has no records on it
        return Ok(Some(None));
    };
    let start = noodles::core::Position::try_from(region.start.max(1) as usize).expect("start >= 1");
    // CSI and tabix bins cover at most 2^29 with default settings; clamp open ends.
    let end = noodles::core::Position::try_from((region.end as usize).clamp(region.start.max(1) as usize, 1 << 29))
        .expect("end >= 1");
    match idx.query(rid, noodles::core::region::Interval::from(start..=end)) {
        Ok(chunks) => Ok(Some(chunks.iter().map(|c| c.start()).min())),
        Err(_) => Ok(None),
    }
}

/// Channel-backed reader so a background thread can turn BCF records into VCF text.
struct ChanReader {
    rx: mpsc::Receiver<io::Result<Vec<u8>>>,
    cur: Vec<u8>,
    off: usize,
}

impl Read for ChanReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let n = {
            let b = self.fill_buf()?;
            let n = b.len().min(out.len());
            out[..n].copy_from_slice(&b[..n]);
            n
        };
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for ChanReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.off >= self.cur.len() {
            match self.rx.recv() {
                Ok(Ok(v)) => {
                    self.cur = v;
                    self.off = 0;
                }
                Ok(Err(e)) => return Err(e),
                Err(_) => return Ok(&[]),
            }
        }
        Ok(&self.cur[self.off..])
    }
    fn consume(&mut self, n: usize) {
        self.off += n;
    }
}

/// Open a BGZF BCF: a background thread decodes records with noodles and writes
/// them as VCF text, which then goes through the same parser as VCF input.
fn open_bcf(
    path: &Path,
    workers: NonZero<usize>,
    region: Option<&Region>,
) -> Result<(Header, Box<dyn BufRead + Send>, bool)> {
    use noodles::vcf::variant::io::Write as _;
    let shown = path.display().to_string();
    let f = File::open(path).ctx(|| format!("opening {shown}"))?;
    let mut reader = noodles::bcf::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(workers, f));
    let vh = reader.read_header().ctx(|| format!("reading BCF header of {shown}"))?;
    let mut htext = Vec::new();
    noodles::vcf::io::Writer::new(&mut htext).write_header(&vh).ctx(|| format!("converting BCF header of {shown}"))?;
    let header = Header::parse(&String::from_utf8_lossy(&htext))?;

    let mut used_index = false;
    if let Some(rg) = region {
        let names: Vec<String> = vh.contigs().keys().map(|k| k.to_string()).collect();
        match index_seek(path, rg, Some(&names))? {
            Some(Some(vp)) => {
                reader.get_mut().seek_to_virtual_position(vp).ctx(|| format!("seeking in {shown}"))?;
                used_index = true;
            }
            Some(None) => {
                return Ok((header, Box::new(io::empty()), true));
            }
            None => {}
        }
    }

    let (tx, rx) = mpsc::sync_channel::<io::Result<Vec<u8>>>(8);
    std::thread::Builder::new()
        .name("gtreader-bcf".into())
        .spawn(move || {
            const SEND_AT: usize = 1 << 20;
            let mut buf = Vec::with_capacity(SEND_AT + (1 << 16));
            let mut rec = noodles::bcf::Record::default();
            loop {
                match reader.read_record(&mut rec) {
                    Ok(0) => break,
                    Ok(_) => {
                        let mut w = noodles::vcf::io::Writer::new(&mut buf);
                        if let Err(e) = w.write_variant_record(&vh, &rec) {
                            let _ = tx.send(Err(e));
                            return;
                        }
                        if buf.len() >= SEND_AT && tx.send(Ok(std::mem::take(&mut buf))).is_err() {
                            return;
                        }
                    }
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                }
            }
            let _ = tx.send(Ok(buf));
        })
        .ctx(|| "spawning BCF thread".into())?;
    Ok((header, Box::new(ChanReader { rx, cur: Vec::new(), off: 0 }), used_index))
}
