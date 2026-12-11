//! Integration tests on a small 1000 Genomes chr22 fixture (see `examples/make_fixture.rs`).

use gtreader::{ABSENT, Error, Format, MISSING, Reader, Record, Region, SampleFilter};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

const N_RECORDS: usize = 1500;
const SAMPLES: [&str; 6] = ["HG00096", "HG00097", "HG00099", "HG00100", "HG00101", "HG00102"];

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn vcf_text() -> String {
    let mut s = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(data("chr22_1kg.vcf.gz")).unwrap())
        .read_to_string(&mut s)
        .unwrap();
    s
}

/// Independent, deliberately simple reading of the fixture text.
fn naive(text: &str, cols: &[usize]) -> Vec<Record> {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let mut gt = Vec::new();
            let mut phased = Vec::new();
            for &c in cols {
                let g = f[9 + c];
                let sep = if g.contains('|') { '|' } else { '/' };
                let parts: Vec<&str> = g.split(sep).collect();
                let code = |a: &str| if a == "." { MISSING } else { a.parse().unwrap() };
                gt.push(code(parts[0]));
                gt.push(if parts.len() > 1 { code(parts[1]) } else { ABSENT });
                phased.push(sep == '|' || parts.len() == 1);
            }
            Record {
                chrom: f[0].to_string(),
                pos: f[1].parse().unwrap(),
                id: f[2].to_string(),
                ref_allele: f[3].to_string(),
                alts: if f[4] == "." { vec![] } else { f[4].split(',').map(str::to_string).collect() },
                ploidy: 2,
                gt,
                phased,
            }
        })
        .collect()
}

fn all_cols() -> Vec<usize> {
    (0..SAMPLES.len()).collect()
}

fn in_region(recs: &[Record], rg: &Region) -> Vec<Record> {
    recs.iter().filter(|r| rg.contains(&r.chrom, r.pos)).cloned().collect()
}

fn copies(dir: &Path) -> (PathBuf, PathBuf) {
    let text = vcf_text();
    let plain = dir.join("x.vcf");
    std::fs::write(&plain, &text).unwrap();
    let gz = dir.join("x.vcf.gz");
    let mut e = flate2::write::GzEncoder::new(std::fs::File::create(&gz).unwrap(), flate2::Compression::fast());
    e.write_all(text.as_bytes()).unwrap();
    e.finish().unwrap();
    (plain, gz)
}

#[test]
fn reads_bgzf_vcf() {
    let mut r = Reader::open(data("chr22_1kg.vcf.gz")).unwrap();
    assert_eq!(r.format(), Format::Bgzf);
    assert_eq!(r.samples(), SAMPLES);
    assert_eq!(r.header().file_format(), Some("VCFv4.1"));
    assert!(r.header().contigs.iter().any(|c| c.id == "22" && c.length == Some(51304566)));
    let recs = r.read_all().unwrap();
    assert_eq!(recs.len(), N_RECORDS);
    assert_eq!(r.lines_read(), N_RECORDS as u64);
    assert_eq!(recs[0].pos, 16050075);
    assert_eq!(recs, naive(&vcf_text(), &all_cols()));
    // the fixture has multi-allelic sites with allele codes above 1
    assert!(recs.iter().any(|r| r.alts.len() > 1 && r.gt.contains(&2)));
    assert!(recs.iter().all(|r| r.phased.iter().all(|&p| p)));
}

#[test]
fn every_format_agrees() {
    let want = naive(&vcf_text(), &all_cols());
    let dir = tempfile::tempdir().unwrap();
    let (plain, gz) = copies(dir.path());
    for (path, fmt) in [(plain, Format::Vcf), (gz, Format::Gzip)] {
        let mut r = Reader::open(&path).unwrap();
        assert_eq!(r.format(), fmt);
        assert_eq!(r.read_all().unwrap(), want, "{fmt:?}");
    }
    let mut r = Reader::open(data("chr22_1kg.bcf")).unwrap();
    assert_eq!(r.format(), Format::Bcf);
    assert_eq!(r.samples(), SAMPLES);
    assert_eq!(r.read_all().unwrap(), want);
}

#[test]
fn sample_filters() {
    let text = vcf_text();
    let f = SampleFilter::include(["HG00102", "HG00097", "NOT_THERE"]);
    let mut r = Reader::builder().samples(f).open(data("chr22_1kg.vcf.gz")).unwrap();
    // header order, not list order
    assert_eq!(r.samples(), ["HG00097", "HG00102"]);
    assert_eq!(r.read_all().unwrap(), naive(&text, &[1, 5]));

    let f = SampleFilter::exclude(["HG00096", "HG00100"]);
    let mut r = Reader::builder().samples(f).open(data("chr22_1kg.bcf")).unwrap();
    assert_eq!(r.samples(), ["HG00097", "HG00099", "HG00101", "HG00102"]);
    assert_eq!(r.read_all().unwrap(), naive(&text, &[1, 2, 4, 5]));

    let f = SampleFilter::include(Vec::<String>::new());
    let recs = Reader::builder().samples(f).open(data("chr22_1kg.vcf.gz")).unwrap().read_all().unwrap();
    assert_eq!(recs.len(), N_RECORDS);
    assert!(recs.iter().all(|r| r.gt.is_empty() && r.phased.is_empty()));
}

#[test]
fn regions_with_and_without_index() {
    let all = naive(&vcf_text(), &all_cols());
    let dir = tempfile::tempdir().unwrap();
    let (plain, gz) = copies(dir.path());
    for spec in ["22:16150000-16160000", "chr22:16,050,075-16050500", "22:16184770", "22:16184000-"] {
        let rg = Region::parse(spec).unwrap();
        let want = in_region(&all, &rg);
        assert!(!want.is_empty(), "{spec}");
        for (path, indexed) in [
            (data("chr22_1kg.vcf.gz"), true),
            (data("chr22_1kg.bcf"), true),
            (plain.clone(), false),
            (gz.clone(), false),
        ] {
            for use_index in [true, false] {
                let mut r = Reader::builder().region(rg.clone()).use_index(use_index).open(&path).unwrap();
                assert_eq!(r.used_index(), indexed && use_index, "{spec} {path:?}");
                let got = r.read_all().unwrap();
                assert_eq!(got, want, "{spec} {path:?} index={use_index}");
            }
        }
    }
}

#[test]
fn index_seek_skips_blocks() {
    // the fixture spans six BGZF blocks; a region near the end must not read them all
    let rg = Region::parse("22:16180000-16181000").unwrap();
    let mut r = Reader::builder().region(rg.clone()).open(data("chr22_1kg.vcf.gz")).unwrap();
    let got = r.read_all().unwrap();
    assert!(r.used_index());
    assert!(!got.is_empty());
    assert!(r.lines_read() < N_RECORDS as u64 / 2, "read {} lines", r.lines_read());
    // and the streaming path reads up to the region's end only
    let mut r = Reader::builder().region(rg).use_index(false).open(data("chr22_1kg.vcf.gz")).unwrap();
    assert_eq!(r.read_all().unwrap(), got);
}

#[test]
fn empty_regions() {
    for spec in ["21", "22:1-100", "22:20000000-30000000", "X:1-1000000"] {
        let rg = Region::parse(spec).unwrap();
        for path in [data("chr22_1kg.vcf.gz"), data("chr22_1kg.bcf")] {
            let mut r = Reader::builder().region(rg.clone()).open(&path).unwrap();
            assert_eq!(r.next_batch().unwrap(), None, "{spec} {path:?}");
        }
    }
}

#[test]
fn small_batches_and_thread_pools() {
    let want = Reader::open(data("chr22_1kg.vcf.gz")).unwrap().read_all().unwrap();
    for (threads, batch) in [(1, 1), (2, 1000), (3, 50_000), (8, 1 << 20)] {
        let r = Reader::builder().threads(threads).batch_bytes(batch).open(data("chr22_1kg.vcf.gz")).unwrap();
        let mut got = Vec::new();
        let mut n_batches = 0;
        for b in r {
            let b = b.unwrap();
            assert!(!b.is_empty());
            n_batches += 1;
            got.extend(b);
        }
        assert_eq!(got, want, "threads={threads} batch={batch}");
        if batch <= 1000 {
            assert!(n_batches > 10);
        }
    }
    let r = Reader::builder().threads(4).decompress_threads(1).open(data("chr22_1kg.bcf")).unwrap();
    assert_eq!(r.map(|b| b.unwrap().len()).sum::<usize>(), N_RECORDS);
}

#[test]
fn early_drop_does_not_hang() {
    for path in [data("chr22_1kg.vcf.gz"), data("chr22_1kg.bcf")] {
        let mut r = Reader::builder().batch_bytes(1000).open(&path).unwrap();
        assert!(r.next_batch().unwrap().is_some());
        drop(r);
    }
}

const SYNTHETIC: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=chrX>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tm1\tf1\tf2\n\
chrX\t100\trs1\tA\tG\t.\tPASS\t.\tGT\t1\t0|1\t1/1\r\n\
chrX\t200\t.\tC\tT,G,A,AC,AG,AT,CA,CG,CT,GA,GC,GG\t.\t.\t.\tGT:DP\t.:3\t12|0:5\t./.:0\n\
chrX\t300\t.\tG\t.\t.\t.\t.\tDP:GT\t3:0\t4\t5:.|1\n\
chrX\t400\t.\tG\tT\t.\t.\t.\n";

#[test]
fn haploid_missing_and_odd_lines() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("x.vcf");
    std::fs::write(&p, SYNTHETIC).unwrap();
    let recs = Reader::open(&p).unwrap().read_all().unwrap();
    assert_eq!(recs.len(), 4);
    assert_eq!(recs[0].gt, [1, ABSENT, 0, 1, 1, 1]);
    assert_eq!(recs[0].phased, [true, true, false]);
    assert!(recs[0].is_haploid(0));
    assert_eq!(recs[1].gt, [MISSING, ABSENT, 12, 0, MISSING, MISSING]);
    assert_eq!(recs[1].n_alleles(), 13);
    assert!(recs[2].alts.is_empty());
    assert_eq!(recs[2].gt, [0, ABSENT, MISSING, ABSENT, MISSING, 1]);
    assert_eq!(recs[3].gt, [MISSING; 6]);

    // `X` and `chrX` name the same chromosome
    let rg = Region::parse("X:150-300").unwrap();
    let got = Reader::builder().region(rg).open(&p).unwrap().read_all().unwrap();
    assert_eq!(got.iter().map(|r| r.pos).collect::<Vec<_>>(), [200, 300]);
}

#[test]
fn errors() {
    let dir = tempfile::tempdir().unwrap();
    assert!(matches!(Reader::open(dir.path().join("nope.vcf")), Err(Error::Io { .. })));

    let p = dir.path().join("raw.bcf");
    std::fs::write(&p, b"BCF\x02\x02rest").unwrap();
    assert!(matches!(Reader::open(&p), Err(Error::Unsupported(_))));

    let p = dir.path().join("noheader.vcf");
    std::fs::write(&p, "22\t1\t.\tA\tG\t.\t.\t.\n").unwrap();
    assert!(matches!(Reader::open(&p), Err(Error::Header(_))));

    let p = dir.path().join("bad.vcf");
    let text = SYNTHETIC.replace("12|0:5", "0|1|1:5");
    std::fs::write(&p, text).unwrap();
    let e = Reader::open(&p).unwrap().read_all().unwrap_err();
    assert!(matches!(e, Error::Unsupported(_)));
    assert!(e.to_string().contains("chrX:200"), "{e}");

    let p = dir.path().join("short.vcf");
    std::fs::write(&p, SYNTHETIC.replace("\t1/1\r", "\r")).unwrap();
    let e = Reader::open(&p).unwrap().read_all().unwrap_err();
    assert!(e.to_string().contains("2 sample columns, header has 3"), "{e}");
}

const POLYPLOID: &str = "##fileformat=VCFv4.3\n\
##contig=<ID=chr1,length=1000>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp1\tp2\tp3\n\
chr1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0/1/1\t0|1|1|1\t0/0\n\
chr1\t20\t.\tC\tT,G\t.\t.\t.\tGT:DP\t0/1/2/2:7\t./././.:0\t1:3\n\
chr1\t30\t.\tG\tA\t.\t.\t.\tGT\t1/1/1/1\t0|0|0|1\t0/0/0/1\n";

/// Write `text` as a BGZF BCF with noodles, to check the BCF path at any ploidy.
fn write_bcf(text: &str, path: &Path) {
    use noodles::vcf::variant::io::Write as _;
    let mut r = noodles::vcf::io::Reader::new(text.as_bytes());
    let header = r.read_header().unwrap();
    let mut w = noodles::bcf::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_header(&header).unwrap();
    for rec in r.record_bufs(&header) {
        w.write_variant_record(&header, &rec.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
}

#[test]
fn polyploid_vcf_and_bcf() {
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("tetra.vcf");
    std::fs::write(&vcf, POLYPLOID).unwrap();
    let bcf = dir.path().join("tetra.bcf");
    write_bcf(POLYPLOID, &bcf);
    for path in [&vcf, &bcf] {
        let mut r = Reader::builder().ploidy(4).open(path).unwrap();
        assert_eq!(r.ploidy(), 4);
        let recs = r.read_all().unwrap();
        assert_eq!(recs.len(), 3, "{path:?}");
        assert!(recs.iter().all(|r| r.ploidy == 4));
        assert_eq!(recs[0].gt, [0, 0, 1, 1, 0, 1, 1, 1, 0, 0, ABSENT, ABSENT], "{path:?}");
        assert_eq!(recs[0].phased, [false, true, false]);
        assert_eq!(recs[0].call_ploidy(2), 2);
        assert_eq!(recs[1].gt, [0, 1, 2, 2, MISSING, MISSING, MISSING, MISSING, 1, ABSENT, ABSENT, ABSENT]);
        assert!(recs[1].is_missing(1) && recs[1].is_haploid(2));
        assert_eq!(recs[2].alleles(1), [0, 0, 0, 1]);
        assert_eq!(recs[2].gt_i8()[8..], [0, 0, 0, 1]);

        // the default ploidy of 2 refuses tetraploid calls and says what to use
        let e = Reader::open(path).unwrap().read_all().unwrap_err();
        assert!(e.to_string().contains(".ploidy(4)"), "{path:?}: {e}");
    }
    // a ploidy above the file's is fine, just padded
    let recs = Reader::builder().ploidy(6).open(&vcf).unwrap().read_all().unwrap();
    assert_eq!(recs[2].alleles(0), [1, 1, 1, 1, ABSENT, ABSENT]);
}

#[test]
fn ploidy_one_and_diploid_data_at_higher_ploidy() {
    // the 1000 Genomes fixture read at ploidy 3 keeps the same alleles, padded
    let two = Reader::open(data("chr22_1kg.vcf.gz")).unwrap().read_all().unwrap();
    let three = Reader::builder().ploidy(3).open(data("chr22_1kg.vcf.gz")).unwrap().read_all().unwrap();
    for (a, b) in two.iter().zip(&three) {
        for s in 0..a.n_samples() {
            assert_eq!(b.alleles(s), [a.gt[2 * s], a.gt[2 * s + 1], ABSENT]);
        }
        assert_eq!(a.phased, b.phased);
    }
    // haploid-only data at ploidy 1
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("mt.vcf");
    std::fs::write(&p, "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\nMT\t73\t.\tA\tG\t.\t.\t.\tGT\t1\t.\n").unwrap();
    let recs = Reader::builder().ploidy(1).open(&p).unwrap().read_all().unwrap();
    assert_eq!(recs[0].gt, [1, MISSING]);
    assert_eq!(recs[0].genotype(0), (1, ABSENT));
}

/// Records that stress BCF decoding: haploid, missing, many alleles (70 ALTs force
/// 16-bit GT values), GT not first, FORMAT without GT, IDs, mixed ploidy. (A
/// record with no FORMAT column at all is covered by the text tests; noodles cannot
/// read one to write it as BCF.)
fn awkward_vcf() -> String {
    let many_alts: Vec<String> = (0..70).map(|i| format!("A{}", "C".repeat(i + 1))).collect();
    let mut s = String::from(
        "##fileformat=VCFv4.3\n\
##contig=<ID=chrX,length=1000000>\n\
##contig=<ID=chrY,length=1000000>\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tm1\tf1\tf2\n\
chrX\t100\trs1;rs9\tA\tG\t50\tPASS\tAF=0.5\tGT\t1\t0|1\t1/1\n\
chrX\t200\t.\tC\tT,G,A,AC,AG,AT,CA,CG,CT,GA,GC,GG\t.\t.\t.\tGT:DP\t.:3\t12|0:5\t./.:0\n\
chrX\t300\t.\tG\t.\t.\t.\t.\tDP:GT\t3:0\t4:1\t5:.|1\n\
chrX\t400\trs4\tG\tT\t.\t.\t.\tDP\t1\t2\t3\n",
    );
    s.push_str(&format!("chrX\t500\t.\tA\t{}\t.\t.\t.\tGT\t70|3\t69/0\t.\n", many_alts.join(",")));
    s.push_str("chrY\t10\t.\tA\tC\t.\t.\t.\tGT\t0/1/1/1\t1|0|0\t1\n");
    s
}

#[test]
fn bcf_matches_vcf_on_awkward_records() {
    let text = awkward_vcf();
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("a.vcf");
    std::fs::write(&vcf, &text).unwrap();
    let bcf = dir.path().join("a.bcf");
    write_bcf(&text, &bcf);
    for ploidy in [4u8, 5] {
        let from_vcf = Reader::builder().ploidy(ploidy).open(&vcf).unwrap().read_all().unwrap();
        let from_bcf = Reader::builder().ploidy(ploidy).open(&bcf).unwrap().read_all().unwrap();
        assert_eq!(from_vcf.len(), 6);
        for (a, b) in from_vcf.iter().zip(&from_bcf) {
            assert_eq!(a, b, "ploidy {ploidy}, {}:{}", a.chrom, a.pos);
        }
    }
    let recs = Reader::builder().ploidy(4).open(&bcf).unwrap().read_all().unwrap();
    assert_eq!(recs[0].id, "rs1;rs9");
    assert_eq!(recs[0].alleles(0), [1, ABSENT, ABSENT, ABSENT]);
    assert_eq!(recs[4].alts.len(), 70);
    assert_eq!(recs[4].alleles(0), [70, 3, ABSENT, ABSENT]);
    assert_eq!(recs[3].gt, [MISSING; 12]);
    assert_eq!(recs[5].alleles(1), [1, 0, 0, ABSENT]);

    // diploid reader: the tetraploid call fails the same way for both formats
    for path in [&vcf, &bcf] {
        let e = Reader::open(path).unwrap().read_all().unwrap_err();
        assert!(e.to_string().contains("chrY:10") && e.to_string().contains(".ploidy(4)"), "{path:?}: {e}");
    }
    // regions and sample subsets on the same data
    let rg = Region::parse("X:150-450").unwrap();
    let f = SampleFilter::include(["f2", "m1"]);
    let a = Reader::builder().ploidy(4).region(rg.clone()).samples(f.clone()).open(&vcf).unwrap().read_all().unwrap();
    let b = Reader::builder().ploidy(4).region(rg).samples(f).open(&bcf).unwrap().read_all().unwrap();
    assert_eq!(a.iter().map(|r| r.pos).collect::<Vec<_>>(), [200, 300, 400]);
    assert_eq!(a, b);
}
