//! Native BCF record decoding.
//!
//! noodles reads the BCF header (and builds its string dictionaries) and handles
//! BGZF and index seeks. Records are then decoded here, straight from the binary
//! layout, so GT goes from BCF's packed integers to allele codes without a detour
//! through VCF text. Records carry their own lengths, so whole records are cut
//! into batches on the feeder thread and decoded in parallel like text lines.
//!
//! Layout (BCF 2.2, little-endian): `l_shared: u32, l_indiv: u32`, then the shared
//! part (CHROM i32, POS i32 0-based, rlen i32, QUAL f32, n_info u16, n_allele u16,
//! n_sample u24, n_fmt u8, ID, alleles, FILTER, INFO) and the per-sample part
//! (for each FORMAT key: typed key, typed vector descriptor, n_sample × count values).

use crate::error::IoContext;
use crate::record::{ABSENT, MAX_ALLELE, MISSING, Record};
use crate::region::norm_chrom;
use crate::{Error, Header, Region, Result};
use noodles::bgzf;
use noodles::bgzf::io::Seek as _;
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::num::NonZero;
use std::path::Path;
use std::sync::mpsc;

/// What a record needs from the header: contig names by dictionary index and the
/// string-dictionary index of the `GT` key.
#[derive(Debug)]
pub(crate) struct Dict {
    pub contigs: Vec<Option<String>>,
    pub gt_key: Option<i32>,
}

/// Open a BGZF BCF: read the header with noodles, seek to `region` if an index
/// allows, and return the stream positioned at the first record to read.
pub(crate) fn open(
    path: &Path,
    workers: NonZero<usize>,
    region: Option<&Region>,
) -> Result<(Header, Dict, Box<dyn Read + Send>, bool)> {
    let shown = path.display().to_string();
    let f = File::open(path).ctx(|| format!("opening {shown}"))?;
    let mut reader = noodles::bcf::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(workers, f));
    let vh = reader.read_header().ctx(|| format!("reading BCF header of {shown}"))?;
    let mut htext = Vec::new();
    noodles::vcf::io::Writer::new(&mut htext).write_header(&vh).ctx(|| format!("converting BCF header of {shown}"))?;
    let header = Header::parse(&String::from_utf8_lossy(&htext))?;

    let maps = vh.string_maps();
    let mut contigs: Vec<Option<String>> = Vec::new();
    for name in vh.contigs().keys() {
        if let Some(i) = maps.contigs().get_index_of(name) {
            if contigs.len() <= i {
                contigs.resize(i + 1, None);
            }
            contigs[i] = Some(name.to_string());
        }
    }
    let gt_key = maps.strings().get_index_of("GT").map(|i| i as i32);

    let mut used_index = false;
    if let Some(rg) = region {
        let names: Vec<String> = contigs.iter().map(|c| c.clone().unwrap_or_default()).collect();
        match crate::reader::index_seek(path, rg, Some(&names))? {
            Some(Some(vp)) => {
                reader.get_mut().seek_to_virtual_position(vp).ctx(|| format!("seeking in {shown}"))?;
                used_index = true;
            }
            Some(None) => return Ok((header, Dict { contigs, gt_key }, Box::new(io::empty()), true)),
            None => {}
        }
    }
    Ok((header, Dict { contigs, gt_key }, Box::new(reader.into_inner()), used_index))
}

/// Feeder thread for BCF: read whole records into chunks of about `batch_bytes`.
pub(crate) fn feed(src: Box<dyn Read + Send>, tx: mpsc::SyncSender<io::Result<Vec<u8>>>, batch_bytes: usize) {
    let mut src = BufReader::with_capacity(1 << 20, src);
    loop {
        let mut buf: Vec<u8> = Vec::with_capacity(batch_bytes + (1 << 16));
        let mut eof = false;
        while buf.len() < batch_bytes {
            let mut lens = [0u8; 8];
            match read_full(&mut src, &mut lens) {
                Ok(0) => {
                    eof = true;
                    break;
                }
                Ok(8) => {}
                Ok(_) => {
                    let _ = tx.send(Err(io::Error::new(io::ErrorKind::UnexpectedEof, "truncated BCF record")));
                    return;
                }
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
            let l_shared = u32::from_le_bytes(lens[0..4].try_into().unwrap()) as usize;
            let l_indiv = u32::from_le_bytes(lens[4..8].try_into().unwrap()) as usize;
            let start = buf.len();
            buf.extend_from_slice(&lens);
            buf.resize(start + 8 + l_shared + l_indiv, 0);
            if let Err(e) = src.read_exact(&mut buf[start + 8..]) {
                let _ = tx.send(Err(e));
                return;
            }
        }
        if (!buf.is_empty() && tx.send(Ok(buf)).is_err()) || eof {
            return;
        }
    }
}

/// Read until `buf` is full or the stream ends; returns the bytes read.
fn read_full(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// One raw record: its shared and per-sample parts.
pub(crate) type RawRecord<'a> = (&'a [u8], &'a [u8]);

/// Cut a chunk from [`feed`] into records.
pub(crate) fn split(buf: &[u8]) -> Result<Vec<RawRecord<'_>>> {
    let mut out = Vec::with_capacity(1024);
    let mut i = 0;
    while i < buf.len() {
        if buf.len() - i < 8 {
            return Err(Error::Record("truncated BCF record".into()));
        }
        let l_shared = u32::from_le_bytes(buf[i..i + 4].try_into().unwrap()) as usize;
        let l_indiv = u32::from_le_bytes(buf[i + 4..i + 8].try_into().unwrap()) as usize;
        let s = i + 8;
        let e = s + l_shared + l_indiv;
        if e > buf.len() || l_shared < 24 {
            return Err(Error::Record("truncated BCF record".into()));
        }
        out.push((&buf[s..s + l_shared], &buf[s + l_shared..e]));
        i = e;
    }
    Ok(out)
}

/// Contig dictionary index and 1-based position, read without decoding the rest.
#[inline]
pub(crate) fn contig_pos(rec: &RawRecord<'_>) -> (i32, u32) {
    let s = rec.0;
    let cid = i32::from_le_bytes(s[0..4].try_into().unwrap());
    let pos = i32::from_le_bytes(s[4..8].try_into().unwrap());
    (cid, (pos as i64 + 1).clamp(0, u32::MAX as i64) as u32)
}

/// For each contig index: does it name the region's chromosome?
pub(crate) fn region_contigs(dict: &Dict, region: &Region) -> Vec<bool> {
    let want = norm_chrom(&region.chrom);
    dict.contigs.iter().map(|c| c.as_deref().is_some_and(|c| norm_chrom(c) == want)).collect()
}

struct Cur<'a> {
    b: &'a [u8],
    i: usize,
}

fn trunc() -> Error {
    Error::Record("truncated BCF record".into())
}

impl<'a> Cur<'a> {
    #[inline]
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let s = self.b.get(self.i..self.i + n).ok_or_else(trunc)?;
        self.i += n;
        Ok(s)
    }
    #[inline]
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    /// A typed-value descriptor: (type code, count).
    #[inline]
    fn descriptor(&mut self) -> Result<(u8, usize)> {
        let d = self.u8()?;
        let (ty, n) = (d & 0x0f, (d >> 4) as usize);
        if n < 15 {
            return Ok((ty, n));
        }
        // overflow: the count follows as a typed integer
        let n = self.typed_int()?;
        usize::try_from(n).map(|n| (ty, n)).map_err(|_| Error::Record("negative BCF count".into()))
    }
    /// A typed atomic integer (used for counts and dictionary keys).
    #[inline]
    fn typed_int(&mut self) -> Result<i32> {
        let d = self.u8()?;
        match d {
            0x11 => Ok(self.take(1)?[0] as i8 as i32),
            0x12 => Ok(i16::from_le_bytes(self.take(2)?.try_into().unwrap()) as i32),
            0x13 => Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap())),
            _ => Err(Error::Record(format!("expected a typed BCF integer, found descriptor {d:#04x}"))),
        }
    }
    /// A typed string; `None` for a missing value.
    fn typed_str(&mut self) -> Result<Option<&'a str>> {
        let (ty, n) = self.descriptor()?;
        if ty == 0 || n == 0 {
            return Ok(None);
        }
        if ty != 7 {
            return Err(Error::Record(format!("expected a BCF string, found type {ty}")));
        }
        let b = self.take(n)?;
        let b = &b[..b.iter().position(|&c| c == 0).unwrap_or(b.len())];
        std::str::from_utf8(b).map(Some).map_err(|_| Error::Record("BCF string is not UTF-8".into()))
    }
}

/// Bytes per value of a BCF type code.
fn type_size(ty: u8) -> Result<usize> {
    match ty {
        0 => Ok(0),
        1 | 7 => Ok(1),
        2 => Ok(2),
        3 | 5 => Ok(4),
        _ => Err(Error::Record(format!("unknown BCF value type {ty}"))),
    }
}

/// Decode one record into a [`Record`] with `p` allele slots per kept sample.
pub(crate) fn decode(rec: &RawRecord<'_>, dict: &Dict, keep: &[Option<u32>], n_out: usize, p: usize) -> Result<Record> {
    let (cid, pos) = contig_pos(rec);
    let chrom = usize::try_from(cid)
        .ok()
        .and_then(|i| dict.contigs.get(i))
        .and_then(|c| c.clone())
        .ok_or_else(|| Error::Record(format!("BCF record refers to contig index {cid}, not in the header")))?;
    let mut c = Cur { b: rec.0, i: 16 }; // skip CHROM, POS, rlen, QUAL
    let n_info_allele = u32::from_le_bytes(c.take(4)?.try_into().unwrap());
    let n_allele = (n_info_allele >> 16) as usize;
    let n_fmt_sample = u32::from_le_bytes(c.take(4)?.try_into().unwrap());
    let n_sample = (n_fmt_sample & 0x00ff_ffff) as usize;
    let n_fmt = (n_fmt_sample >> 24) as usize;
    let id = c.typed_str()?.unwrap_or(".").to_string();
    let mut ref_allele = String::new();
    let mut alts = Vec::with_capacity(n_allele.saturating_sub(1));
    for k in 0..n_allele {
        let a = c.typed_str()?.unwrap_or(".").to_string();
        if k == 0 {
            ref_allele = a;
        } else {
            alts.push(a);
        }
    }
    // FILTER and INFO are not needed

    let mut gt = vec![MISSING; p * n_out];
    let mut phased = vec![false; n_out];
    if n_fmt > 0 && n_sample != keep.len() {
        return Err(Error::Record(format!("{chrom}:{pos} has {n_sample} samples, header has {}", keep.len())));
    }
    let mut c = Cur { b: rec.1, i: 0 };
    for _ in 0..n_fmt {
        let key = c.typed_int()?;
        let (ty, cnt) = c.descriptor()?;
        let vals = c.take(n_sample * cnt * type_size(ty)?)?;
        if Some(key) != dict.gt_key || n_out == 0 {
            continue;
        }
        let res = match ty {
            1 => decode_gt::<I8>(vals, cnt, keep, p, &mut gt, &mut phased),
            2 => decode_gt::<I16>(vals, cnt, keep, p, &mut gt, &mut phased),
            3 => decode_gt::<I32>(vals, cnt, keep, p, &mut gt, &mut phased),
            0 => Ok(()), // GT present but all missing
            _ => Err(Error::Record(format!("GT has BCF value type {ty}, expected an integer"))),
        };
        res.map_err(|e| match e {
            Error::Record(m) => Error::Record(format!("{chrom}:{pos}: {m}")),
            Error::Unsupported(m) => Error::Unsupported(format!("{chrom}:{pos}: {m}")),
            e => e,
        })?;
    }
    Ok(Record { chrom, pos, id, ref_allele, alts, ploidy: p as u8, gt, phased })
}

trait GtInt {
    const SIZE: usize;
    const END: i32;
    const MISS: i32;
    fn get(b: &[u8], i: usize) -> i32;
}
struct I8;
struct I16;
struct I32;
impl GtInt for I8 {
    const SIZE: usize = 1;
    const END: i32 = -127;
    const MISS: i32 = -128;
    #[inline(always)]
    fn get(b: &[u8], i: usize) -> i32 {
        b[i] as i8 as i32
    }
}
impl GtInt for I16 {
    const SIZE: usize = 2;
    const END: i32 = -32767;
    const MISS: i32 = -32768;
    #[inline(always)]
    fn get(b: &[u8], i: usize) -> i32 {
        i16::from_le_bytes([b[2 * i], b[2 * i + 1]]) as i32
    }
}
impl GtInt for I32 {
    const SIZE: usize = 4;
    const END: i32 = -2147483647;
    const MISS: i32 = i32::MIN;
    #[inline(always)]
    fn get(b: &[u8], i: usize) -> i32 {
        i32::from_le_bytes([b[4 * i], b[4 * i + 1], b[4 * i + 2], b[4 * i + 3]])
    }
}

/// Decode a GT vector: each value is `(allele + 1) << 1 | phased`, `0` for a
/// missing allele, END to pad short calls. The phase bit of allele `j > 0` is the
/// separator before it, as in VCF text; the first allele's bit is ignored.
#[inline(always)]
fn decode_gt<T: GtInt>(
    vals: &[u8],
    cnt: usize,
    keep: &[Option<u32>],
    p: usize,
    gt: &mut [u8],
    phased: &mut [bool],
) -> Result<()> {
    debug_assert_eq!(vals.len(), keep.len() * cnt * T::SIZE);
    // fast path: one byte per allele, two alleles, two slots
    if T::SIZE == 1 && cnt == 2 && p == 2 {
        for (col, k) in keep.iter().enumerate() {
            let Some(o) = *k else { continue };
            let o = o as usize;
            let (a, b) = (vals[2 * col] as i8, vals[2 * col + 1] as i8);
            if a >= 2 && b >= 2 {
                gt[2 * o] = ((a >> 1) - 1) as u8;
                gt[2 * o + 1] = ((b >> 1) - 1) as u8;
                phased[o] = b & 1 == 1;
            } else {
                decode_call::<T>(vals, col * cnt, cnt, &mut gt[2 * o..2 * o + 2], &mut phased[o])?;
            }
        }
        return Ok(());
    }
    for (col, k) in keep.iter().enumerate() {
        let Some(o) = *k else { continue };
        let o = o as usize;
        decode_call::<T>(vals, col * cnt, cnt, &mut gt[p * o..p * (o + 1)], &mut phased[o])?;
    }
    Ok(())
}

#[inline]
fn decode_call<T: GtInt>(vals: &[u8], base: usize, cnt: usize, slot: &mut [u8], phased: &mut bool) -> Result<()> {
    let mut k = 0;
    let mut ph = true;
    for j in 0..cnt {
        let v = T::get(vals, base + j);
        if v == T::END {
            break;
        }
        if k == slot.len() {
            let total = k + (j..cnt).take_while(|&jj| T::get(vals, base + jj) != T::END).count();
            return Err(Error::Unsupported(format!(
                "GT has {total} alleles but the reader's ploidy is {}; open it with .ploidy({total})",
                slot.len()
            )));
        }
        let allele = if v == T::MISS || (v >> 1) == 0 {
            MISSING
        } else {
            let a = (v >> 1) - 1;
            if a < 0 {
                return Err(Error::Record(format!("bad GT value {v}")));
            }
            if a > MAX_ALLELE as i32 {
                return Err(Error::Unsupported(format!("allele index {a} in GT is above {MAX_ALLELE}")));
            }
            a as u8
        };
        if j > 0 && v & 1 == 0 {
            ph = false;
        }
        slot[k] = allele;
        k += 1;
    }
    if k == 0 {
        // no alleles at all: a missing call
        slot[0] = MISSING;
        k = 1;
    }
    slot[k..].fill(ABSENT);
    *phased = ph || k == 1;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(vals: &[i8], p: usize) -> Result<(Vec<u8>, bool)> {
        let bytes: Vec<u8> = vals.iter().map(|&v| v as u8).collect();
        let mut slot = vec![0u8; p];
        let mut ph = false;
        decode_call::<I8>(&bytes, 0, vals.len(), &mut slot, &mut ph)?;
        Ok((slot, ph))
    }

    #[test]
    fn gt_values() {
        // (allele + 1) << 1 | phased
        assert_eq!(call(&[2, 4], 2).unwrap(), (vec![0, 1], false)); // 0/1
        assert_eq!(call(&[2, 5], 2).unwrap(), (vec![0, 1], true)); // 0|1
        assert_eq!(call(&[0, 0], 2).unwrap(), (vec![MISSING, MISSING], false)); // ./.
        assert_eq!(call(&[4, -127], 2).unwrap(), (vec![1, ABSENT], true)); // haploid 1, padded
        assert_eq!(call(&[-128, -127], 2).unwrap(), (vec![MISSING, ABSENT], true)); // htslib "missing"
        assert_eq!(call(&[-127, -127], 2).unwrap(), (vec![MISSING, ABSENT], true)); // empty call
        assert_eq!(call(&[2, 5, 5, 4], 4).unwrap(), (vec![0, 1, 1, 1], false)); // 0|1|1/1
        assert_eq!(call(&[2, 4], 3).unwrap(), (vec![0, 1, ABSENT], false));
        let e = call(&[2, 4, 4], 2).unwrap_err();
        assert!(e.to_string().contains(".ploidy(3)"), "{e}");
        assert!(call(&[-126, 2], 2).is_err()); // reserved value
        // 16-bit values for allele indices above 62
        let v: Vec<u8> = [(70i16 + 1) << 1, 2 << 1 | 1].iter().flat_map(|x| x.to_le_bytes()).collect();
        let mut slot = [0u8; 2];
        let mut ph = false;
        decode_call::<I16>(&v, 0, 2, &mut slot, &mut ph).unwrap();
        assert_eq!((slot, ph), ([70, 1], true));
    }

    #[test]
    fn typed_values() {
        // a 20-byte string: count 15 means the count follows as a typed int
        let mut b = vec![0xf7, 0x11, 20];
        b.extend(b"abcdefghijklmnopqrst");
        b.extend([0x27, b'X', 0]); // "X" padded with NUL
        b.extend([0x07]); // missing string
        let mut c = Cur { b: &b, i: 0 };
        assert_eq!(c.typed_str().unwrap(), Some("abcdefghijklmnopqrst"));
        assert_eq!(c.typed_str().unwrap(), Some("X"));
        assert_eq!(c.typed_str().unwrap(), None);
        assert!(c.typed_str().is_err()); // past the end
        assert!(split(&[1, 2, 3]).is_err());
    }
}
