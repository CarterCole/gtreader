use crate::{Error, Result};

/// Allele code for a missing allele (`.`).
pub const MISSING: u8 = 255;
/// Allele code for the absent second allele of a haploid call.
pub const ABSENT: u8 = 254;
/// Largest allele index that fits in an allele code.
pub const MAX_ALLELE: u8 = 253;

/// One VCF record (possibly multi-allelic) with GT decoded for the kept samples.
///
/// Genotypes are stored as two allele codes per kept sample, in sample order:
/// `gt[2*s]` and `gt[2*s + 1]`. A code is an allele index (`0` = REF, `1` = first
/// ALT, ...), [`MISSING`] for `.`, or [`ABSENT`] for the missing second allele of a
/// haploid call. Records with no GT field have every code set to [`MISSING`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Record {
    /// CHROM.
    pub chrom: String,
    /// POS (1-based).
    pub pos: u32,
    /// ID (`.` if none).
    pub id: String,
    /// REF.
    pub ref_allele: String,
    /// ALT alleles; empty when ALT is `.`.
    pub alts: Vec<String>,
    /// Two allele codes per kept sample.
    pub gt: Vec<u8>,
    /// Per kept sample: true if the genotype is written with `|`, or is haploid.
    pub phased: Vec<bool>,
}

impl Record {
    /// Number of kept samples.
    pub fn n_samples(&self) -> usize {
        self.phased.len()
    }

    /// The two allele codes of sample `s`.
    #[inline]
    pub fn genotype(&self, s: usize) -> (u8, u8) {
        (self.gt[2 * s], self.gt[2 * s + 1])
    }

    /// True if sample `s` has a haploid call.
    #[inline]
    pub fn is_haploid(&self, s: usize) -> bool {
        self.gt[2 * s + 1] == ABSENT
    }

    /// True if any allele of sample `s` is missing.
    #[inline]
    pub fn is_missing(&self, s: usize) -> bool {
        self.gt[2 * s] == MISSING || self.gt[2 * s + 1] == MISSING
    }

    /// Number of alleles (REF plus ALTs).
    pub fn n_alleles(&self) -> usize {
        1 + self.alts.len()
    }

    /// The allele codes as `i8`, laid out like VCF Zarr's `call_genotype`
    /// (`variants × samples × 2`, one variant here).
    ///
    /// No conversion is needed: [`MISSING`] (255) reads as `-1` (missing) and
    /// [`ABSENT`] (254) reads as `-2` (fill, the absent allele of a haploid call),
    /// which are VCF Zarr's codes. `phased` matches VCF Zarr's per-call
    /// `call_genotype_phased`. Allele indices above 127 come out negative, so check
    /// `n_alleles() <= 128` first (or use [`Record::gt`] and a wider integer type).
    #[inline]
    pub fn gt_i8(&self) -> &[i8] {
        codes_as_i8(&self.gt)
    }
}

/// View a buffer of allele codes as `i8` (see [`Record::gt_i8`]).
#[inline]
pub fn codes_as_i8(codes: &[u8]) -> &[i8] {
    // SAFETY: u8 and i8 have the same size, alignment and validity (every bit
    // pattern is valid), and the returned slice borrows the same memory.
    unsafe { std::slice::from_raw_parts(codes.as_ptr().cast::<i8>(), codes.len()) }
}

/// Parse a GT value: `0|1`, `1/0`, `.`, `./.`, `.|1`, `1` (haploid), multi-digit
/// alleles. Returns `(allele1, allele2, phased)`; a haploid call gives
/// `(allele, ABSENT, true)`. Polyploid calls and allele indices above
/// [`MAX_ALLELE`] are errors.
#[inline]
pub fn parse_gt(s: &[u8]) -> Result<(u8, u8, bool)> {
    // fast path for the overwhelmingly common one-digit diploid case
    if s.len() == 3 && s[0].is_ascii_digit() && s[2].is_ascii_digit() && (s[1] == b'|' || s[1] == b'/') {
        return Ok((s[0] - b'0', s[2] - b'0', s[1] == b'|'));
    }
    parse_gt_slow(s)
}

#[cold]
fn parse_gt_slow(s: &[u8]) -> Result<(u8, u8, bool)> {
    let bad = || Error::Record(format!("bad GT '{}'", String::from_utf8_lossy(s)));
    let mut alleles = [MISSING, ABSENT];
    let mut n = 0;
    let mut phased = true;
    let mut i = 0;
    while i < s.len() {
        if n == 2 {
            return Err(Error::Unsupported(format!("polyploid GT '{}'", String::from_utf8_lossy(s))));
        }
        if s[i] == b'.' {
            alleles[n] = MISSING;
            i += 1;
        } else {
            let mut v: u32 = 0;
            let st = i;
            while i < s.len() && s[i].is_ascii_digit() && v <= MAX_ALLELE as u32 {
                v = v * 10 + (s[i] - b'0') as u32;
                i += 1;
            }
            if i == st {
                return Err(bad());
            }
            if v > MAX_ALLELE as u32 {
                return Err(Error::Unsupported(format!(
                    "allele index in GT '{}' is above {MAX_ALLELE}",
                    String::from_utf8_lossy(s)
                )));
            }
            alleles[n] = v as u8;
        }
        n += 1;
        if i < s.len() {
            match s[i] {
                b'|' => {}
                b'/' => phased = false,
                _ => return Err(bad()),
            }
            i += 1;
            if i == s.len() {
                return Err(bad()); // trailing separator
            }
        }
    }
    if n <= 1 {
        // haploid (an empty GT counts as a haploid missing call)
        return Ok((alleles[0], ABSENT, true));
    }
    Ok((alleles[0], alleles[1], phased))
}

#[inline]
fn split_tab<'a>(rest: &mut &'a [u8]) -> Option<&'a [u8]> {
    if rest.is_empty() {
        return None;
    }
    match memchr::memchr(b'\t', rest) {
        Some(i) => {
            let f = &rest[..i];
            *rest = &rest[i + 1..];
            Some(f)
        }
        None => {
            let f = *rest;
            *rest = &[];
            Some(f)
        }
    }
}

fn utf8<'a>(b: &'a [u8], what: &str) -> Result<&'a str> {
    std::str::from_utf8(b).map_err(|_| Error::Record(format!("{what} is not UTF-8")))
}

/// Parse one record line (without the newline).
///
/// `keep[i]` is the output slot for input sample column `i` (`None` drops it), and
/// `n_out` is the number of kept samples. Only CHROM, POS, ID, REF, ALT and GT are
/// decoded; QUAL, FILTER, INFO and other FORMAT fields are skipped.
pub fn parse_line(line: &[u8], keep: &[Option<u32>], n_out: usize) -> Result<Record> {
    let mut rest = line;
    let mut next = |name: &str| -> Result<&[u8]> {
        split_tab(&mut rest).ok_or_else(|| Error::Record(format!("missing {name} column in '{}'", preview(line))))
    };
    let chrom = utf8(next("CHROM")?, "CHROM")?.to_string();
    let pos_f = next("POS")?;
    let pos: u32 = utf8(pos_f, "POS")?
        .parse()
        .map_err(|_| Error::Record(format!("{chrom}: bad POS '{}'", String::from_utf8_lossy(pos_f))))?;
    let id = utf8(next("ID")?, "ID")?.to_string();
    let ref_allele = utf8(next("REF")?, "REF")?.to_string();
    let alt_f = utf8(next("ALT")?, "ALT")?;
    let alts: Vec<String> = if alt_f == "." { Vec::new() } else { alt_f.split(',').map(str::to_string).collect() };
    next("QUAL")?;
    next("FILTER")?;
    next("INFO")?;
    let mut gt = vec![MISSING; 2 * n_out];
    let mut phased = vec![false; n_out];
    let format = split_tab(&mut rest);
    let gt_idx = format.and_then(|f| f.split(|&b| b == b':').position(|k| k == b"GT"));
    if let (Some(gt_idx), true) = (gt_idx, n_out > 0) {
        let mut col = 0usize;
        while !rest.is_empty() {
            // fast path: the whole field is a one-digit diploid GT such as `0|1`
            if gt_idx == 0 && rest.len() >= 3 && (rest.len() == 3 || rest[3] == b'\t') {
                let (a, sep, b) = (rest[0], rest[1], rest[2]);
                if a.is_ascii_digit() && b.is_ascii_digit() && (sep == b'|' || sep == b'/') {
                    if let Some(&Some(o)) = keep.get(col) {
                        let o = o as usize;
                        gt[2 * o] = a - b'0';
                        gt[2 * o + 1] = b - b'0';
                        phased[o] = sep == b'|';
                    }
                    col += 1;
                    rest = &rest[rest.len().min(4)..];
                    continue;
                }
            }
            let Some(field) = split_tab(&mut rest) else { break };
            if col < keep.len() {
                if let Some(o) = keep[col] {
                    let o = o as usize;
                    let sub = if gt_idx == 0 {
                        match memchr::memchr(b':', field) {
                            Some(e) => &field[..e],
                            None => field,
                        }
                    } else {
                        field.split(|&b| b == b':').nth(gt_idx).unwrap_or(b".")
                    };
                    let (a, b, ph) = parse_gt(sub).map_err(|e| match e {
                        Error::Record(m) => Error::Record(format!("{chrom}:{pos}: {m}")),
                        Error::Unsupported(m) => Error::Unsupported(format!("{chrom}:{pos}: {m}")),
                        e => e,
                    })?;
                    gt[2 * o] = a;
                    gt[2 * o + 1] = b;
                    phased[o] = ph;
                }
            }
            col += 1;
        }
        if col != keep.len() {
            return Err(Error::Record(format!("{chrom}:{pos} has {col} sample columns, header has {}", keep.len())));
        }
    }
    Ok(Record { chrom, pos, id, ref_allele, alts, gt, phased })
}

fn preview(line: &[u8]) -> String {
    String::from_utf8_lossy(&line[..line.len().min(60)]).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gt_parsing() {
        assert_eq!(parse_gt(b"0|1").unwrap(), (0, 1, true));
        assert_eq!(parse_gt(b"1/0").unwrap(), (1, 0, false));
        assert_eq!(parse_gt(b"./.").unwrap(), (MISSING, MISSING, false));
        assert_eq!(parse_gt(b".|1").unwrap(), (MISSING, 1, true));
        assert_eq!(parse_gt(b".").unwrap(), (MISSING, ABSENT, true));
        assert_eq!(parse_gt(b"").unwrap(), (MISSING, ABSENT, true));
        assert_eq!(parse_gt(b"1").unwrap(), (1, ABSENT, true));
        assert_eq!(parse_gt(b"10|2").unwrap(), (10, 2, true));
        assert_eq!(parse_gt(b"253/0").unwrap(), (253, 0, false));
        assert!(parse_gt(b"254/0").is_err());
        assert!(parse_gt(b"99999999999/0").is_err());
        assert!(parse_gt(b"0/1/2").is_err());
        assert!(parse_gt(b"0-1").is_err());
        assert!(parse_gt(b"0|").is_err());
        assert!(parse_gt(b"a|b").is_err());
    }

    #[test]
    fn line_parsing() {
        let keep = vec![Some(0), None, Some(1)];
        let r = parse_line(b"22\t100\trs1\tA\tG,T\t.\tPASS\t.\tGT:DS\t0|1:1\t1|1:2\t2/0:1", &keep, 2).unwrap();
        assert_eq!(r.pos, 100);
        assert_eq!(r.id, "rs1");
        assert_eq!(r.alts, vec!["G", "T"]);
        assert_eq!(r.gt, vec![0, 1, 2, 0]);
        assert_eq!(r.phased, vec![true, false]);
        assert_eq!(r.n_alleles(), 3);
        let r = parse_line(b"X\t5\t.\tC\tT\t.\t.\t.\tDS:GT\t0.1:1\t0:0|0\t2:1/1", &keep, 2).unwrap();
        assert_eq!(r.gt, vec![1, ABSENT, 1, 1]);
        assert!(r.is_haploid(0) && !r.is_haploid(1));
        // GT is not the first key and a sample omits trailing fields
        let r = parse_line(b"X\t5\t.\tC\t.\t.\t.\t.\tDS:GT\t0.1\t0:0|0\t2:./.", &keep, 2).unwrap();
        assert!(r.alts.is_empty());
        assert_eq!(r.gt, vec![MISSING, ABSENT, MISSING, MISSING]);
        assert!(r.is_missing(1));
    }

    #[test]
    fn vcf_zarr_view() {
        let keep = vec![Some(0), Some(1), Some(2)];
        let r = parse_line(b"X\t5\t.\tC\tT,G\t.\t.\t.\tGT\t1\t./2\t0|1", &keep, 3).unwrap();
        assert_eq!(r.gt_i8(), [1, -2, -1, 2, 0, 1]);
        assert_eq!(r.phased, [true, false, true]);
        assert_eq!(codes_as_i8(&[MISSING, ABSENT, 127, 128]), [-1, -2, 127, -128]);
    }

    #[test]
    fn line_without_gt() {
        let keep = vec![Some(0)];
        let r = parse_line(b"1\t5\t.\tC\tT\t.\t.\t.", &keep, 1).unwrap();
        assert_eq!(r.gt, vec![MISSING, MISSING]);
        let r = parse_line(b"1\t5\t.\tC\tT\t.\t.\t.\tDS\t0.5", &keep, 1).unwrap();
        assert_eq!(r.gt, vec![MISSING, MISSING]);
    }

    #[test]
    fn line_errors() {
        let keep = vec![Some(0), Some(1)];
        assert!(parse_line(b"1\t5\t.\tC", &keep, 2).is_err());
        assert!(parse_line(b"1\tx\t.\tC\tT\t.\t.\t.\tGT\t0|0\t0|0", &keep, 2).is_err());
        let e = parse_line(b"1\t5\t.\tC\tT\t.\t.\t.\tGT\t0|0", &keep, 2).unwrap_err();
        assert!(e.to_string().contains("1 sample columns"), "{e}");
        assert!(parse_line(b"1\t5\t.\tC\tT\t.\t.\t.\tGT\t0|0\t0|0\t0|0", &keep, 2).is_err());
        let e = parse_line(b"1\t5\t.\tC\tT\t.\t.\t.\tGT\t0|0\t0|0|1", &keep, 2).unwrap_err();
        assert!(e.to_string().contains("1:5"), "{e}");
    }
}
