use crate::{Error, Result};
use std::fmt;
use std::str::FromStr;

/// Strip a leading `chr` so `chr22` and `22` compare equal.
pub fn norm_chrom(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

/// A genomic interval: 1-based, both ends inclusive.
///
/// Chromosome names are compared with [`norm_chrom`], so `chr22` matches `22`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Region {
    /// Chromosome name as written.
    pub chrom: String,
    /// First position (1-based).
    pub start: u32,
    /// Last position (inclusive); `u32::MAX` means the end of the chromosome.
    pub end: u32,
}

impl Region {
    /// A region covering positions `start..=end` of `chrom`.
    pub fn new(chrom: impl Into<String>, start: u32, end: u32) -> Self {
        Region { chrom: chrom.into(), start, end }
    }

    /// A whole chromosome.
    pub fn chromosome(chrom: impl Into<String>) -> Self {
        Region { chrom: chrom.into(), start: 1, end: u32::MAX }
    }

    /// Parse `chr`, `chr:start-end`, `chr:start-`, `chr:-end` or `chr:pos`
    /// (1-based, inclusive; commas in numbers are allowed).
    pub fn parse(s: &str) -> Result<Region> {
        let s = s.trim();
        let err = |reason: &str| Error::Region { region: s.to_string(), reason: reason.to_string() };
        let (chrom, rest) = match s.rsplit_once(':') {
            Some((c, r)) => (c, Some(r)),
            None => (s, None),
        };
        if chrom.is_empty() {
            return Err(err("empty chromosome"));
        }
        let num = |x: &str| -> Result<u32> {
            x.replace(',', "").parse::<u32>().map_err(|_| err("positions must be integers"))
        };
        let (start, end) = match rest {
            None => (1, u32::MAX),
            Some(r) => match r.split_once('-') {
                Some((a, b)) => (if a.is_empty() { 1 } else { num(a)? }, if b.is_empty() { u32::MAX } else { num(b)? }),
                None => {
                    let p = num(r)?;
                    (p, p)
                }
            },
        };
        if start > end {
            return Err(err("start after end"));
        }
        Ok(Region { chrom: chrom.to_string(), start, end })
    }

    /// True if `chrom:pos` lies in the region.
    pub fn contains(&self, chrom: &str, pos: u32) -> bool {
        pos >= self.start && pos <= self.end && self.same_chrom(chrom)
    }

    /// True if `chrom` names this region's chromosome (ignoring a `chr` prefix).
    pub fn same_chrom(&self, chrom: &str) -> bool {
        norm_chrom(chrom) == norm_chrom(&self.chrom)
    }
}

impl FromStr for Region {
    type Err = Error;
    fn from_str(s: &str) -> Result<Self> {
        Region::parse(s)
    }
}

impl fmt::Display for Region {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.start, self.end) {
            (1, u32::MAX) => write!(f, "{}", self.chrom),
            (s, u32::MAX) => write!(f, "{}:{}-", self.chrom, s),
            (s, e) => write!(f, "{}:{}-{}", self.chrom, s, e),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses() {
        assert_eq!(Region::parse("22").unwrap(), Region::chromosome("22"));
        assert_eq!(Region::parse("chr22:1,000-2000").unwrap(), Region::new("chr22", 1000, 2000));
        assert_eq!(Region::parse("22:5-").unwrap().end, u32::MAX);
        assert_eq!(Region::parse("22:-5").unwrap(), Region::new("22", 1, 5));
        assert_eq!(Region::parse("22:7").unwrap(), Region::new("22", 7, 7));
        assert!(Region::parse("22:9-5").is_err());
        assert!(Region::parse(":1-2").is_err());
        assert!(Region::parse("22:a-b").is_err());
        let r: Region = "chr22:100-200".parse().unwrap();
        assert!(r.contains("22", 150));
        assert!(r.contains("chr22", 100));
        assert!(!r.contains("22", 201));
        assert!(!r.contains("21", 150));
    }

    #[test]
    fn display_round_trips() {
        for s in ["22", "chrX:5-", "1:10-20"] {
            assert_eq!(Region::parse(s).unwrap().to_string(), s);
        }
    }
}
