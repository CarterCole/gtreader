use crate::{Error, Result};

/// A `##contig=<...>` header line.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Contig {
    /// `ID`.
    pub id: String,
    /// `length`, if given.
    pub length: Option<u64>,
    /// `assembly`, if given.
    pub assembly: Option<String>,
}

/// The parts of a VCF header this crate uses. All `##` lines are kept verbatim in
/// [`Header::meta`] so callers can read anything else they need.
#[derive(Clone, Debug, Default)]
pub struct Header {
    /// Every `##` meta line, in file order, without the trailing newline.
    pub meta: Vec<String>,
    /// All sample names from the `#CHROM` line (before any sample filtering).
    pub samples: Vec<String>,
    /// Parsed `##contig` lines.
    pub contigs: Vec<Contig>,
}

impl Header {
    /// Parse header text: `##` lines followed by the `#CHROM` line.
    pub fn parse(text: &str) -> Result<Header> {
        let mut h = Header::default();
        let mut saw_chrom = false;
        for line in text.lines() {
            let line = line.strip_suffix('\r').unwrap_or(line);
            if let Some(rest) = line.strip_prefix("##") {
                if let Some(c) = rest.strip_prefix("contig=<") {
                    let body = c.strip_suffix('>').unwrap_or(c);
                    let mut ct = Contig::default();
                    for kv in split_meta(body) {
                        if let Some((k, v)) = kv.split_once('=') {
                            match k {
                                "ID" => ct.id = v.to_string(),
                                "length" => ct.length = v.parse().ok(),
                                "assembly" => ct.assembly = Some(v.trim_matches('"').to_string()),
                                _ => {}
                            }
                        }
                    }
                    h.contigs.push(ct);
                }
                h.meta.push(line.to_string());
            } else if line.starts_with("#CHROM") {
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() < 8 {
                    return Err(Error::Header(format!("#CHROM line has {} columns, need at least 8", cols.len())));
                }
                if cols.len() > 9 {
                    h.samples = cols[9..].iter().map(|s| s.to_string()).collect();
                }
                saw_chrom = true;
                break;
            }
        }
        if !saw_chrom {
            return Err(Error::Header("no #CHROM line".into()));
        }
        Ok(h)
    }

    /// The `##fileformat=` value, e.g. `VCFv4.2`.
    pub fn file_format(&self) -> Option<&str> {
        self.meta_value("fileformat")
    }

    /// The value of the first `##key=value` line with this key.
    pub fn meta_value(&self, key: &str) -> Option<&str> {
        self.meta.iter().find_map(|l| l.strip_prefix("##")?.strip_prefix(key)?.strip_prefix('='))
    }
}

/// Split on commas that are not inside double quotes.
fn split_meta(body: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut start = 0;
    let mut inq = false;
    for (i, c) in body.char_indices() {
        match c {
            '"' => inq = !inq,
            ',' if !inq => {
                out.push(&body[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&body[start..]);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses() {
        let h = Header::parse(
            "##fileformat=VCFv4.2\n##reference=hs37d5\n##contig=<ID=22,assembly=b37,length=51304566>\n\
             ##contig=<ID=X,assembly=\"a,b\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n",
        )
        .unwrap();
        assert_eq!(h.samples, vec!["A", "B"]);
        assert_eq!(h.contigs[0].length, Some(51304566));
        assert_eq!(h.contigs[0].assembly.as_deref(), Some("b37"));
        assert_eq!(h.contigs[1].assembly.as_deref(), Some("a,b"));
        assert_eq!(h.file_format(), Some("VCFv4.2"));
        assert_eq!(h.meta_value("reference"), Some("hs37d5"));
        assert_eq!(h.meta_value("ref"), None);
    }

    #[test]
    fn sites_only_and_errors() {
        let h = Header::parse("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").unwrap();
        assert!(h.samples.is_empty());
        assert!(Header::parse("##fileformat=VCFv4.2\n").is_err());
    }
}
