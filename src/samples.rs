use crate::Result;
use crate::error::IoContext;
use std::collections::HashSet;
use std::io::BufRead;
use std::path::Path;

/// Which samples to keep: an optional include list, minus an exclude list.
///
/// Kept samples come out in header order, whatever order the lists are in.
#[derive(Clone, Debug, Default)]
pub struct SampleFilter {
    /// If set, only these samples are kept.
    pub include: Option<HashSet<String>>,
    /// These samples are always dropped.
    pub exclude: HashSet<String>,
}

impl SampleFilter {
    /// Keep every sample.
    pub fn all() -> Self {
        Self::default()
    }

    /// Keep only the named samples.
    pub fn include<I, S>(ids: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        SampleFilter { include: Some(ids.into_iter().map(Into::into).collect()), exclude: HashSet::new() }
    }

    /// Keep every sample except the named ones.
    pub fn exclude<I, S>(ids: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        SampleFilter { include: None, exclude: ids.into_iter().map(Into::into).collect() }
    }

    /// Also drop the named samples.
    pub fn and_exclude<I, S>(mut self, ids: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.exclude.extend(ids.into_iter().map(Into::into));
        self
    }

    /// Build from sample-list files (see [`read_id_list`]); `None` means no list.
    pub fn from_files(include: Option<&Path>, exclude: Option<&Path>) -> Result<Self> {
        Ok(SampleFilter {
            include: match include {
                Some(p) => Some(read_id_list(p)?.into_iter().collect()),
                None => None,
            },
            exclude: match exclude {
                Some(p) => read_id_list(p)?.into_iter().collect(),
                None => HashSet::new(),
            },
        })
    }

    /// True if sample `id` is kept.
    pub fn keeps(&self, id: &str) -> bool {
        if self.exclude.contains(id) {
            return false;
        }
        match &self.include {
            Some(s) => s.contains(id),
            None => true,
        }
    }

    /// True if the filter keeps every sample.
    pub fn is_noop(&self) -> bool {
        self.include.is_none() && self.exclude.is_empty()
    }
}

/// Read a sample list: one ID per line (the first whitespace-separated token),
/// blank lines and `#` comments skipped.
pub fn read_id_list(path: impl AsRef<Path>) -> Result<Vec<String>> {
    let path = path.as_ref();
    let f = std::fs::File::open(path).ctx(|| format!("opening sample list {}", path.display()))?;
    let mut out = Vec::new();
    for line in std::io::BufReader::new(f).lines() {
        let line = line.ctx(|| format!("reading sample list {}", path.display()))?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        if let Some(id) = t.split_whitespace().next() {
            out.push(id.to_string());
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filters() {
        assert!(SampleFilter::all().keeps("x"));
        assert!(SampleFilter::all().is_noop());
        let f = SampleFilter::include(["a", "b"]).and_exclude(["b"]);
        assert!(f.keeps("a"));
        assert!(!f.keeps("b"));
        assert!(!f.keeps("c"));
        let f = SampleFilter::exclude(["a"]);
        assert!(!f.keeps("a"));
        assert!(f.keeps("c"));
    }

    #[test]
    fn id_list_file() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("ids.txt");
        std::fs::write(&p, "# comment\nHG1 extra\n\n  HG2\n").unwrap();
        assert_eq!(read_id_list(&p).unwrap(), vec!["HG1", "HG2"]);
        let f = SampleFilter::from_files(Some(&p), None).unwrap();
        assert!(f.keeps("HG2") && !f.keeps("HG3"));
    }
}
