//! Write a tabix (`.tbi`) index for a BGZF VCF, or a CSI (`.csi`) index for a BCF,
//! with noodles alone (no htslib needed).
//!
//! ```text
//! cargo run --release --example index -- file.vcf.gz   # writes file.vcf.gz.tbi
//! cargo run --release --example index -- file.bcf      # writes file.bcf.csi
//! ```

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("usage: index <file.vcf.gz|file.bcf>")?;
    let reader = gtreader::Reader::open(&path)?;
    match reader.format() {
        gtreader::Format::Bgzf => match noodles::vcf::fs::index(&path)? {
            noodles::vcf::Index::Tabix(i) => {
                noodles::tabix::fs::write(format!("{path}.tbi"), &i)?;
                eprintln!("wrote {path}.tbi");
            }
            noodles::vcf::Index::Csi(i) => {
                noodles::csi::fs::write(format!("{path}.csi"), &i)?;
                eprintln!("wrote {path}.csi");
            }
        },
        gtreader::Format::Bcf => {
            noodles::csi::fs::write(format!("{path}.csi"), &noodles::bcf::fs::index(&path)?)?;
            eprintln!("wrote {path}.csi");
        }
        f => return Err(format!("{path}: {f:?} input cannot be indexed; compress it with bgzip").into()),
    }
    Ok(())
}
