//! Build the small test fixtures in `tests/data` from a public 1000 Genomes VCF.
//!
//! ```text
//! cargo run --release --example make_fixture -- \
//!     ALL.chr22.phase3.vcf.gz tests/data [records=1500] [samples=6]
//! ```
//!
//! Writes `chr22_1kg.vcf.gz` (BGZF) with a tabix index, and `chr22_1kg.bcf` with a
//! CSI index, both holding the first `records` records and the first `samples`
//! samples. Only `noodles` is needed; htslib is not.

use noodles::bgzf;
use noodles::vcf::variant::io::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::PathBuf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: make_fixture <input.vcf.gz> <out_dir> [records=1500] [samples=6]");
        std::process::exit(2);
    }
    let input = &args[0];
    let out_dir = PathBuf::from(&args[1]);
    let n_records: usize = args.get(2).map(|s| s.parse()).transpose()?.unwrap_or(1500);
    let n_samples: usize = args.get(3).map(|s| s.parse()).transpose()?.unwrap_or(6);
    std::fs::create_dir_all(&out_dir)?;

    // 1. Cut the text: header, plus the first records with the first samples.
    let vcf_path = out_dir.join("chr22_1kg.vcf.gz");
    {
        let src = BufReader::new(bgzf::io::Reader::new(File::open(input)?));
        let mut w = bgzf::io::Writer::new(File::create(&vcf_path)?);
        let mut kept = 0;
        for line in src.lines() {
            let line = line?;
            if line.starts_with("##") {
                writeln!(w, "{line}")?;
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            let end = cols.len().min(9 + n_samples);
            writeln!(w, "{}", cols[..end].join("\t"))?;
            if !line.starts_with('#') {
                kept += 1;
                if kept == n_records {
                    break;
                }
            }
        }
        w.finish()?;
        eprintln!("wrote {} ({kept} records)", vcf_path.display());
    }
    match noodles::vcf::fs::index(&vcf_path)? {
        noodles::vcf::Index::Tabix(tbi) => noodles::tabix::fs::write(out_dir.join("chr22_1kg.vcf.gz.tbi"), &tbi)?,
        noodles::vcf::Index::Csi(csi) => noodles::csi::fs::write(out_dir.join("chr22_1kg.vcf.gz.csi"), &csi)?,
    }

    // 2. The same records as BCF, via noodles.
    let bcf_path = out_dir.join("chr22_1kg.bcf");
    {
        let mut r = noodles::vcf::io::reader::Builder::default().build_from_path(&vcf_path)?;
        let header = r.read_header()?;
        let mut w = noodles::bcf::io::Writer::new(File::create(&bcf_path)?);
        w.write_header(&header)?;
        let mut n = 0;
        for rec in r.record_bufs(&header) {
            w.write_variant_record(&header, &rec?)?;
            n += 1;
        }
        w.try_finish()?;
        eprintln!("wrote {} ({n} records)", bcf_path.display());
    }
    let csi = noodles::bcf::fs::index(&bcf_path)?;
    noodles::csi::fs::write(out_dir.join("chr22_1kg.bcf.csi"), &csi)?;
    Ok(())
}
