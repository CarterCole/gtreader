//! Convert a VCF (plain, gzip or BGZF) to BGZF BCF with a CSI index, using noodles
//! alone (no htslib needed). Slow, but handy for making test and benchmark data.
//!
//! ```text
//! cargo run --release --example convert -- in.vcf.gz out.bcf [max_records]
//! ```

use noodles::vcf::variant::io::Write as _;
use std::fs::File;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: convert <in.vcf[.gz]> <out.bcf> [max_records]");
        std::process::exit(2);
    }
    let max: usize = args.get(2).map(|s| s.parse()).transpose()?.unwrap_or(usize::MAX);
    let mut r = noodles::vcf::io::reader::Builder::default().build_from_path(&args[0])?;
    let header = r.read_header()?;
    let mut w = noodles::bcf::io::Writer::new(File::create(&args[1])?);
    w.write_header(&header)?;
    let mut n = 0;
    for rec in r.record_bufs(&header).take(max) {
        w.write_variant_record(&header, &rec?)?;
        n += 1;
        if n % 50_000 == 0 {
            eprintln!("{n} records");
        }
    }
    w.try_finish()?;
    drop(w);
    let csi = noodles::bcf::fs::index(&args[1])?;
    noodles::csi::fs::write(format!("{}.csi", args[1]), &csi)?;
    eprintln!("wrote {} ({n} records) and its .csi index", args[1]);
    Ok(())
}
