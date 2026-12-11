//! Time reading every genotype of a VCF/BCF.
//!
//! ```text
//! cargo run --release --example bench -- ALL.chr22.phase3.vcf.gz \
//!     [--threads 8] [--decompress-threads K] [--region 22:16000000-20000000] \
//!     [--samples N] [--ploidy P] [--decompress-only]
//! ```
//!
//! `--samples N` keeps the first N samples. `--decompress-only` just inflates the
//! BGZF stream with the same number of workers, a lower bound for reading the file.

use gtreader::{ABSENT, MISSING, Reader, Region, SampleFilter};
use std::io::Read;
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let mut path = None;
    let mut threads = None;
    let mut decompress = None;
    let mut region = None;
    let mut n_samples = None;
    let mut decompress_only = false;
    let mut ploidy = None;
    while let Some(a) = args.next() {
        match a.as_str() {
            "--threads" => threads = Some(args.next().ok_or("--threads N")?.parse::<usize>()?),
            "--decompress-threads" => decompress = Some(args.next().ok_or("--decompress-threads K")?.parse::<usize>()?),
            "--region" => region = Some(Region::parse(&args.next().ok_or("--region R")?)?),
            "--samples" => n_samples = Some(args.next().ok_or("--samples N")?.parse::<usize>()?),
            "--decompress-only" => decompress_only = true,
            "--ploidy" => ploidy = Some(args.next().ok_or("--ploidy P")?.parse::<u8>()?),
            _ if path.is_none() => path = Some(a),
            _ => return Err(format!("unexpected argument {a}").into()),
        }
    }
    let path = path.ok_or("usage: bench <file.vcf.gz|file.bcf> [--threads N] ...")?;

    if decompress_only {
        let workers = std::num::NonZero::new(decompress.or(threads).unwrap_or(4)).unwrap();
        let t = Instant::now();
        let mut r = noodles::bgzf::io::MultithreadedReader::with_worker_count(workers, std::fs::File::open(&path)?);
        let mut buf = vec![0u8; 1 << 20];
        let mut total = 0u64;
        loop {
            let n = r.read(&mut buf)?;
            if n == 0 {
                break;
            }
            total += n as u64;
        }
        let s = t.elapsed().as_secs_f64();
        println!("decompress-only workers={workers} bytes={total} seconds={s:.2} MB/s={:.0}", total as f64 / s / 1e6);
        return Ok(());
    }

    let t = Instant::now();
    let mut b = Reader::builder();
    if let Some(n) = threads {
        b = b.threads(n);
    }
    if let Some(k) = decompress {
        b = b.decompress_threads(k);
    }
    if let Some(rg) = region {
        b = b.region(rg);
    }
    if let Some(p) = ploidy {
        b = b.ploidy(p);
    }
    if let Some(n) = n_samples {
        let probe = Reader::open(&path)?;
        b = b.samples(SampleFilter::include(probe.header().samples.iter().take(n).cloned()));
    }
    let mut reader = b.open(&path)?;
    let n_kept = reader.samples().len();
    let (mut records, mut alt, mut missing, mut absent) = (0u64, 0u64, 0u64, 0u64);
    while let Some(batch) = reader.next_batch()? {
        records += batch.len() as u64;
        for rec in &batch {
            for &a in &rec.gt {
                match a {
                    0 => {}
                    MISSING => missing += 1,
                    ABSENT => absent += 1,
                    _ => alt += 1,
                }
            }
        }
    }
    let s = t.elapsed().as_secs_f64();
    let gts = records * n_kept as u64;
    println!(
        "format={:?} threads={} samples={n_kept} records={records} genotypes={gts} seconds={s:.2} \
         Mgt/s={:.0} records/s={:.0} index={} alt_alleles={alt} missing={missing} absent={absent}",
        reader.format(),
        threads.map_or("default".to_string(), |n| n.to_string()),
        gts as f64 / s / 1e6,
        records as f64 / s,
        reader.used_index(),
    );
    Ok(())
}
