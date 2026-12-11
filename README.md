# gtreader

Fast, parallel reading of **genotypes** from VCF and BCF files, in Rust.

`gtreader` reads the fields most genotype pipelines need (CHROM, POS, ID, REF,
ALT and GT) and skips the rest. GT values become compact one-byte allele codes,
two per sample, and each call keeps its phasing. A background thread
decompresses the input while record lines are parsed in parallel batches with
[rayon]. For panels with thousands of samples this is much faster than building
full record objects. [noodles] handles BGZF, BCF decoding and the indexes, so
the crate needs no htslib.

- **Inputs:** VCF, gzip VCF, BGZF VCF (`.vcf.gz`) and BGZF BCF, detected
  from the file contents rather than the name.
- **Samples:** keep all of them, an include list, an exclude list, or both.
  Kept samples come out in header order.
- **Regions:** `chr:start-end`, `chr:start-`, `chr:pos` or `chr` (1-based,
  inclusive; `chr22` matches `22`). With a `.tbi` or `.csi` index next to a
  BGZF VCF or BCF, the reader seeks straight to the region. Otherwise it
  streams and filters.
- **Genotypes:** an allele index per haplotype (`0` = REF), `MISSING` (255)
  for `.`, and `ABSENT` (254) for the second allele of a haploid call. `phased`
  is true for `|` and for haploid calls. A one-digit diploid call such as
  `0|1` takes a fast path.

## Usage

```toml
[dependencies]
gtreader = "0.1"
```

The default `libdeflate` feature inflates BGZF with libdeflate (C, compiled by
the `cc` crate). With `default-features = false` the crate is pure Rust and
uses zlib-rs, at about 45% more CPU per file.

```rust
use gtreader::{Reader, Region, SampleFilter, ABSENT, MISSING};

fn main() -> Result<(), gtreader::Error> {
    let mut reader = Reader::builder()
        .threads(8) // total thread budget
        .region(Region::parse("22:16050000-17000000")?) // index seek if .tbi/.csi exists
        .samples(SampleFilter::include(["HG00096", "HG00097"]))
        .open("ALL.chr22.phase3.vcf.gz")?;

    println!("samples: {:?}", reader.samples());
    let (mut het, mut missing, mut haploid) = (0, 0, 0);
    while let Some(batch) = reader.next_batch()? {
        for rec in &batch {
            for s in 0..rec.n_samples() {
                match rec.genotype(s) {
                    (MISSING, _) | (_, MISSING) => missing += 1,
                    (_, ABSENT) => haploid += 1,
                    (a, b) if a != b => het += 1, // rec.phased[s] says if it is phased
                    _ => {}
                }
            }
        }
    }
    println!("het={het} missing={missing} haploid={haploid}");
    Ok(())
}
```

`Reader` is also an `Iterator<Item = Result<Vec<Record>>>`, and `read_all()`
collects everything that is left.

## API

| Item | What it is |
|---|---|
| `Reader::open(path)` | Open with defaults: all samples, the whole file, rayon's global pool. |
| `Reader::builder()` → `ReaderBuilder` | `.threads(n)`, `.decompress_threads(k)`, `.region(r)`, `.samples(f)`, `.batch_bytes(n)`, `.use_index(bool)`, `.open(path)`. |
| `Reader::next_batch()` | `Result<Option<Vec<Record>>>`: the next non-empty batch in file order. |
| `Reader::header()`, `samples()`, `format()`, `used_index()`, `lines_read()` | Header (all samples), kept sample names, detected `Format`, whether an index seek happened, record lines read. |
| `Record` | `chrom`, `pos`, `id`, `ref_allele`, `alts`, `gt` (2 codes per kept sample), `phased`; `genotype(s)`, `is_haploid(s)`, `is_missing(s)`, `n_alleles()`. |
| `Header` | `meta` (every `##` line), `samples`, `contigs`; `file_format()`, `meta_value(key)`. |
| `Region` | `Region::parse("chr:start-end")`, `FromStr`, `Display`, `contains(chrom, pos)`. |
| `SampleFilter` | `all()`, `include(ids)`, `exclude(ids)`, `.and_exclude(ids)`, `from_files(include, exclude)`, `keeps(id)`. |
| `parse_gt`, `parse_line` | The GT and record-line parsers, for callers with their own I/O. |
| `MISSING`, `ABSENT`, `MAX_ALLELE` | Allele codes 255 and 254, and the largest allele index (253). |
| `Error` | `Io`, `Header`, `Record`, `Region`, `Unsupported`. |

### Threads

Without `.threads(n)` the reader parses on rayon's global pool and runs one BGZF
worker per core. With `.threads(n)` it builds its own parse pool and splits `n`
between parsing and BGZF decompression, half each by default.
`.decompress_threads(k)` changes the split. One more light thread feeds the
pipeline (and for BCF one thread converts records to text).

### Limits

- Polyploid calls and allele indices above 253 are errors (`Error::Unsupported`).
- BCF records are converted to VCF text by noodles on one thread and then go
  through the same parser, so BCF is slower than BGZF VCF.
- Region queries assume the file is sorted by position within each chromosome,
  as `bgzip`/`tabix` require. Without an index, reading stops at the first record
  past the region's end on its chromosome.
- Uncompressed BCF is not supported.

## Benchmark

`examples/bench.rs` reads every GT of 1000 Genomes phase 3 chr22
(`ALL.chr22.phase3.vcf.gz`: 1,103,547 records × 2,504 samples, which is 2.76
billion genotypes, 205 MB compressed and 11.2 GB as text) and tallies the allele
codes:

```sh
cargo run --release --example bench -- ALL.chr22.phase3.vcf.gz --threads 8
```

Results on an Apple M4 Max (16 cores), run with `nice -n 10` and `--threads 8`.
**The machine was heavily loaded during these runs** by other jobs (load average
250–310 on 16 cores). Wall times are therefore much slower than an idle
machine would give, and they vary from run to run. CPU time (user + sys) is the
more reliable figure.

| Run | Wall | CPU (user+sys) | Genotypes/s (wall) | Peak RSS |
|---|---:|---:|---:|---:|
| Full chr22, libdeflate (default) | 21.4 s | 12.8 s | 129 M | 111 MB |
| Full chr22, zlib-rs (`default-features = false`) | 40.9 s | 18.7 s | 68 M | 134 MB |
| Region `22:30000000-35000000` with `.tbi` (149,638 records), zlib-rs | 4.2 s | 2.6 s | 90 M | 97 MB |
| Decompress only, 4 workers, libdeflate | 29.7 s | 2.9 s | n/a | 3 MB |
| Decompress only, 4 workers, zlib-rs | 22.5 s | 8.5 s | n/a | 3 MB |

What the CPU column shows:

- Parsing all 2.76 billion genotypes costs about 10 CPU-seconds, which is about
  1.1 GB of VCF text per core-second.
- With libdeflate, a full read of chr22 costs about 13 CPU-seconds in total.
  On an idle 8-core budget it should therefore finish in a few seconds.

The region query used a tabix index written by `examples/index.rs`, and read
only the indexed blocks.

## Tests

`cargo test` runs unit tests and integration tests on `tests/data`. The test
data is the first 1,500 chr22 records of the public 1000 Genomes phase 3 release
(`ALL.chr22.phase3.vcf.gz`) for six samples (HG00096 to HG00102), as BGZF VCF
with a tabix index and as BCF with a CSI index. `examples/make_fixture.rs`
rebuilds the data with noodles alone, and `examples/index.rs` writes a `.tbi` or
`.csi` index for any BGZF VCF or BCF:

```sh
cargo run --release --example make_fixture -- ALL.chr22.phase3.vcf.gz tests/data
```

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.

The test data comes from the 1000 Genomes Project, which released it without
restrictions on use.

[rayon]: https://docs.rs/rayon
[noodles]: https://docs.rs/noodles
