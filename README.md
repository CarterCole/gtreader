![GTREADER](.github/banner.png)

# gtreader

Fast, parallel reading of **genotypes** from VCF and BCF files, in Rust.

`gtreader` reads the fields most genotype pipelines need (CHROM, POS, ID, REF,
ALT and GT) and skips the rest. GT values become compact one-byte allele codes,
`ploidy` per sample (2 by default), and each call keeps its phasing. A
background thread decompresses the input while records are decoded in parallel
batches with [rayon]. VCF lines go through a hand-written parser. BCF records
are decoded straight from their binary layout, so packed BCF genotypes never
become text. For panels with thousands of samples this is much faster than
building full record objects. [noodles] handles BGZF, the BCF header and the
indexes, so the crate needs no htslib.

- **Inputs:** VCF, gzip VCF, BGZF VCF (`.vcf.gz`) and BGZF BCF, detected
  from the file contents rather than the name.
- **Samples:** keep all of them, an include list, an exclude list, or both.
  Kept samples come out in header order.
- **Regions:** `chr:start-end`, `chr:start-`, `chr:pos` or `chr` (1-based,
  inclusive; `chr22` matches `22`). With a `.tbi` or `.csi` index next to a
  BGZF VCF or BCF, the reader seeks straight to the region. Otherwise it
  streams and filters.
- **Genotypes:** `ploidy` allele codes per sample (default 2, set with
  `.ploidy(n)`): an allele index (`0` = REF), `MISSING` (255) for `.`, or
  `ABSENT` (254) for a slot the call doesn't use, such as the second slot of a
  haploid call. `phased` is true when every separator is `|`, and for one-allele
  calls. One-digit calls such as `0|1` or `0/0/1/1` take a fast path.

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
| `Reader::builder()` → `ReaderBuilder` | `.threads(n)`, `.decompress_threads(k)`, `.region(r)`, `.samples(f)`, `.batch_bytes(n)`, `.use_index(bool)`, `.ploidy(n)`, `.open(path)`. |
| `Reader::next_batch()` | `Result<Option<Vec<Record>>>`: the next non-empty batch in file order. |
| `Reader::header()`, `samples()`, `format()`, `ploidy()`, `used_index()`, `lines_read()` | Header (all samples), kept sample names, detected `Format`, allele slots per sample, whether an index seek happened, record lines read. |
| `Record` | `chrom`, `pos`, `id`, `ref_allele`, `alts`, `ploidy`, `gt` (`ploidy` codes per kept sample), `phased`; `alleles(s)`, `genotype(s)` (diploid shortcut), `call_ploidy(s)`, `is_haploid(s)`, `is_missing(s)`, `n_alleles()`. |
| `Header` | `meta` (every `##` line), `samples`, `contigs`; `file_format()`, `meta_value(key)`. |
| `Region` | `Region::parse("chr:start-end")`, `FromStr`, `Display`, `contains(chrom, pos)`; converts to and from `noodles::core::Region`. |
| `SampleFilter` | `all()`, `include(ids)`, `exclude(ids)`, `.and_exclude(ids)`, `from_files(include, exclude)`, `keeps(id)`. |
| `parse_gt`, `parse_gt_into`, `parse_line` | The GT parsers (diploid, and any ploidy into a slice) and the record-line parser, for callers with their own I/O. |
| `MISSING`, `ABSENT`, `MAX_ALLELE` | Allele codes 255 and 254, and the largest allele index (253). |
| `Record::gt_i8()`, `codes_as_i8` | The same codes as `i8`, with no copy: VCF Zarr's `call_genotype` encoding (see below). |
| `Error` | `Io`, `Header`, `Record`, `Region`, `Unsupported`. |

### Threads

Without `.threads(n)` the reader parses on rayon's global pool and runs one BGZF
worker per core. With `.threads(n)` it builds its own parse pool and splits `n`
between parsing and BGZF decompression. By default a quarter goes to
decompression (at least one thread), because with libdeflate parsing costs about
five times as much CPU as inflating.
`.decompress_threads(k)` changes the split. One more light thread feeds the
pipeline.

### Ploidy

The reader stores `ploidy` slots per sample and pads shorter calls with `ABSENT`,
so one flat buffer holds mixed haploid, diploid and polyploid calls:

```text
.ploidy(4):  0/0/1/1 → [0, 0, 1, 1]    0|1 → [0, 1, ABSENT, ABSENT]    1 → [1, ABSENT, ABSENT, ABSENT]
```

Set it to the largest ploidy in the file. A call with more alleles than that is
an `Error::Unsupported` whose message names the `.ploidy(n)` to use. Ploidies 1
to 4 each get a parser compiled for that ploidy, so the default of 2 runs exactly
as fast as a diploid-only reader. A higher ploidy costs memory (`ploidy` bytes per
sample) and some speed for the padding (see the benchmark). Phasing is one flag per
call: a call that mixes `|` and `/` counts as unphased.

### Limits

- Allele indices above 253 are errors (`Error::Unsupported`), as are calls with
  more alleles than the reader's ploidy.
- Region queries assume the file is sorted by position within each chromosome,
  as `bgzip`/`tabix` require. Without an index, reading stops at the first record
  past the region's end on its chromosome.
- Uncompressed BCF is not supported.

### VCF Zarr layout

The allele codes match the [VCF Zarr] convention used by sgkit and bio2zarr.
`call_genotype` is an integer array of shape variants × samples × ploidy, with
-1 for a missing allele and -2 for fill (the unused slots of a call with fewer
alleles than the ploidy).
Our 255 and 254 are the same bits as `i8` -1 and -2, so `Record::gt_i8()` is a
VCF Zarr `call_genotype` row as it stands, and `phased` matches the per-call
`call_genotype_phased`. Allele indices above 127 would read as negative `i8`,
so check `n_alleles() <= 128` or widen the integer type.

### Compared with other Rust crates

| | gtreader | [noodles] `vcf` | [rust-htslib] `bcf` | [`vcf`] | [bed-reader] |
|---|---|---|---|---|---|
| One diploid call | 2 bytes + 1 phased flag, in one flat buffer per record (`ploidy` bytes at higher ploidy) | `Genotype(Vec<Allele>)`, each allele `Option<usize>` + phasing | `Genotype(Vec<GenotypeAllele>)`, decoded per sample | raw GT bytes | `i8`/`f32`/`f64` dosage 0–2 |
| Missing / haploid | 255 / 254 (`i8` -1 / -2) | `None` / one allele | `*Missing` / one allele | as written | -127 or NaN / not kept |
| Phasing | per call | per allele | per allele | as written | none |
| Polyploid | yes, up to the reader's `.ploidy(n)` | yes | yes | yes | no |
| Per-allele phasing (e.g. `0/1\|2`) | no, one flag per call | yes | yes | as written | no |
| Other fields (INFO, FORMAT) | skipped | all | all | all | n/a |
| Native code | optional libdeflate | none | htslib (C) | none | none |
| Coordinates | 1-based, inclusive | 1-based `Position` | 0-based `i64` | 1-based | 1-based `bp_position` |

gtreader is not a general VCF library. It decodes only what genotype pipelines
read, and it reads it into flat buffers. For other fields, or for writing VCF,
use noodles or rust-htslib. `Region` converts to and from `noodles::core::Region`.

## Benchmark

`examples/bench.rs` reads every GT of 1000 Genomes phase 3 chr22
(`ALL.chr22.phase3.vcf.gz`: 1,103,547 records × 2,504 samples, which is 2.76
billion genotypes, 205 MB compressed and 11.2 GB as text) and tallies the allele
codes:

```sh
cargo run --release --example bench -- ALL.chr22.phase3.vcf.gz --threads 8
```

Results on an Apple M4 Max (16 cores, 64 GB), run with `nice -n 10` while the
machine was otherwise quiet (load average about 5). Each figure is from one run.
Repeated full reads varied by about 3%; the short decompress-only runs varied
more (0.6–1.0 s with libdeflate).

| Run | Wall | CPU (user+sys) | Genotypes/s | Peak RSS |
|---|---:|---:|---:|---:|
| Full chr22, `--threads 8` (default split: 6 parse + 2 inflate) | 3.3 s | 10.9 s | 840 M | 76 MB |
| Full chr22, `--threads 8 --decompress-threads 4` | 3.5 s | 10.7 s | 792 M | 85 MB |
| Full chr22, `--threads 4` (3 parse + 1 inflate) | 4.1 s | 10.6 s | 677 M | 70 MB |
| Full chr22, zlib-rs (`default-features = false`), `--threads 8` | 3.6 s | 16.0 s | 778 M | 74 MB |
| 100 samples, `--threads 8` | 1.1 s | 7.4 s | 102 M | 60 MB |
| Region `22:30000000-35000000` with `.tbi` (149,638 records) | 0.44 s | 1.5 s | 844 M | 74 MB |
| Full chr22 read at `--ploidy 4` (every call padded to 4 slots) | 6.3 s | 17.7 s | 438 M | 84 MB |
| Decompress only, 4 workers, libdeflate | 1.0 s | 4.0 s | 10.8 GB/s of text | 3 MB |
| Decompress only, 4 workers, zlib-rs | 1.7 s | 8.1 s | 6.5 GB/s of text | 4 MB |

What the CPU column shows:

- Parsing all 2.76 billion genotypes costs about 7–8 CPU-seconds, roughly 1.5
  GB of VCF text per core-second.
- The pure-Rust build (zlib-rs) uses about 45% more CPU. On an idle machine its
  wall time is nearly the same, because parsing is the bottleneck.
- The default ploidy of 2 runs the same code as a diploid-only parser: 3
  interleaved runs before and after adding ploidy support averaged 10.31 and
  10.34 CPU-seconds.
- A diploid file read at ploidy 4 pays for writing twice the bytes and for the
  padding.

The region query used a tabix index written by `examples/index.rs`, and read
only the indexed blocks.

**BCF.** These runs used the first 300,000 chr22 records (751 million genotypes)
as BGZF BCF, written by `examples/convert.rs`. They are compared with the
earlier version, which had noodles convert each BCF record to VCF text on one
thread. Other jobs were running (load average 25–40), except for the old
conversion's 126 s run, which was taken at load 4; a second run under load took
197 s.

| Run, `--threads 8` | Wall | CPU (user+sys) | Genotypes/s |
|---|---:|---:|---:|
| Native BCF decoding | 0.9 s | 2.6 s | 835 M |
| Same file, old text conversion | 126 s | 126 s | 6 M |
| Region `22:20000000-21000000` with `.csi`, native | 0.10 s | 0.30 s | 536 M |
| Same region, old text conversion | 11.9 s | 12.3 s | 5 M |
| Full VCF chr22, alternated with the BCF runs | 3.6 s | 12.5 s | 770 M |

Per genotype, BCF costs about 25% less CPU than VCF text (3.4 ns against 4.5 ns
under the same load). Both decoders gave identical allele totals.

## Tests

`cargo test` runs unit tests and integration tests on `tests/data`. The test
data is the first 1,500 chr22 records of the public 1000 Genomes phase 3 release
(`ALL.chr22.phase3.vcf.gz`) for six samples (HG00096 to HG00102), as BGZF VCF
with a tabix index and as BCF with a CSI index. Other tests write awkward
records (haploid, missing, 70 ALT alleles, mixed ploidy) as both VCF and
noodles-written BCF and check that the two decoders agree exactly.

Three examples need only noodles, not htslib. `examples/make_fixture.rs` rebuilds
the test data, `examples/index.rs` writes a `.tbi` or `.csi` index for any BGZF
VCF or BCF, and `examples/convert.rs` turns any VCF into an indexed BCF:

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
[rust-htslib]: https://docs.rs/rust-htslib
[`vcf`]: https://docs.rs/vcf
[bed-reader]: https://docs.rs/bed-reader
[VCF Zarr]: https://github.com/sgkit-dev/vcf-zarr-spec
