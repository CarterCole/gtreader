//! Fast, parallel reading of genotypes from VCF and BCF files.
//!
//! `gtreader` decodes the fields most genotype pipelines need (CHROM, POS, ID, REF,
//! ALT and GT) and skips the rest. GT values become compact one-byte allele
//! codes, two per sample, and the phasing of each call is kept. Record lines are
//! parsed in parallel batches with [rayon], while a background thread
//! decompresses the input, which is several times faster than building full
//! record objects for panels with thousands of samples.
//!
//! - **Inputs:** VCF, gzip VCF, BGZF VCF (`.vcf.gz`) and BGZF BCF, detected from
//!   the file contents. [noodles] handles BGZF, the BCF header and the indexes;
//!   VCF lines and BCF records are decoded by this crate, in parallel.
//! - **Samples:** keep all, an include list, an exclude list, or both ([`SampleFilter`]).
//! - **Regions:** `chr:start-end` ([`Region`]). With a `.tbi` or `.csi` index the
//!   reader seeks to the region; without one it streams and filters.
//! - **Genotypes:** `ploidy` allele codes per sample (default 2; see
//!   [`ReaderBuilder::ploidy`]): an allele index, [`MISSING`] for `.`, or
//!   [`ABSENT`] for a slot the call doesn't use, such as the second slot of a
//!   haploid call ([`Record`]).
//!
//! ```no_run
//! use gtreader::{Reader, SampleFilter, ABSENT};
//!
//! let mut reader = Reader::builder()
//!     .threads(8)
//!     .samples(SampleFilter::exclude(["NA12878"]))
//!     .open("cohort.vcf.gz")?;
//! println!("{} samples", reader.samples().len());
//! let mut alt_alleles = 0u64;
//! for batch in &mut reader {
//!     for rec in batch? {
//!         alt_alleles += rec.gt.iter().filter(|&&a| a != 0 && a < ABSENT).count() as u64;
//!     }
//! }
//! println!("{alt_alleles} non-reference alleles");
//! # Ok::<(), gtreader::Error>(())
//! ```
//!
//! [rayon]: https://docs.rs/rayon
//! [noodles]: https://docs.rs/noodles

#![warn(missing_docs)]

mod bcf;
mod error;
mod header;
mod reader;
mod record;
mod region;
mod samples;

pub use error::{Error, Result};
pub use header::{Contig, Header};
pub use reader::{Format, Reader, ReaderBuilder};
pub use record::{ABSENT, MAX_ALLELE, MISSING, Record, codes_as_i8, parse_gt, parse_gt_into, parse_line};
pub use region::{Region, norm_chrom};
pub use samples::{SampleFilter, read_id_list};
