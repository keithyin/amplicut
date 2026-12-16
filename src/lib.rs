// The large `json!` literal in the report manifest needs more macro
// expansion depth than the default limit.
#![recursion_limit = "512"]

//! Primer cutting for long-read SSR FASTQ data.
//!
//! Two layers are available:
//!
//! - Low-level per-read processing: [`load_primers`], [`Cutter`] and
//!   [`Cutter::classify`]. Nothing is written to disk; callers decide what to
//!   do with each [`Outcome`]. [`Matched::extract`] returns the cut sequence
//!   and quality in output orientation.
//! - High-level batch processing: [`pipeline::run`] with a [`Config`] writes
//!   per-primer FASTQ files and reports and returns a [`pipeline::RunSummary`].
//!
//! The crate emits `tracing` events but never installs a subscriber; callers
//! choose how to record logs.
//!
//! # Per-read example
//!
//! ```
//! use amplicut::{CutParams, Cutter, FastqRecord, Outcome, Primer};
//!
//! let primers = vec![Primer {
//!     name: "P1".into(),
//!     forward: "ACGTACGTACGTACGTACGT".into(),
//!     reverse: "TTGCAAGCTTGCAAGCTTGC".into(),
//! }];
//! let params = CutParams {
//!     min_span: 50,
//!     max_span: 800,
//!     min_inner_len: 15,
//!     max_edits: 2,
//!     trim_primer: true,
//!     normalize_orientation: true,
//!     seed_len: 12,
//!     split_multi: false,
//! };
//! let mut cutter = Cutter::new(&primers, params)?;
//!
//! let mut record = FastqRecord {
//!     name: b"read1".to_vec(),
//!     seq: b"ACGTACGTACGTACGTACGTGATTACAGATTACAGATTACAGCAAGCTTGCACGCAGTTGC".to_vec(),
//!     plus: b"+".to_vec(),
//!     qual: vec![b'I'; 68],
//! };
//! if let Outcome::Matched(matched) = cutter.classify(&record.seq) {
//!     let (seq, qual) = matched.extract(&record);
//!     assert_eq!(seq, b"GATTACAGATTACAGATTACA");
//!     assert_eq!(qual.len(), seq.len());
//! }
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Batch example
//!
//! ```no_run
//! use std::path::PathBuf;
//! use amplicut::{Config, ProgressMode};
//!
//! let mut config = Config::default();
//! config.inputs = vec![PathBuf::from("reads.fastq")];
//! config.primer_file = PathBuf::from("primers.tsv");
//! config.out_dir = PathBuf::from("out");
//! config.progress = ProgressMode::Never;
//!
//! let summary = amplicut::pipeline::run(&config)?;
//! println!("{} reads, {} matched", summary.reads, summary.matched);
//! # Ok::<(), anyhow::Error>(())
//! ```

mod discover;
mod dna;
mod matcher;
mod merge;
mod naming;
mod output;
mod progress;
mod report;
mod stats;

pub mod config;
pub mod cutter;
pub mod fastq;
pub mod pipeline;
pub mod primers;
pub mod qc;

pub use config::{Config, ProgressMode};
pub use cutter::{CutParams, Cutter, Matched, MultiMatched, Outcome, Unmatched, UnmatchedReason};
pub use fastq::FastqRecord;
pub use pipeline::RunSummary;
pub use primers::{Primer, load_primers};

/// Runs `f` while any active progress bars are suspended. Used by the CLI's
/// logging writer; not part of the stable library API.
#[doc(hidden)]
pub fn with_progress_suspended<R>(f: impl FnOnce() -> R) -> R {
    progress::with_progress_suspended(f)
}
