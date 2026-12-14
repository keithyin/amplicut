use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use anyhow::{Context, Result};

use crate::cutter::Matched;
use crate::dna;
use crate::fastq::FastqRecord;
use crate::naming;

/// Summary of the files written for one input FASTQ.
#[derive(Debug, Clone, Copy, Default)]
pub struct OutputSummary {
    pub files_created: usize,
    pub bytes_written: u64,
}

/// Reusable buffers for writing one FASTQ record.
#[derive(Default)]
struct RecordScratch {
    seq: Vec<u8>,
    qual: Vec<u8>,
    name: Vec<u8>,
    plus: Vec<u8>,
}

/// Writes one input file's per-primer and unmatched FASTQ outputs.
pub struct FileOutputs {
    writers: Vec<Option<BufWriter<File>>>,
    writer_paths: Vec<PathBuf>,
    unmatched: Option<BufWriter<File>>,
    scratch: RecordScratch,
    bytes_written: u64,
    files_created: usize,
}

impl FileOutputs {
    pub fn new(
        out_dir: &std::path::Path,
        label: &str,
        primer_names: &[String],
        keep_unmatched: bool,
    ) -> Result<Self> {
        let safe_primers = naming::safe_primer_names(primer_names);
        let writer_paths = safe_primers
            .iter()
            .map(|name| out_dir.join(format!("{label}__{name}.fastq")))
            .collect();
        let (unmatched, files_created) = if keep_unmatched {
            let path = out_dir.join(format!("{label}__unmatched.fastq"));
            let file = File::create(&path)
                .with_context(|| format!("cannot create output {}", path.display()))?;
            (Some(BufWriter::new(file)), 1)
        } else {
            (None, 0)
        };

        Ok(Self {
            writers: (0..primer_names.len()).map(|_| None).collect(),
            writer_paths,
            unmatched,
            scratch: RecordScratch::default(),
            bytes_written: 0,
            files_created,
        })
    }

    /// `fragment` is the 1-based fragment index when a read was split into
    /// several amplicons (`--split-multi`); it is appended as `/{i}` to the
    /// record name and to a non-empty plus-line name.
    pub fn write_matched(
        &mut self,
        record: &FastqRecord,
        matched: &Matched,
        fragment: Option<usize>,
    ) -> Result<()> {
        let idx = matched.primer_idx;
        if self.writers[idx].is_none() {
            let path = &self.writer_paths[idx];
            let file = File::create(path)
                .with_context(|| format!("cannot create output {}", path.display()))?;
            self.writers[idx] = Some(BufWriter::new(file));
            self.files_created += 1;
        }

        let seq = &record.seq[matched.output_start..matched.output_end];
        let qual = &record.qual[matched.output_start..matched.output_end];
        let writer = self.writers[idx].as_mut().expect("writer was just created");
        let written = write_record(
            writer,
            record,
            seq,
            qual,
            matched.reverse_output,
            fragment,
            &mut self.scratch,
        )?;
        self.bytes_written += written;
        Ok(())
    }

    pub fn write_unmatched(&mut self, record: &FastqRecord) -> Result<()> {
        let Some(writer) = self.unmatched.as_mut() else {
            return Ok(());
        };
        let written = write_record(
            writer,
            record,
            &record.seq,
            &record.qual,
            false,
            None,
            &mut self.scratch,
        )?;
        self.bytes_written += written;
        Ok(())
    }

    pub fn finish(mut self) -> Result<OutputSummary> {
        for writer in self.writers.iter_mut().flatten() {
            writer.flush().context("cannot flush primer output")?;
        }
        if let Some(writer) = self.unmatched.as_mut() {
            writer.flush().context("cannot flush unmatched output")?;
        }
        Ok(OutputSummary {
            files_created: self.files_created,
            bytes_written: self.bytes_written,
        })
    }
}

fn write_record<W: Write>(
    writer: &mut W,
    record: &FastqRecord,
    seq: &[u8],
    qual: &[u8],
    reverse: bool,
    fragment: Option<usize>,
    scratch: &mut RecordScratch,
) -> std::io::Result<u64> {
    let plus_src: &[u8] = if record.plus.is_empty() {
        b"+"
    } else {
        record.plus.as_slice()
    };
    let (name, plus): (&[u8], &[u8]) = if let Some(index) = fragment {
        // Fragmented record: append `/{index}` to the read name and, when the
        // plus line carries a name, to the plus line as well.
        let suffix = format!("/{index}");
        scratch.name.clear();
        scratch.name.extend_from_slice(&record.name);
        scratch.name.extend_from_slice(suffix.as_bytes());
        scratch.plus.clear();
        if plus_src.len() > 1 {
            scratch.plus.extend_from_slice(plus_src);
            scratch.plus.extend_from_slice(suffix.as_bytes());
        }
        let plus = if scratch.plus.is_empty() {
            plus_src
        } else {
            scratch.plus.as_slice()
        };
        (scratch.name.as_slice(), plus)
    } else {
        (record.name.as_slice(), plus_src)
    };

    writer.write_all(b"@")?;
    writer.write_all(name)?;
    writer.write_all(b"\n")?;
    if reverse {
        dna::reverse_complement_into(seq, &mut scratch.seq);
        scratch.qual.clear();
        scratch.qual.extend(qual.iter().rev());
        writer.write_all(&scratch.seq)?;
        writer.write_all(b"\n")?;
        writer.write_all(plus)?;
        writer.write_all(b"\n")?;
        writer.write_all(&scratch.qual)?;
    } else {
        writer.write_all(seq)?;
        writer.write_all(b"\n")?;
        writer.write_all(plus)?;
        writer.write_all(b"\n")?;
        writer.write_all(qual)?;
    }
    writer.write_all(b"\n")?;
    Ok((name.len() + plus.len() + seq.len() + qual.len() + 6) as u64)
}

/// Builds the per-primer output path used by both the writer and the merge step.
pub fn primer_output_path(out_dir: &std::path::Path, label: &str, safe_primer: &str) -> PathBuf {
    out_dir.join(format!("{label}__{safe_primer}.fastq"))
}

/// Builds the unmatched output path.
pub fn unmatched_output_path(out_dir: &std::path::Path, label: &str) -> PathBuf {
    out_dir.join(format!("{label}__unmatched.fastq"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cutter::{AnchorKind, Matched};
    use crate::matcher::Orient;

    fn temp_dir(tag: &str) -> PathBuf {
        let mut path = std::env::temp_dir();
        path.push(format!("amplicut_output_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    fn matched(primer_idx: usize, orient: Orient, start: usize, end: usize) -> Matched {
        Matched {
            primer_idx,
            orient,
            output_start: start,
            output_end: end,
            reverse_output: orient == Orient::Reverse,
            inner_len: end - start,
            rescued: false,
            multi_pair: false,
            anchor_left: AnchorKind::Exact,
            anchor_right: AnchorKind::Exact,
        }
    }

    #[test]
    fn writes_forward_and_reverse_records_with_synced_quality() {
        let dir = temp_dir("write");
        let names = vec!["P1".to_string(), "P2".to_string()];
        let mut outputs = FileOutputs::new(&dir, "sample", &names, false).unwrap();

        let forward = FastqRecord {
            name: b"r1".to_vec(),
            plus: b"+".to_vec(),
            seq: b"TTACGTAC".to_vec(),
            qual: b"ABCDEFGH".to_vec(),
        };
        outputs
            .write_matched(&forward, &matched(0, Orient::Forward, 2, 6), None)
            .unwrap();

        let reverse = FastqRecord {
            name: b"r2".to_vec(),
            plus: b"+".to_vec(),
            seq: b"TTACGTAC".to_vec(),
            qual: b"ABCDEFGH".to_vec(),
        };
        outputs
            .write_matched(&reverse, &matched(0, Orient::Reverse, 2, 6), None)
            .unwrap();
        outputs.finish().unwrap();

        let text = std::fs::read_to_string(dir.join("sample__P1.fastq")).unwrap();
        assert_eq!(text, "@r1\nACGT\n+\nCDEF\n@r2\nACGT\n+\nFEDC\n");
        assert!(!dir.join("sample__P2.fastq").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn writes_unmatched_reads_unchanged() {
        let dir = temp_dir("unmatched");
        let names = vec!["P1".to_string()];
        let mut outputs = FileOutputs::new(&dir, "sample", &names, true).unwrap();
        let record = FastqRecord {
            name: b"r1".to_vec(),
            seq: b"ACGT".to_vec(),
            plus: b"+".to_vec(),
            qual: b"IIII".to_vec(),
        };
        outputs.write_unmatched(&record).unwrap();
        let summary = outputs.finish().unwrap();
        assert_eq!(summary.files_created, 1);
        let text = std::fs::read_to_string(dir.join("sample__unmatched.fastq")).unwrap();
        assert_eq!(text, "@r1\nACGT\n+\nIIII\n");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn preserves_plus_lines_in_output() {
        let dir = temp_dir("plus");
        let names = vec!["P1".to_string()];
        let mut outputs = FileOutputs::new(&dir, "sample", &names, false).unwrap();
        let record = FastqRecord {
            name: b"r1".to_vec(),
            seq: b"TTACGT".to_vec(),
            plus: b"+r1".to_vec(),
            qual: b"ABCDEF".to_vec(),
        };
        outputs
            .write_matched(&record, &matched(0, Orient::Forward, 2, 6), None)
            .unwrap();
        outputs.finish().unwrap();
        let text = std::fs::read_to_string(dir.join("sample__P1.fastq")).unwrap();
        assert_eq!(
            text,
            "@r1
ACGT
+r1
CDEF
"
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn keep_unmatched_false_skips_the_file() {
        let dir = temp_dir("drop");
        let names = vec!["P1".to_string()];
        let mut outputs = FileOutputs::new(&dir, "sample", &names, false).unwrap();
        let record = FastqRecord {
            name: b"r1".to_vec(),
            seq: b"ACGT".to_vec(),
            plus: b"+".to_vec(),
            qual: b"IIII".to_vec(),
        };
        outputs.write_unmatched(&record).unwrap();
        let summary = outputs.finish().unwrap();
        assert_eq!(summary.files_created, 0);
        assert!(!dir.join("sample__unmatched.fastq").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn fragment_index_is_appended_to_names() {
        let dir = temp_dir("fragment");
        let names = vec!["P1".to_string(), "P2".to_string()];
        let mut outputs = FileOutputs::new(&dir, "sample", &names, false).unwrap();
        let record = FastqRecord {
            name: b"r1".to_vec(),
            seq: b"TTACGTAC".to_vec(),
            plus: b"+r1".to_vec(),
            qual: b"ABCDEFGH".to_vec(),
        };
        outputs
            .write_matched(&record, &matched(0, Orient::Forward, 2, 6), Some(1))
            .unwrap();
        outputs
            .write_matched(&record, &matched(1, Orient::Forward, 2, 6), Some(2))
            .unwrap();
        outputs.finish().unwrap();
        let p1 = std::fs::read_to_string(dir.join("sample__P1.fastq")).unwrap();
        let p2 = std::fs::read_to_string(dir.join("sample__P2.fastq")).unwrap();
        assert_eq!(p1, "@r1/1\nACGT\n+r1/1\nCDEF\n");
        assert_eq!(p2, "@r1/2\nACGT\n+r1/2\nCDEF\n");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
