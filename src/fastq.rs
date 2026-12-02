use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

/// One four-line FASTQ record. The header is stored without its leading `@`.
#[derive(Debug, Default, Clone)]
pub struct FastqRecord {
    pub name: Vec<u8>,
    pub seq: Vec<u8>,
    pub plus: Vec<u8>,
    pub qual: Vec<u8>,
}

impl FastqRecord {
    pub fn clear(&mut self) {
        self.name.clear();
        self.seq.clear();
        self.plus.clear();
        self.qual.clear();
    }

    pub fn seq_len(&self) -> usize {
        self.seq.len()
    }
}

/// Result of asking a reader for the next record.
#[derive(Debug)]
pub enum ReadOutcome {
    Record,
    Malformed { line: u64, reason: String },
    Eof,
}

/// Streaming four-line FASTQ reader with per-record error recovery.
pub struct FastqReader<R: BufRead> {
    reader: R,
    path: PathBuf,
    line_no: u64,
    line: Vec<u8>,
}

impl FastqReader<BufReader<File>> {
    pub fn open(path: &Path) -> Result<Self> {
        let file =
            File::open(path).with_context(|| format!("cannot open FASTQ {}", path.display()))?;
        let reader = BufReader::with_capacity(256 * 1024, file);
        Ok(Self::with_reader(reader, path))
    }
}

impl<R: BufRead> FastqReader<R> {
    pub fn with_reader(reader: R, path: &Path) -> Self {
        Self {
            reader,
            path: path.to_path_buf(),
            line_no: 0,
            line: Vec::with_capacity(1024),
        }
    }

    /// Reads the next record into `record`, reusing its allocations.
    pub fn next_record(&mut self, record: &mut FastqRecord) -> Result<ReadOutcome> {
        record.clear();

        let mut read = self.read_line()?;
        while read > 0 && self.line.is_empty() {
            read = self.read_line()?;
        }
        if read == 0 {
            return Ok(ReadOutcome::Eof);
        }

        if self.line.first() != Some(&b'@') {
            let line = self.line_no;
            self.skip_lines(3)?;
            return Ok(ReadOutcome::Malformed {
                line,
                reason: "header does not start with '@'".to_string(),
            });
        }
        record.name.extend_from_slice(trim_ascii(&self.line[1..]));

        if self.read_line()? == 0 {
            return Ok(self.truncated("sequence"));
        }
        record.seq.extend_from_slice(trim_ascii(&self.line));
        record.seq.make_ascii_uppercase();

        if self.read_line()? == 0 {
            return Ok(self.truncated("plus"));
        }
        let plus_ok = self.line.first() == Some(&b'+');
        record.plus.extend_from_slice(trim_ascii(&self.line));

        if self.read_line()? == 0 {
            return Ok(self.truncated("quality"));
        }
        record.qual.extend_from_slice(trim_ascii(&self.line));

        if !plus_ok {
            return Ok(ReadOutcome::Malformed {
                line: self.line_no.saturating_sub(3),
                reason: "plus line does not start with '+'".to_string(),
            });
        }
        if record.seq.is_empty() {
            return Ok(ReadOutcome::Malformed {
                line: self.line_no.saturating_sub(3),
                reason: "empty sequence".to_string(),
            });
        }
        if record.qual.len() != record.seq.len() {
            return Ok(ReadOutcome::Malformed {
                line: self.line_no.saturating_sub(3),
                reason: format!(
                    "sequence and quality lengths differ ({} vs {})",
                    record.seq.len(),
                    record.qual.len()
                ),
            });
        }
        Ok(ReadOutcome::Record)
    }

    fn truncated(&self, missing: &str) -> ReadOutcome {
        ReadOutcome::Malformed {
            line: self.line_no,
            reason: format!("truncated record while reading the {missing} line"),
        }
    }

    fn skip_lines(&mut self, count: usize) -> Result<()> {
        for _ in 0..count {
            if self.read_line()? == 0 {
                break;
            }
        }
        Ok(())
    }

    fn read_line(&mut self) -> Result<usize> {
        self.line.clear();
        let read = self
            .reader
            .read_until(b'\n', &mut self.line)
            .with_context(|| format!("cannot read FASTQ {}", self.path.display()))?;
        if read > 0 {
            self.line_no += 1;
        }
        if self.line.last() == Some(&b'\n') {
            self.line.pop();
        }
        if self.line.last() == Some(&b'\r') {
            self.line.pop();
        }
        Ok(read)
    }
}

fn trim_ascii(bytes: &[u8]) -> &[u8] {
    let start = bytes
        .iter()
        .position(|byte| !byte.is_ascii_whitespace())
        .unwrap_or(bytes.len());
    let end = bytes
        .iter()
        .rposition(|byte| !byte.is_ascii_whitespace())
        .map(|idx| idx + 1)
        .unwrap_or(start);
    &bytes[start..end]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn reader(text: &str) -> FastqReader<Cursor<Vec<u8>>> {
        FastqReader::with_reader(
            Cursor::new(text.as_bytes().to_vec()),
            Path::new("test.fastq"),
        )
    }

    #[test]
    fn reads_a_valid_record() {
        let mut reader = reader("@r1\nacgt\n+\nIIII\n");
        let mut record = FastqRecord::default();
        assert!(matches!(
            reader.next_record(&mut record).unwrap(),
            ReadOutcome::Record
        ));
        assert_eq!(record.name, b"r1");
        assert_eq!(record.seq, b"ACGT");
        assert_eq!(record.plus, b"+");
        assert_eq!(record.qual, b"IIII");
    }

    #[test]
    fn preserves_the_plus_line() {
        let mut reader = reader(
            "@r1
ACGT
+r1
IIII
",
        );
        let mut record = FastqRecord::default();
        reader.next_record(&mut record).unwrap();
        assert_eq!(record.plus, b"+r1");
    }

    #[test]
    fn handles_crlf_and_reuses_record_buffers() {
        let mut reader = reader("@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTTTT\r\n+\r\nJJJJ\r\n");
        let mut record = FastqRecord::default();
        reader.next_record(&mut record).unwrap();
        reader.next_record(&mut record).unwrap();
        assert_eq!(record.name, b"r2");
        assert_eq!(record.seq, b"TTTT");
    }

    #[test]
    fn skips_blank_lines_between_records() {
        let mut reader = reader("\n\n@r1\nACGT\n+\nIIII\n");
        let mut record = FastqRecord::default();
        assert!(matches!(
            reader.next_record(&mut record).unwrap(),
            ReadOutcome::Record
        ));
    }

    #[test]
    fn reports_quality_length_mismatch() {
        let mut reader = reader("@r1\nACGT\n+\nIII\n");
        let mut record = FastqRecord::default();
        assert!(matches!(
            reader.next_record(&mut record).unwrap(),
            ReadOutcome::Malformed { .. }
        ));
    }

    #[test]
    fn reports_truncated_record_and_then_eof() {
        let mut reader = reader("@r1\nACGT\n+\n");
        let mut record = FastqRecord::default();
        assert!(matches!(
            reader.next_record(&mut record).unwrap(),
            ReadOutcome::Malformed { .. }
        ));
        assert!(matches!(
            reader.next_record(&mut record).unwrap(),
            ReadOutcome::Eof
        ));
    }

    #[test]
    fn reports_bad_header_and_recovers_to_next_block() {
        let mut reader = reader("r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n");
        let mut record = FastqRecord::default();
        assert!(matches!(
            reader.next_record(&mut record).unwrap(),
            ReadOutcome::Malformed { .. }
        ));
        assert!(matches!(
            reader.next_record(&mut record).unwrap(),
            ReadOutcome::Record
        ));
        assert_eq!(record.name, b"r2");
    }
}
