use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result, bail};

use crate::dna;

/// One primer pair, with sequences normalized to uppercase 5'->3' DNA.
#[derive(Debug, Clone)]
pub struct Primer {
    pub name: String,
    pub forward: String,
    pub reverse: String,
}

impl Primer {
    pub fn forward_len(&self) -> usize {
        self.forward.len()
    }

    pub fn reverse_len(&self) -> usize {
        self.reverse.len()
    }
}

/// Loads and validates a primer table.
pub fn load_primers(path: &Path) -> Result<Vec<Primer>> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("cannot read primer table {}", path.display()))?;
    parse_primers(&text, &path.display().to_string())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Delimiter {
    Tab,
    Comma,
    Semicolon,
    Whitespace,
}

fn parse_primers(text: &str, source: &str) -> Result<Vec<Primer>> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let lines: Vec<&str> = text
        .lines()
        .filter(|line| !line.trim().is_empty() && !line.trim_start().starts_with('#'))
        .collect();
    if lines.is_empty() {
        bail!("primer table {source} is empty");
    }

    let delimiter = detect_delimiter(lines[0]);
    let rows: Vec<Vec<String>> = lines
        .iter()
        .map(|line| split_line(line, delimiter))
        .collect();

    if rows.iter().any(|row| is_legacy_wide(row)) {
        bail!(
            "primer table {source}: wide format must have 4 columns \
             (F-name, F-seq, R-name, R-seq) without a blank column"
        );
    }

    let has_header = !looks_wide(&rows[0]) && !looks_canonical_data(&rows[0]);
    let data_start = usize::from(has_header);
    if data_start >= rows.len() {
        bail!("primer table {source} contains a header but no primer rows");
    }

    let wide_rows = rows[data_start..]
        .iter()
        .filter(|row| looks_wide(row))
        .count();
    let primers = if wide_rows > 0 {
        parse_wide(&rows[data_start..], source)?
    } else if has_header {
        parse_mapped(&rows, source)?
    } else {
        parse_canonical(&rows, source)?
    };

    validate_primers(primers, source)
}

fn detect_delimiter(line: &str) -> Delimiter {
    let tabs = line.matches('\t').count();
    let commas = line.matches(',').count();
    let semicolons = line.matches(';').count();
    if tabs > 0 && tabs >= commas && tabs >= semicolons {
        Delimiter::Tab
    } else if commas > 0 && commas >= semicolons {
        Delimiter::Comma
    } else if semicolons > 0 {
        Delimiter::Semicolon
    } else {
        Delimiter::Whitespace
    }
}

fn split_line(line: &str, delimiter: Delimiter) -> Vec<String> {
    match delimiter {
        Delimiter::Whitespace => line.split_whitespace().map(str::to_string).collect(),
        Delimiter::Tab => split_quoted(line, '\t'),
        Delimiter::Comma => split_quoted(line, ','),
        Delimiter::Semicolon => split_quoted(line, ';'),
    }
}

fn split_quoted(line: &str, delimiter: char) -> Vec<String> {
    let mut fields = Vec::new();
    let mut field = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '"' if in_quotes && chars.peek() == Some(&'"') => {
                field.push('"');
                chars.next();
            }
            '"' => in_quotes = !in_quotes,
            ch if ch == delimiter && !in_quotes => {
                fields.push(field.trim().to_string());
                field.clear();
            }
            ch => field.push(ch),
        }
    }
    fields.push(field.trim().to_string());
    if let Some(first) = fields.first_mut() {
        *first = first.trim_start_matches('\u{feff}').to_string();
    }
    fields
}

fn looks_canonical_data(row: &[String]) -> bool {
    row.len() >= 3
        && dna::is_acgtn(row[1].trim().as_bytes())
        && dna::is_acgtn(row[2].trim().as_bytes())
}

fn is_legacy_wide(row: &[String]) -> bool {
    if row.len() < 5 || !row[2].trim().is_empty() {
        return false;
    }
    let forward_name = row[0].trim().to_ascii_uppercase();
    let reverse_name = row[3].trim().to_ascii_uppercase();
    forward_name.ends_with('F')
        && reverse_name.ends_with('R')
        && dna::is_acgtn(row[1].trim().as_bytes())
        && dna::is_acgtn(row[4].trim().as_bytes())
}

fn looks_wide(row: &[String]) -> bool {
    if row.len() < 4 {
        return false;
    }
    let forward_name = row[0].trim().to_ascii_uppercase();
    let reverse_name = row[2].trim().to_ascii_uppercase();
    forward_name.ends_with('F')
        && reverse_name.ends_with('R')
        && dna::is_acgtn(row[1].trim().as_bytes())
        && dna::is_acgtn(row[3].trim().as_bytes())
}

fn parse_wide(rows: &[Vec<String>], source: &str) -> Result<Vec<Primer>> {
    let mut primers = Vec::new();
    for (offset, row) in rows.iter().enumerate() {
        if !looks_wide(row) {
            if !row.iter().all(|cell| cell.trim().is_empty()) {
                tracing::warn!(
                    "{source}: skipping row {}: expected F-name, F-seq, R-name, R-seq",
                    offset + 1
                );
            }
            continue;
        }
        let forward_name = row[0].trim();
        let name = forward_name
            .strip_suffix(['F', 'f'])
            .unwrap_or(forward_name)
            .trim()
            .to_string();
        let forward = normalize_sequence(&row[1], &name, source)?;
        let reverse = normalize_sequence(&row[3], &name, source)?;
        primers.push(Primer {
            name,
            forward,
            reverse,
        });
    }
    Ok(primers)
}

fn parse_mapped(rows: &[Vec<String>], source: &str) -> Result<Vec<Primer>> {
    let headers = &rows[0];
    let name_idx = find_column(
        headers,
        &[
            "primerid",
            "id",
            "name",
            "primername",
            "primer",
            "引物名称",
            "引物编号",
            "名称",
        ],
    );
    let forward_idx = find_column(
        headers,
        &["forward", "forwardprimer", "fwd", "f", "正向引物", "正向"],
    );
    let reverse_idx = find_column(
        headers,
        &["reverse", "reverseprimer", "rev", "r", "反向引物", "反向"],
    );
    let (Some(name_idx), Some(forward_idx), Some(reverse_idx)) =
        (name_idx, forward_idx, reverse_idx)
    else {
        bail!(
            "primer table {source}: header must contain name, forward and reverse columns \
             (found: {})",
            headers.join(" | ")
        );
    };
    if name_idx == forward_idx || name_idx == reverse_idx || forward_idx == reverse_idx {
        bail!("primer table {source}: name, forward and reverse columns overlap");
    }

    let mut primers = Vec::new();
    for (offset, row) in rows[1..].iter().enumerate() {
        if row.iter().all(|cell| cell.trim().is_empty()) {
            continue;
        }
        let Some(name) = row.get(name_idx).map(|cell| cell.trim()) else {
            bail!("primer table {source}: row {} is too short", offset + 2);
        };
        if name.is_empty() {
            bail!(
                "primer table {source}: row {} has an empty primer name",
                offset + 2
            );
        }
        let Some(forward_raw) = row.get(forward_idx) else {
            bail!("primer table {source}: row {} is too short", offset + 2);
        };
        let Some(reverse_raw) = row.get(reverse_idx) else {
            bail!("primer table {source}: row {} is too short", offset + 2);
        };
        primers.push(Primer {
            name: name.to_string(),
            forward: normalize_sequence(forward_raw, name, source)?,
            reverse: normalize_sequence(reverse_raw, name, source)?,
        });
    }
    Ok(primers)
}

fn parse_canonical(rows: &[Vec<String>], source: &str) -> Result<Vec<Primer>> {
    let mut primers = Vec::new();
    for (offset, row) in rows.iter().enumerate() {
        if row.iter().all(|cell| cell.trim().is_empty()) {
            continue;
        }
        if row.len() < 3 {
            bail!(
                "primer table {source}: row {} has {} columns, expected at least 3",
                offset + 1,
                row.len()
            );
        }
        let name = row[0].trim();
        if name.is_empty() {
            bail!(
                "primer table {source}: row {} has an empty primer name",
                offset + 1
            );
        }
        primers.push(Primer {
            name: name.to_string(),
            forward: normalize_sequence(&row[1], name, source)?,
            reverse: normalize_sequence(&row[2], name, source)?,
        });
    }
    Ok(primers)
}

fn find_column(headers: &[String], aliases: &[&str]) -> Option<usize> {
    for alias in aliases {
        for (idx, header) in headers.iter().enumerate() {
            if normalize_header(header) == *alias {
                return Some(idx);
            }
        }
    }
    for alias in aliases {
        if alias.chars().count() < 2 {
            continue;
        }
        for (idx, header) in headers.iter().enumerate() {
            if normalize_header(header).starts_with(alias) {
                return Some(idx);
            }
        }
    }
    None
}

fn normalize_header(header: &str) -> String {
    header
        .chars()
        .filter(|ch| ch.is_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect()
}

fn normalize_sequence(raw: &str, name: &str, source: &str) -> Result<String> {
    let compact: String = raw.chars().filter(|ch| !ch.is_whitespace()).collect();
    let sequence = compact.trim_matches('"').to_ascii_uppercase();
    if sequence.is_empty() {
        bail!("primer table {source}: primer '{name}' has an empty sequence");
    }
    if !dna::is_acgtn(sequence.as_bytes()) {
        bail!("primer table {source}: primer '{name}' contains non-ACGTN bases: {sequence}");
    }
    if sequence.len() < 8 {
        bail!("primer table {source}: primer '{name}' is shorter than 8 bp: {sequence}");
    }
    if sequence.len() > 60 {
        bail!(
            "primer table {source}: primer '{name}' is longer than 60 bp: {} bp",
            sequence.len()
        );
    }
    Ok(sequence)
}

fn validate_primers(primers: Vec<Primer>, source: &str) -> Result<Vec<Primer>> {
    if primers.is_empty() {
        bail!("primer table {source} did not contain any primer rows");
    }
    let mut seen = HashMap::<String, usize>::new();
    for (idx, primer) in primers.iter().enumerate() {
        let key = primer.name.to_ascii_lowercase();
        if let Some(previous) = seen.insert(key, idx) {
            bail!(
                "primer table {source}: duplicate primer name '{}' (rows {} and {})",
                primer.name,
                previous + 1,
                idx + 1
            );
        }
    }
    Ok(primers)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_canonical_tsv_with_header() {
        let text = "name\tforward\treverse\nPG01\tACGTACGTACGT\tTTGCAAGCTTGC\n";
        let primers = parse_primers(text, "test").unwrap();
        assert_eq!(primers.len(), 1);
        assert_eq!(primers[0].name, "PG01");
        assert_eq!(primers[0].forward, "ACGTACGTACGT");
        assert_eq!(primers[0].reverse, "TTGCAAGCTTGC");
    }

    #[test]
    fn parses_canonical_csv_without_header() {
        let text = "PG01,ACGTACGTACGT,TTGCAAGCTTGC\nPG02,GGGGAAAACCCC,AAAACCCCGGGG\n";
        let primers = parse_primers(text, "test").unwrap();
        assert_eq!(primers.len(), 2);
        assert_eq!(primers[1].name, "PG02");
    }

    #[test]
    fn parses_whitespace_table() {
        let text = "name forward reverse\nPG01 ACGTACGTACGT TTGCAAGCTTGC\n";
        let primers = parse_primers(text, "test").unwrap();
        assert_eq!(primers.len(), 1);
    }

    #[test]
    fn parses_wide_ssr_csv() {
        let text = "引物名称,正向引物5'-3',引物名称,反向引物5'-3'\n\
                    PC01F,CCACCAGCCTTACCTTATACGC,PC01R,GTGCTTGGCCTCGCTAAGTG\n";
        let primers = parse_primers(text, "test").unwrap();
        assert_eq!(primers.len(), 1);
        assert_eq!(primers[0].name, "PC01");
        assert_eq!(primers[0].forward, "CCACCAGCCTTACCTTATACGC");
        assert_eq!(primers[0].reverse, "GTGCTTGGCCTCGCTAAGTG");
    }

    #[test]
    fn rejects_wide_table_with_blank_column() {
        let text = "引物名称,正向引物5'-3',,引物名称,反向引物5'-3'\n\
                    PC01F,CCACCAGCCTTACCTTATACGC,,PC01R,GTGCTTGGCCTCGCTAAGTG\n";
        assert!(parse_primers(text, "test").is_err());
    }

    #[test]
    fn parses_long_table_with_f_and_r_columns() {
        let text = concat!(
            "PrimerID	PrimerName	Chrom	Tm	F	R	ExpectLength
",
            "PG01	Gm016	9	60	AGTTAGGGTGATCAGAAAACTGTAA	",
            "GATTGCTCCAACGTATTAAGCACTT	327-372
",
        );
        let primers = parse_primers(text, "test").unwrap();
        assert_eq!(primers.len(), 1);
        assert_eq!(primers[0].name, "PG01");
    }

    #[test]
    fn strips_bom_and_uppercases() {
        let text = "\u{feff}name\tforward\treverse\nP1\tacgtacgtacgt\tttgcaagcttgc\n";
        let primers = parse_primers(text, "test").unwrap();
        assert_eq!(primers[0].forward, "ACGTACGTACGT");
    }

    #[test]
    fn rejects_non_acgtn_bases() {
        let text = "name\tforward\treverse\nP1\tACGTACGTACGT\tTTGCAAGCTTUX\n";
        let err = parse_primers(text, "test").unwrap_err().to_string();
        assert!(err.contains("non-ACGTN"));
    }

    #[test]
    fn rejects_duplicate_names_case_insensitively() {
        let text = "name\tforward\treverse\nP1\tACGTACGTACGT\tTTGCAAGCTTGC\n\
                    p1\tGGGGAAAACCCC\tAAAACCCCGGGG\n";
        let err = parse_primers(text, "test").unwrap_err().to_string();
        assert!(err.contains("duplicate primer name"));
    }

    #[test]
    fn skips_unrecognized_wide_rows_with_warning() {
        let text = "引物名称,正向引物5'-3',引物名称,反向引物5'-3'\n\
                    PC01F,CCACCAGCCTTACCTTATACGC,PC01R,GTGCTTGGCCTCGCTAAGTG\n\
                    note,this,row,is,ignored\n";
        let primers = parse_primers(text, "test").unwrap();
        assert_eq!(primers.len(), 1);
    }
}
