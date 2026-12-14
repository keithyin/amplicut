use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const FORWARD: &str = "ACGTACGTACGTACGTACGT";
const REVERSE: &str = "TTGCAAGCTTGCAAGCTTGC";
const INSERT: &str = "GATTACAGATTACAGATTACA";
const FORWARD2: &str = "GGCCTTAAGGCCTTAAGGCC";
const REVERSE2: &str = "AATTCCGGAATTCCGGAATT";
const INSERT2: &str = "CTGACTGACTGACTGACTGA";

fn reverse_complement(seq: &str) -> String {
    seq.chars()
        .rev()
        .map(|base| match base {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

fn fastq(name: &str, seq: &str, qual: &str) -> String {
    format!("@{name}\n{seq}\n+\n{qual}\n")
}

fn forward_read() -> String {
    format!("TTTT{FORWARD}{INSERT}{}AAAA", reverse_complement(REVERSE))
}

fn reverse_read() -> String {
    format!(
        "GG{REVERSE}{}{}CC",
        reverse_complement(INSERT),
        reverse_complement(FORWARD)
    )
}

fn temp_dir(tag: &str) -> PathBuf {
    let mut path = std::env::temp_dir();
    path.push(format!("amplicut_cli_{tag}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&path);
    fs::create_dir_all(&path).unwrap();
    path
}

fn write_primers(dir: &Path) -> PathBuf {
    let path = dir.join("primers.tsv");
    fs::write(
        &path,
        format!("name\tforward\treverse\nP1\t{FORWARD}\t{REVERSE}\n"),
    )
    .unwrap();
    path
}

fn write_two_primers(dir: &Path) -> PathBuf {
    let path = dir.join("primers_two.tsv");
    fs::write(
        &path,
        format!("name\tforward\treverse\nP1\t{FORWARD}\t{REVERSE}\nP2\t{FORWARD2}\t{REVERSE2}\n"),
    )
    .unwrap();
    path
}

/// Read 1 carries a complete P1 amplicon followed by a complete P2 amplicon;
/// read 2 carries a P1 amplicon plus a P2 amplicon whose forward primer is
/// mutated and whose insert is too short (a pair that can be paired but not
/// cut); plus one read without any primer hit.
fn write_two_amplicon_input(dir: &Path) -> PathBuf {
    let path = dir.join("multi.fastq");
    let read = format!(
        "TTTT{FORWARD}{INSERT}{}AAAATTTT{FORWARD2}{INSERT2}{}AAAA",
        reverse_complement(REVERSE),
        reverse_complement(REVERSE2),
    );
    // Mutated P2 forward primer (1 edit) + 12 bp insert: span 52 >= min-span
    // 50, but the 12 bp insert is below --min-inner-len 15.
    let failing_read = format!(
        "TTTT{FORWARD}{INSERT}{}AAAATTTT{}CTGACTGACTG{}AAAA",
        reverse_complement(REVERSE),
        "GGCCTTAAGGACTTAAGGCC",
        reverse_complement(REVERSE2),
    );
    let nohit = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
    let mut text = fastq("fwd1", &read, &"I".repeat(read.len()));
    text.push_str(&fastq(
        "fwd2",
        &failing_read,
        &"I".repeat(failing_read.len()),
    ));
    text.push_str(&fastq("nohit", nohit, &"I".repeat(nohit.len())));
    fs::write(&path, text).unwrap();
    path
}

fn write_input(dir: &Path) -> PathBuf {
    let path = dir.join("sample.fastq");
    let mut text = String::new();
    let forward = forward_read();
    let reverse = reverse_read();
    text.push_str(&fastq("fwd", &forward, &"I".repeat(forward.len())));
    text.push_str(&fastq("rev", &reverse, &"I".repeat(reverse.len())));
    let nohit = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
    text.push_str(&fastq("nohit", nohit, &"I".repeat(nohit.len())));
    fs::write(&path, text).unwrap();
    path
}

fn amplicut() -> Command {
    Command::new(env!("CARGO_BIN_EXE_amplicut"))
}

#[test]
fn cuts_forward_and_reverse_reads_and_reports() {
    let dir = temp_dir("basic");
    let primers = write_primers(&dir);
    let input = write_input(&dir);
    let out = dir.join("out");

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--keep-unmatched")
        .arg("--trim-primer")
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let matched = fs::read_to_string(out.join("sample__P1.fastq")).unwrap();
    let lines: Vec<&str> = matched.lines().collect();
    assert_eq!(lines.len(), 8);
    assert_eq!(lines[0], "@fwd");
    assert_eq!(lines[1], INSERT);
    assert_eq!(lines[4], "@rev");
    assert_eq!(lines[5], INSERT);

    let unmatched = fs::read_to_string(out.join("sample__unmatched.fastq")).unwrap();
    assert!(unmatched.contains("@nohit"));

    let summary = fs::read_to_string(out.join("amplicut_summary.tsv")).unwrap();
    let total = summary
        .lines()
        .find(|line| line.starts_with("TOTAL"))
        .unwrap();
    let fields: Vec<&str> = total.split('\t').collect();
    assert_eq!(fields[2], "3");
    assert_eq!(fields[3], "0");
    assert_eq!(fields[4], "3");
    assert_eq!(fields[6], "2");
    assert_eq!(fields[8], "1");
    assert_eq!(fields[12], "0");
    assert_eq!(fields[13], "2");
    assert_eq!(fields[14], "0");
    assert_eq!(fields[15], "0");
    assert_eq!(fields[16], "1");
    assert_eq!(fields[17], "1");

    let report = fs::read_to_string(out.join("amplicut_report.txt")).unwrap();
    assert!(report.contains("Cutting results"));

    let by_pair =
        fs::read_to_string(out.join("amplicut_inner_length_hist_by_file_primer.tsv")).unwrap();
    let mut by_pair_lines = by_pair.lines();
    assert_eq!(by_pair_lines.next(), Some("file\tprimer\tinner_len\tcount"));
    assert_eq!(by_pair_lines.next(), Some("sample\tP1\t21\t2"));
    assert_eq!(by_pair_lines.next(), None);

    let global_hist = fs::read_to_string(out.join("amplicut_inner_length_hist.tsv")).unwrap();
    assert!(global_hist.lines().any(|line| line == "21\t2"));

    assert!(
        fs::read_to_string(out.join("amplicut_run.json"))
            .unwrap()
            .contains("\"matched\": 2")
    );

    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn no_orient_keeps_read_order() {
    let dir = temp_dir("noorient");
    let primers = write_primers(&dir);
    let input = write_input(&dir);
    let out = dir.join("out");

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--no-orient")
        .arg("--trim-primer")
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let matched = fs::read_to_string(out.join("sample__P1.fastq")).unwrap();
    let lines: Vec<&str> = matched.lines().collect();
    assert_eq!(lines[1], INSERT);
    assert_eq!(lines[5], reverse_complement(INSERT));

    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn default_output_is_the_full_product() {
    let dir = temp_dir("keepprimer");
    let primers = write_primers(&dir);
    let input = write_input(&dir);
    let out = dir.join("out");

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let expected = format!("{FORWARD}{INSERT}{}", reverse_complement(REVERSE));
    let matched = fs::read_to_string(out.join("sample__P1.fastq")).unwrap();
    let lines: Vec<&str> = matched.lines().collect();
    assert_eq!(lines[1], expected);
    assert_eq!(lines[5], expected);

    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn accepts_a_list_file_and_drops_unmatched_by_default() {
    let dir = temp_dir("list");
    let primers = write_primers(&dir);
    let input = write_input(&dir);
    let list = dir.join("inputs.txt");
    fs::write(&list, "# one file\nsample.fastq\n").unwrap();
    let out = dir.join("out");

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&list)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(out.join("sample__P1.fastq").exists());
    assert!(!out.join("sample__unmatched.fastq").exists());
    assert!(input.exists());

    let summary = fs::read_to_string(out.join("amplicut_summary.tsv")).unwrap();
    let total = summary
        .lines()
        .find(|line| line.starts_with("TOTAL"))
        .unwrap();
    let fields: Vec<&str> = total.split('\t').collect();
    assert_eq!(fields[8], "1");

    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn qc_filters_reads_by_error_rate_weighted_q() {
    let dir = temp_dir("qc");
    let primers = write_primers(&dir);
    let input = dir.join("qc.fastq");
    let high = forward_read();
    let mut text = fastq("high", &high, &"I".repeat(high.len()));
    text.push_str(&fastq("low", &high, &"!".repeat(high.len())));
    fs::write(&input, text).unwrap();

    let filtered_out = dir.join("filtered");
    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&filtered_out)
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let summary = fs::read_to_string(filtered_out.join("amplicut_summary.tsv")).unwrap();
    let total = summary
        .lines()
        .find(|line| line.starts_with("TOTAL"))
        .unwrap();
    let fields: Vec<&str> = total.split('\t').collect();
    assert_eq!(fields[2], "2");
    assert_eq!(fields[3], "1");
    assert_eq!(fields[4], "1");
    assert_eq!(fields[6], "1");
    let matched = fs::read_to_string(filtered_out.join("qc__P1.fastq")).unwrap();
    assert_eq!(matched.lines().count() / 4, 1);
    assert!(filtered_out.join("amplicut_read_q_hist.tsv").exists());
    let report = fs::read_to_string(filtered_out.join("amplicut_report.txt")).unwrap();
    assert!(report.contains("QC filtered"));
    assert!(report.contains("Read Q"));

    let unfiltered_out = dir.join("unfiltered");
    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&unfiltered_out)
        .arg("--min-read-q")
        .arg("0")
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let summary = fs::read_to_string(unfiltered_out.join("amplicut_summary.tsv")).unwrap();
    let total = summary
        .lines()
        .find(|line| line.starts_with("TOTAL"))
        .unwrap();
    let fields: Vec<&str> = total.split('\t').collect();
    assert_eq!(fields[3], "0");
    assert_eq!(fields[6], "2");

    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn split_multi_extracts_every_amplicon_in_a_read() {
    let dir = temp_dir("split");
    let primers = write_two_primers(&dir);
    let input = write_two_amplicon_input(&dir);
    let out = dir.join("out");

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--split-multi")
        .arg("--trim-primer")
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    // P2 holds one fragment of fwd1 with a /index suffix; greedy order puts
    // the shortest-span pair first, so only assert the sequence per primer,
    // not the index.
    let p2 = fs::read_to_string(out.join("multi__P2.fastq")).unwrap();
    let p2_lines: Vec<&str> = p2.lines().collect();
    assert_eq!(p2_lines.len(), 4);
    assert!(p2_lines[0].starts_with("@fwd1/"), "header: {}", p2_lines[0]);
    assert_eq!(p2_lines[1], INSERT2);

    // P1 holds fwd1's fragment (suffixed) plus fwd2's single extractable
    // fragment (unsuffixed: only one fragment could be cut from that read).
    let p1 = fs::read_to_string(out.join("multi__P1.fastq")).unwrap();
    let p1_lines: Vec<&str> = p1.lines().collect();
    assert_eq!(p1_lines.len(), 8);
    assert!(p1_lines[0].starts_with("@fwd1/"), "header: {}", p1_lines[0]);
    assert_eq!(p1_lines[1], INSERT);
    assert_eq!(p1_lines[4], "@fwd2");
    assert_eq!(p1_lines[5], INSERT);

    // The two fragments of fwd1 carry different suffixes.
    let p1_index = p1_lines[0].trim_start_matches("@fwd1/");
    let p2_index = p2_lines[0].trim_start_matches("@fwd1/");
    assert_ne!(p1_index, p2_index);

    // Summary: 3 reads, 2 matched (1 split into 2 fragments, 1 cut short),
    // 1 unmatched, 3 fragments total, 1 failed extra cut.
    let summary = fs::read_to_string(out.join("amplicut_summary.tsv")).unwrap();
    let total = summary
        .lines()
        .find(|line| line.starts_with("TOTAL"))
        .unwrap();
    let fields: Vec<&str> = total.split('\t').collect();
    assert_eq!(fields[2], "3");
    assert_eq!(fields[6], "2");
    assert_eq!(fields[8], "1");
    assert_eq!(fields[13], "3");
    assert_eq!(fields[14], "1");
    assert_eq!(fields[15], "1");
    // Invariant: total_reads = qc_filtered + matched + unmatched.
    assert_eq!(
        fields[2].parse::<u64>().unwrap(),
        fields[3].parse::<u64>().unwrap()
            + fields[6].parse::<u64>().unwrap()
            + fields[8].parse::<u64>().unwrap()
    );

    let hist = fs::read_to_string(out.join("amplicut_frag_count_hist.tsv")).unwrap();
    assert!(hist.lines().any(|line| line == "1\t1\t1"), "hist:\n{hist}");
    assert!(hist.lines().any(|line| line == "2\t1\t1"), "hist:\n{hist}");

    let json = fs::read_to_string(out.join("amplicut_run.json")).unwrap();
    assert!(json.contains("\"multi_frag_reads\": 1"));
    assert!(json.contains("\"frag_failures\": 1"));
    assert!(json.contains("\"split_multi\": true"));

    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn default_mode_keeps_one_fragment_per_read() {
    let dir = temp_dir("default_single");
    let primers = write_two_primers(&dir);
    let input = write_two_amplicon_input(&dir);
    let out = dir.join("out");

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--trim-primer")
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    // Without --split-multi only the best-scoring fragment is written and the
    // record name stays unchanged.
    let p2 = fs::read_to_string(out.join("multi__P2.fastq")).unwrap();
    let p2_lines: Vec<&str> = p2.lines().collect();
    assert_eq!(p2_lines[0], "@fwd1");
    assert_eq!(p2_lines[1], INSERT2);

    // fwd2 keeps only its best-scoring (exact P1) fragment, unsuffixed.
    let p1 = fs::read_to_string(out.join("multi__P1.fastq")).unwrap();
    let p1_lines: Vec<&str> = p1.lines().collect();
    assert_eq!(p1_lines[0], "@fwd2");
    assert_eq!(p1_lines[1], INSERT);

    let summary = fs::read_to_string(out.join("amplicut_summary.tsv")).unwrap();
    let total = summary
        .lines()
        .find(|line| line.starts_with("TOTAL"))
        .unwrap();
    let fields: Vec<&str> = total.split('\t').collect();
    assert_eq!(fields[13], "2");

    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn refuses_to_write_into_a_non_empty_directory_without_force() {
    let dir = temp_dir("force");
    let primers = write_primers(&dir);
    let input = write_input(&dir);
    let out = dir.join("out");
    fs::create_dir_all(&out).unwrap();
    fs::write(out.join("existing.txt"), b"keep").unwrap();

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("not empty"), "stderr: {stderr}");

    let output = amplicut()
        .arg("-p")
        .arg(&primers)
        .arg("-o")
        .arg(&out)
        .arg("--force")
        .arg("--progress")
        .arg("never")
        .arg("--log-level")
        .arg("warn")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    fs::remove_dir_all(&dir).unwrap();
}
