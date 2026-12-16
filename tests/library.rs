use std::fs;
use std::path::{Path, PathBuf};

use amplicut::{Config, CutParams, Cutter, FastqRecord, Outcome, Primer, ProgressMode};

const FORWARD: &str = "ACGTACGTACGTACGTACGT";
const REVERSE: &str = "TTGCAAGCTTGCAAGCTTGC";
const INSERT: &str = "GATTACAGATTACAGATTACA";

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

fn params(trim_primer: bool) -> CutParams {
    CutParams {
        min_span: 50,
        max_span: 800,
        min_inner_len: 15,
        max_edits: 2,
        trim_primer,
        normalize_orientation: true,
        seed_len: 12,
        split_multi: false,
    }
}

fn primer() -> Primer {
    Primer {
        name: "P1".into(),
        forward: FORWARD.into(),
        reverse: REVERSE.into(),
    }
}

fn record(name: &str, seq: &str) -> FastqRecord {
    FastqRecord {
        name: name.as_bytes().to_vec(),
        seq: seq.as_bytes().to_vec(),
        plus: b"+".to_vec(),
        qual: vec![b'I'; seq.len()],
    }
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
    path.push(format!("amplicut_lib_{tag}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&path);
    fs::create_dir_all(&path).unwrap();
    path
}

fn fastq(name: &str, seq: &str) -> String {
    format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
}

fn read_seqs(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .step_by(4)
        .map(str::to_string)
        .collect()
}

#[test]
fn classifies_and_extracts_from_memory_primers() {
    let primers = [primer()];
    let mut cutter = Cutter::new(&primers, params(true)).unwrap();

    let fwd = record("fwd", &forward_read());
    let Outcome::Matched(matched) = cutter.classify(&fwd.seq) else {
        panic!("forward read should match");
    };
    let (seq, qual) = matched.extract(&fwd);
    assert_eq!(seq, INSERT.as_bytes());
    assert_eq!(qual, vec![b'I'; seq.len()]);

    let rev = record("rev", &reverse_read());
    let Outcome::Matched(matched) = cutter.classify(&rev.seq) else {
        panic!("reverse read should match");
    };
    assert!(matched.reverse_output);
    let (seq, _) = matched.extract(&rev);
    assert_eq!(seq, INSERT.as_bytes());

    let nohit = record("nohit", "TTTTTTTTTTTTTTTTTTTT");
    assert!(matches!(cutter.classify(&nohit.seq), Outcome::Unmatched(_)));
}

#[test]
fn pipeline_output_agrees_with_per_read_extract() {
    let dir = temp_dir("pipeline");
    let primer_file = dir.join("primers.tsv");
    fs::write(&primer_file, format!("P1\t{FORWARD}\t{REVERSE}\n")).unwrap();
    let fastq_file = dir.join("sample.fastq");
    let fwd = forward_read();
    let rev = reverse_read();
    fs::write(&fastq_file, fastq("fwd", &fwd) + &fastq("rev", &rev)).unwrap();
    let out_dir = dir.join("out");

    let config = Config {
        inputs: vec![fastq_file],
        primer_file,
        out_dir: out_dir.clone(),
        trim_primer: true,
        workers: 1,
        progress: ProgressMode::Never,
        ..Config::default()
    };
    let summary = amplicut::pipeline::run(&config).unwrap();
    assert_eq!(summary.reads, 2);
    assert_eq!(summary.matched, 2);

    let written = read_seqs(&out_dir.join("sample__P1.fastq"));

    let mut cutter = Cutter::new(&[primer()], params(true)).unwrap();
    let mut expected = Vec::new();
    for rec in [record("fwd", &fwd), record("rev", &rev)] {
        let Outcome::Matched(matched) = cutter.classify(&rec.seq) else {
            panic!("read should match");
        };
        let (seq, _) = matched.extract(&rec);
        expected.push(String::from_utf8(seq).unwrap());
    }
    assert_eq!(written, expected);
}
