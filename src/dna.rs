/// Returns the complement of one IUPAC DNA base, mapping anything unknown to `N`.
pub fn complement(base: u8) -> u8 {
    match base {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        b'R' | b'r' => b'Y',
        b'Y' | b'y' => b'R',
        b'S' | b's' => b'S',
        b'W' | b'w' => b'W',
        b'K' | b'k' => b'M',
        b'M' | b'm' => b'K',
        b'B' | b'b' => b'V',
        b'D' | b'd' => b'H',
        b'H' | b'h' => b'D',
        b'V' | b'v' => b'B',
        _ => b'N',
    }
}

/// Returns the reverse complement of a DNA sequence.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    reverse_complement_into(seq, &mut out);
    out
}

/// Writes the reverse complement of `seq` into `out`, replacing its contents.
pub fn reverse_complement_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    out.extend(seq.iter().rev().map(|&base| complement(base)));
}

/// Returns true when every byte is an unambiguous DNA base (A, C, G, T, or N).
pub fn is_acgtn(seq: &[u8]) -> bool {
    seq.iter().all(|&base| {
        matches!(
            base,
            b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' | b'N' | b'n'
        )
    })
}

/// Encodes a seed as two bits per base, returning `None` when the seed contains `N`.
pub fn encode_seed(seed: &[u8]) -> Option<u64> {
    let mut code = 0_u64;
    for &base in seed {
        let value = match base {
            b'A' | b'a' => 0_u64,
            b'C' | b'c' => 1_u64,
            b'G' | b'g' => 2_u64,
            b'T' | b't' => 3_u64,
            _ => return None,
        };
        code = (code << 2) | value;
    }
    Some(code)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_complement_round_trips() {
        let seq = b"ACGTTGCA";
        let rc = reverse_complement(seq);
        assert_eq!(rc, b"TGCAACGT");
        assert_eq!(reverse_complement(&rc), seq);
    }

    #[test]
    fn complement_handles_n_and_unknown_bases() {
        assert_eq!(complement(b'N'), b'N');
        assert_eq!(complement(b'X'), b'N');
        assert_eq!(complement(b'a'), b'T');
    }

    #[test]
    fn complement_handles_iupac_bases() {
        assert_eq!(complement(b'R'), b'Y');
        assert_eq!(complement(b'Y'), b'R');
        assert_eq!(complement(b'S'), b'S');
        assert_eq!(complement(b'W'), b'W');
        assert_eq!(complement(b'K'), b'M');
        assert_eq!(complement(b'B'), b'V');
        assert_eq!(complement(b'D'), b'H');
    }

    #[test]
    fn acgtn_accepts_lowercase_and_rejects_other_letters() {
        assert!(is_acgtn(b"ACGTNacgtn"));
        assert!(!is_acgtn(b"ACGTU"));
        assert!(!is_acgtn(b"AC GT"));
    }

    #[test]
    fn encode_seed_is_two_bits_per_base() {
        assert_eq!(encode_seed(b"A"), Some(0));
        assert_eq!(encode_seed(b"C"), Some(1));
        assert_eq!(encode_seed(b"G"), Some(2));
        assert_eq!(encode_seed(b"T"), Some(3));
        assert_eq!(encode_seed(b"ACGT"), Some(0b00_01_10_11));
        assert_eq!(encode_seed(b"AN"), None);
    }
}
