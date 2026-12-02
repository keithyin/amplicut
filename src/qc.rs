use std::sync::OnceLock;

const PHRED_OFFSET: u8 = 33;
const MAX_PHRED: usize = 93;
static ERROR_PROBABILITY: OnceLock<[f64; MAX_PHRED + 1]> = OnceLock::new();

fn error_probability_table() -> &'static [f64; MAX_PHRED + 1] {
    ERROR_PROBABILITY.get_or_init(|| std::array::from_fn(|q| 10_f64.powf(-(q as f64) / 10.0)))
}

/// Computes read-level Q from base qualities.
///
/// Each base Phred value is converted to an error probability, the probabilities
/// are averaged over the read, and the mean is converted back to Phred:
/// `-10 * log10(mean(10^(-Q_base/10)))`.
pub fn read_quality(qual: &[u8]) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }
    let table = error_probability_table();
    let total: f64 = qual
        .iter()
        .map(|&byte| {
            let q = byte.saturating_sub(PHRED_OFFSET) as usize;
            table[q.min(MAX_PHRED)]
        })
        .sum();
    let mean = total / qual.len() as f64;
    -10.0 * mean.log10()
}

/// Returns true when a computed read Q passes the minimum threshold.
///
/// A threshold of zero (or less) disables QC.
pub fn passes(read_q: f64, min_read_q: f64) -> bool {
    min_read_q <= 0.0 || read_q >= min_read_q
}

#[cfg(test)]
mod tests {
    use super::*;

    fn qual(byte: u8, len: usize) -> Vec<u8> {
        vec![byte; len]
    }

    #[test]
    fn uniform_quality_round_trips() {
        assert!((read_quality(&qual(53, 100)) - 20.0).abs() < 1e-9);
        assert!((read_quality(&qual(73, 100)) - 40.0).abs() < 1e-9);
    }

    #[test]
    fn mean_error_probability_is_stricter_than_mean_phred() {
        // Q10 + Q30: mean(Q) = 20, but mean(p) = 0.0505 -> Q 12.97.
        let mixed = [43_u8, 63_u8];
        let q = read_quality(&mixed);
        let expected = -10.0 * ((0.1_f64 + 0.001_f64) / 2.0).log10();
        assert!((q - expected).abs() < 1e-9);
        assert!(q < 20.0);
    }

    #[test]
    fn invalid_low_bytes_are_treated_as_q0() {
        assert!((read_quality(b"!!!!") - 0.0).abs() < 1e-9);
        assert!(!passes(read_quality(b"!!!!"), 20.0));
    }

    #[test]
    fn zero_threshold_disables_qc() {
        assert!(passes(read_quality(b"!!!!"), 0.0));
    }
}
