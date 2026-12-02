use std::collections::HashMap;

/// Replaces characters that are unsafe in file names on Windows and POSIX.
pub fn sanitize_component(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        if ch.is_alphanumeric() || matches!(ch, '.' | '_' | '-') {
            out.push(ch);
        } else {
            out.push('_');
        }
    }
    let trimmed = out.trim_matches('.').to_string();
    let base = if trimmed.is_empty() {
        "item".to_string()
    } else {
        trimmed
    };
    let base: String = base.chars().take(120).collect();
    if is_windows_reserved(&base) {
        format!("_{base}")
    } else {
        base
    }
}

fn is_windows_reserved(name: &str) -> bool {
    let upper = name.to_ascii_uppercase();
    let stem = upper.split('.').next().unwrap_or("");
    matches!(stem, "CON" | "PRN" | "AUX" | "NUL")
        || (stem.len() == 4
            && (stem.starts_with("COM") || stem.starts_with("LPT"))
            && stem.as_bytes()[3].is_ascii_digit())
}

/// Sanitizes primer names and keeps the `unmatched` suffix free for the
/// unmatched FASTQ, which lives next to the per-primer files.
pub fn safe_primer_names(raw: &[String]) -> Vec<String> {
    let reserved: Vec<String> = raw
        .iter()
        .map(|name| {
            let base = sanitize_component(name);
            if base.eq_ignore_ascii_case("unmatched") {
                format!("{base}__primer")
            } else {
                base
            }
        })
        .collect();
    unique_names(&reserved)
}

/// Sanitizes names and appends a numeric suffix when two names collide.
pub fn unique_names(raw: &[String]) -> Vec<String> {
    let mut used = HashMap::<String, usize>::new();
    let mut out = Vec::with_capacity(raw.len());
    for name in raw {
        let base = sanitize_component(name);
        let key = base.to_ascii_lowercase();
        let count = used.entry(key).or_insert(0);
        *count += 1;
        let candidate = if *count == 1 {
            base
        } else {
            format!("{base}__{count}")
        };
        out.push(candidate);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sanitize_replaces_unsafe_characters() {
        assert_eq!(sanitize_component("PG01"), "PG01");
        assert_eq!(sanitize_component("A/B C"), "A_B_C");
        assert_eq!(sanitize_component(".."), "item");
        assert_eq!(sanitize_component(""), "item");
    }

    #[test]
    fn sanitize_keeps_unicode_letters_and_escapes_windows_reserved_names() {
        assert_eq!(sanitize_component("棉花_PC01"), "棉花_PC01");
        assert_eq!(sanitize_component("CON"), "_CON");
        assert_eq!(sanitize_component("com1.fastq"), "_com1.fastq");
    }

    #[test]
    fn safe_primer_names_reserve_unmatched() {
        let raw = vec!["unmatched".to_string(), "PG01".to_string()];
        assert_eq!(safe_primer_names(&raw), vec!["unmatched__primer", "PG01"]);
    }

    #[test]
    fn unique_names_are_case_insensitively_unique() {
        let raw = vec![
            "PG01".to_string(),
            "PG01".to_string(),
            "pg01".to_string(),
            "A:B".to_string(),
            "A/B".to_string(),
        ];
        let names = unique_names(&raw);
        assert_eq!(names, vec!["PG01", "PG01__2", "pg01__3", "A_B", "A_B__2"]);
    }
}
