use std::io::IsTerminal;
use std::time::Duration;

use console::Term;
use std::sync::{Mutex, OnceLock};

use indicatif::{MultiProgress, ProgressBar, ProgressDrawTarget, ProgressStyle};

use crate::config::ProgressMode;

/// Owns the overall and per-worker progress bars.
pub struct ProgressReporter {
    multi: MultiProgress,
    overall: ProgressBar,
    enabled: bool,
    total_files: usize,
}

impl ProgressReporter {
    pub fn new(mode: ProgressMode, total_files: usize) -> Self {
        let enabled = match mode {
            ProgressMode::Always => true,
            ProgressMode::Never => false,
            ProgressMode::Auto => std::io::stderr().is_terminal(),
        };
        let target = match (enabled, mode) {
            (false, _) => ProgressDrawTarget::hidden(),
            // Force output even when stderr is not a terminal.
            (true, ProgressMode::Always) => {
                ProgressDrawTarget::term_like(Box::new(Term::buffered_stderr()))
            }
            (true, _) => ProgressDrawTarget::stderr(),
        };
        let multi = MultiProgress::with_draw_target(target);
        let overall = multi.add(ProgressBar::new(total_files as u64));
        overall.set_style(
            ProgressStyle::with_template(
                "{spinner:.green} [{bar:32.cyan/blue}] {pos:>3}/{len:3} files | {msg}",
            )
            .expect("overall progress template is valid")
            .progress_chars("=>-"),
        );
        overall.set_message("0 reads");

        if enabled {
            attach_progress(multi.clone());
        }

        Self {
            multi,
            overall,
            enabled,
            total_files,
        }
    }

    pub fn worker_bar(&self, label: &str) -> Option<ProgressBar> {
        if !self.enabled {
            return None;
        }
        let bar = self.multi.add(ProgressBar::new_spinner());
        bar.set_style(
            ProgressStyle::with_template("{spinner:.green} {msg} | {pos} reads | {per_sec}")
                .expect("worker progress template is valid"),
        );
        bar.set_message(short_label(label));
        bar.enable_steady_tick(Duration::from_millis(120));
        Some(bar)
    }

    pub fn finish_bar(&self, bar: &ProgressBar) {
        bar.finish_and_clear();
        self.multi.remove(bar);
    }

    pub fn inc_file(&self, total_reads: u64) {
        if !self.enabled {
            return;
        }
        self.overall.inc(1);
        self.overall.set_message(format!("{total_reads} reads"));
    }

    pub fn finish(&self, total_reads: u64) {
        if !self.enabled {
            return;
        }
        self.overall
            .finish_with_message(format!("{total_reads} reads | {} files", self.total_files));
        detach_progress();
    }
}

fn short_label(label: &str) -> String {
    const LIMIT: usize = 48;
    if label.chars().count() <= LIMIT {
        return label.to_string();
    }
    let mut short: String = label.chars().take(LIMIT - 3).collect();
    short.push_str("...");
    short
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_label_respects_char_boundaries() {
        assert_eq!(short_label("sample"), "sample");
        let long = "样".repeat(60);
        let short = short_label(&long);
        assert_eq!(short.chars().count(), 48);
        assert!(short.ends_with("..."));
    }
}

static ACTIVE_PROGRESS: OnceLock<Mutex<Option<MultiProgress>>> = OnceLock::new();

/// Returns the active progress group so logs can print without corrupting bars.
#[allow(dead_code)] // used by the binary's logging module
pub(crate) fn current_progress() -> Option<MultiProgress> {
    ACTIVE_PROGRESS
        .get_or_init(|| Mutex::new(None))
        .lock()
        .ok()
        .and_then(|guard| guard.clone())
}

fn attach_progress(progress: MultiProgress) {
    let slot = ACTIVE_PROGRESS.get_or_init(|| Mutex::new(None));
    if let Ok(mut guard) = slot.lock() {
        *guard = Some(progress);
    }
}

fn detach_progress() {
    if let Some(slot) = ACTIVE_PROGRESS.get() {
        if let Ok(mut guard) = slot.lock() {
            *guard = None;
        }
    }
}

/// Runs `f` while progress bars are suspended, so stderr output is not corrupted.
pub(crate) fn with_progress_suspended<R>(f: impl FnOnce() -> R) -> R {
    match current_progress() {
        Some(progress) => progress.suspend(f),
        None => f(),
    }
}
