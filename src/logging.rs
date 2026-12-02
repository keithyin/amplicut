use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

use anyhow::{Context, Result};
use indicatif::MultiProgress;
use log::{LevelFilter, Log, Metadata, Record};

static START: OnceLock<Instant> = OnceLock::new();
static PROGRESS: OnceLock<Mutex<Option<MultiProgress>>> = OnceLock::new();

struct SimpleLogger {
    level: LevelFilter,
    file: Option<Mutex<BufWriter<File>>>,
}

impl SimpleLogger {
    fn format_line(&self, record: &Record<'_>) -> String {
        let elapsed = START
            .get()
            .map(|start| start.elapsed().as_secs_f64())
            .unwrap_or(0.0);
        let thread = std::thread::current();
        let thread_name = thread.name().unwrap_or("-");
        let target = record
            .target()
            .strip_prefix("amplicut::")
            .unwrap_or(record.target());
        format!(
            "[{elapsed:>9.3}s {level:<5} {thread_name:<8}] {target}: {message}\n",
            level = record.level(),
            message = record.args(),
        )
    }

    fn emit(&self, line: &str) {
        let mut stderr = std::io::stderr().lock();
        let _ = stderr.write_all(line.as_bytes());
        let _ = stderr.flush();
        if let Some(file) = &self.file {
            if let Ok(mut file) = file.lock() {
                let _ = file.write_all(line.as_bytes());
                let _ = file.flush();
            }
        }
    }
}

impl Log for SimpleLogger {
    fn enabled(&self, metadata: &Metadata<'_>) -> bool {
        metadata.level() <= self.level
    }

    fn log(&self, record: &Record<'_>) {
        if !self.enabled(record.metadata()) {
            return;
        }
        let line = self.format_line(record);
        let progress = PROGRESS
            .get_or_init(|| Mutex::new(None))
            .lock()
            .ok()
            .and_then(|guard| guard.clone());
        match progress {
            Some(progress) => progress.suspend(|| self.emit(&line)),
            None => self.emit(&line),
        }
    }

    fn flush(&self) {
        let _ = std::io::stderr().flush();
        if let Some(file) = &self.file {
            if let Ok(mut file) = file.lock() {
                let _ = file.flush();
            }
        }
    }
}

/// Installs the process-wide logger.
pub fn init(level: LevelFilter, log_file: Option<&Path>) -> Result<()> {
    let file = match log_file {
        Some(path) => {
            if let Some(parent) = path.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent).with_context(|| {
                        format!("cannot create log directory {}", parent.display())
                    })?;
                }
            }
            let file = File::create(path)
                .with_context(|| format!("cannot create log file {}", path.display()))?;
            Some(Mutex::new(BufWriter::new(file)))
        }
        None => None,
    };

    let _ = START.set(Instant::now());
    let logger = Box::new(SimpleLogger { level, file });
    log::set_boxed_logger(logger).context("failed to install the logger")?;
    log::set_max_level(level);
    Ok(())
}

/// Lets log lines temporarily hide progress bars while they are printed.
pub fn attach_progress(progress: MultiProgress) {
    let slot = PROGRESS.get_or_init(|| Mutex::new(None));
    if let Ok(mut guard) = slot.lock() {
        *guard = Some(progress);
    }
}

/// Stops suspending progress bars around log lines.
pub fn detach_progress() {
    if let Some(slot) = PROGRESS.get() {
        if let Ok(mut guard) = slot.lock() {
            *guard = None;
        }
    }
}
