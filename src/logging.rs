use std::fs::File;
use std::io::{BufWriter, IsTerminal, Write};
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

use anyhow::{Context, Result};
use indicatif::MultiProgress;
use tracing_subscriber::fmt::time::Uptime;
use tracing_subscriber::fmt::writer::MakeWriter;
use tracing_subscriber::prelude::*;

static PROGRESS: OnceLock<Mutex<Option<MultiProgress>>> = OnceLock::new();

fn current_progress() -> Option<MultiProgress> {
    PROGRESS
        .get_or_init(|| Mutex::new(None))
        .lock()
        .ok()
        .and_then(|guard| guard.clone())
}

/// Emits formatted events to stderr, hiding progress bars while a line prints.
struct StderrWriter;

impl<'a> MakeWriter<'a> for StderrWriter {
    type Writer = StderrSink;

    fn make_writer(&'a self) -> Self::Writer {
        StderrSink { buf: Vec::new() }
    }
}

/// Buffers one formatted event, then prints it in a single progress-bar-safe write.
struct StderrSink {
    buf: Vec<u8>,
}

impl Write for StderrSink {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.buf.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        if !self.buf.is_empty() {
            let line = std::mem::take(&mut self.buf);
            emit_stderr(&line);
        }
        Ok(())
    }
}

impl Drop for StderrSink {
    fn drop(&mut self) {
        if !self.buf.is_empty() {
            let line = std::mem::take(&mut self.buf);
            emit_stderr(&line);
        }
    }
}

fn emit_stderr(line: &[u8]) {
    let mut stderr = std::io::stderr().lock();
    let _ = match current_progress() {
        Some(progress) => progress.suspend(|| stderr.write_all(line)),
        None => stderr.write_all(line),
    };
    let _ = stderr.flush();
}

/// Emits formatted events to the log file.
struct FileWriter {
    file: Arc<Mutex<BufWriter<File>>>,
}

impl<'a> MakeWriter<'a> for FileWriter {
    type Writer = FileSink;

    fn make_writer(&'a self) -> Self::Writer {
        FileSink(Arc::clone(&self.file))
    }
}

struct FileSink(Arc<Mutex<BufWriter<File>>>);

impl Write for FileSink {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let mut file = self
            .0
            .lock()
            .map_err(|_| std::io::Error::other("log file lock poisoned"))?;
        let written = file.write(buf)?;
        file.flush()?;
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        let mut file = self
            .0
            .lock()
            .map_err(|_| std::io::Error::other("log file lock poisoned"))?;
        file.flush()
    }
}

/// Installs the process-wide `tracing` subscriber.
pub fn init(level: tracing_subscriber::filter::LevelFilter, log_file: Option<&Path>) -> Result<()> {
    let timer = Uptime::default();
    let stderr_layer = tracing_subscriber::fmt::layer()
        .with_timer(timer)
        .with_thread_names(true)
        .with_ansi(std::io::stderr().is_terminal())
        .with_writer(StderrWriter)
        .with_filter(level);

    match log_file {
        Some(path) => {
            let file = open_log_file(path)?;
            let file_layer = tracing_subscriber::fmt::layer()
                .with_timer(timer)
                .with_thread_names(true)
                .with_ansi(false)
                .with_writer(FileWriter { file })
                .with_filter(level);
            install(
                tracing_subscriber::registry()
                    .with(stderr_layer)
                    .with(file_layer),
            )
        }
        None => install(tracing_subscriber::registry().with(stderr_layer)),
    }
}

fn install<S>(subscriber: S) -> Result<()>
where
    S: tracing::Subscriber + Send + Sync + for<'a> tracing_subscriber::registry::LookupSpan<'a>,
{
    subscriber
        .try_init()
        .map_err(|err| anyhow::anyhow!("failed to install the tracing subscriber: {err}"))
}

fn open_log_file(path: &Path) -> Result<Arc<Mutex<BufWriter<File>>>> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .with_context(|| format!("cannot create log directory {}", parent.display()))?;
        }
    }
    let file =
        File::create(path).with_context(|| format!("cannot create log file {}", path.display()))?;
    Ok(Arc::new(Mutex::new(BufWriter::new(file))))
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
