//! The OpenSTA harness of the acceptance test of the written SPEF file,
//! `pex/tests/spef.rs`, which declares it by path. OpenSTA is run as the
//! program `openroad`, which reads a LEF; it is used as an external
//! program and none of its source is read.
//!
//! A Tcl script is run by `openroad -no_splash -exit` in a private
//! directory under the system temporary directory, which is removed
//! again whatever the program did. A test calls [`openroad_version`]
//! first and returns, printing that it is skipped, when the program is
//! not installed: the reader check is reproduced where `openroad` is on
//! `PATH`, and elsewhere the committed capture of a run stands in for
//! it.

use std::fs;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

/// The version `openroad -version` prints, or `None` when the program is
/// not on `PATH`.
pub fn openroad_version() -> Option<String> {
    match Command::new("openroad")
        .arg("-version")
        .stdin(Stdio::null())
        .output()
    {
        Ok(output) => Some(String::from_utf8_lossy(&output.stdout).trim().to_string()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => None,
        Err(error) => panic!("cannot start openroad: {error}"),
    }
}

/// Runs the Tcl script `script` by `openroad -no_splash -exit` in a
/// directory of its own, holding the `files` by name, that is removed
/// afterwards, and returns what the program wrote to its standard output
/// and then to its standard error. The script names the files as given:
/// the output then holds no path, so that it can be compared with a
/// committed capture.
pub fn openroad_output(files: &[(&str, &str)], script: &str) -> String {
    static RUN: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!(
        "pex-openroad-{}-{}",
        std::process::id(),
        RUN.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&dir).unwrap();
    for (name, text) in files {
        fs::write(dir.join(name), text).unwrap();
    }
    fs::write(dir.join("run.tcl"), script).unwrap();
    let output = Command::new("openroad")
        .args(["-no_splash", "-exit", "run.tcl"])
        .current_dir(&dir)
        .env("PWD", &dir)
        .stdin(Stdio::null())
        .output()
        .unwrap();
    let mut text = String::from_utf8_lossy(&output.stdout).into_owned();
    text.push_str(&String::from_utf8_lossy(&output.stderr));
    fs::remove_dir_all(&dir).unwrap();
    text
}
