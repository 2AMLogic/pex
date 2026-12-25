//! The ngspice harness shared by the acceptance tests of the written
//! subcircuits: `pex/tests/resistance.rs` of a resistor network and
//! `pex/tests/capacitance.rs` of a shunt RC network. Each test crate that
//! needs it declares `mod common;`. The OpenSTA harness of
//! `pex/tests/spef.rs` is in [`openroad`](openroad.rs), declared by path
//! by that crate alone. The checks of the invariants of an RC network, and
//! the dense linear solver, that `pex/tests/rc.rs` and `pex/tests/reduce.rs`
//! share are in [`network`](network.rs), declared by path by those two
//! crates alone.
//!
//! A deck is run by `ngspice -b` in a private directory under the system
//! temporary directory, which is removed again whatever ngspice did, and
//! the ASCII raw file the deck had ngspice write is read back. A test
//! calls [`ngspice_on_path`] first and returns, printing that it is
//! skipped, when ngspice is not installed: the simulator checks are
//! reproduced where ngspice is on `PATH` and are not required elsewhere.
//! Where they are required, as in CI, which installs ngspice,
//! `PEX_REQUIRE_NGSPICE` turns that skip into a failure: a skipped test
//! prints `ok` as a test that ran does.

use std::fs;
use std::path::Path;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Whether `ngspice` can be started from `PATH`. When it is not found and
/// `PEX_REQUIRE_NGSPICE` is set, panics with a message that names the
/// variable.
pub fn ngspice_on_path() -> bool {
    match Command::new("ngspice").arg("--version").output() {
        Ok(_) => true,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            assert!(
                std::env::var_os("PEX_REQUIRE_NGSPICE").is_none(),
                "ngspice is not on PATH and PEX_REQUIRE_NGSPICE is set: install ngspice, or \
                 unset the variable to skip the simulator checks"
            );
            false
        }
        Err(error) => panic!("cannot start ngspice: {error}"),
    }
}

/// Runs `ngspice -b` on the deck that `deck` writes for the raw file
/// `raw`, in a directory of its own that is removed afterwards, and returns
/// the text of that raw file. Panics with the output of ngspice when it
/// wrote none.
pub fn ngspice_raw(deck: impl FnOnce(&Path) -> String) -> String {
    static RUN: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!(
        "pex-ngspice-{}-{}",
        std::process::id(),
        RUN.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&dir).unwrap();
    let raw = dir.join("pex.raw");
    let path = dir.join("deck.cir");
    fs::write(&path, deck(&raw)).unwrap();
    let output = Command::new("ngspice")
        .arg("-b")
        .arg(&path)
        .current_dir(&dir)
        .output()
        .unwrap();
    let text = fs::read_to_string(&raw);
    fs::remove_dir_all(&dir).unwrap();
    text.unwrap_or_else(|error| {
        panic!(
            "ngspice wrote no raw file ({error}), exit status {}:\n{}{}",
            output.status,
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Marks the run of the test binary that
    /// [`a_missing_ngspice_fails_only_when_it_is_required`] starts, where
    /// [`ngspice_on_path`] is called alone, under the environment the parent
    /// chose: the variable is process-wide, so it is set in a child.
    const CHILD: &str = "PEX_NGSPICE_HARNESS_CHILD";

    #[test]
    fn a_missing_ngspice_fails_only_when_it_is_required() {
        if std::env::var_os(CHILD).is_some() {
            ngspice_on_path();
            return;
        }
        // An empty directory, the whole of the `PATH` of each run started
        // below.
        let empty = std::env::temp_dir().join(format!("pex-no-ngspice-{}", std::process::id()));
        fs::create_dir_all(&empty).unwrap();
        let run = |required: bool| {
            let mut command = Command::new(std::env::current_exe().unwrap());
            command
                .args([
                    "--exact",
                    "common::tests::a_missing_ngspice_fails_only_when_it_is_required",
                ])
                .env("PATH", &empty)
                .env(CHILD, "1")
                .env_remove("PEX_REQUIRE_NGSPICE");
            if required {
                command.env("PEX_REQUIRE_NGSPICE", "1");
            }
            let output = command.output().unwrap();
            let text = format!(
                "{}{}",
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr)
            );
            (output.status, text)
        };
        let skipped = run(false);
        let refused = run(true);
        fs::remove_dir_all(&empty).unwrap();
        assert!(
            skipped.0.success() && skipped.1.contains("1 passed"),
            "{}",
            skipped.1
        );
        assert!(
            !refused.0.success() && refused.1.contains("1 failed"),
            "{}",
            refused.1
        );
        assert!(refused.1.contains("PEX_REQUIRE_NGSPICE"), "{}", refused.1);
    }
}
