//! The ngspice harness shared by the acceptance tests of the written
//! subcircuits: `pex/tests/resistance.rs` of a resistor network and
//! `pex/tests/capacitance.rs` of a shunt RC network. Each test crate that
//! needs it declares `mod common;`. The OpenSTA harness of
//! `pex/tests/spef.rs` is in [`openroad`](openroad.rs), declared by path
//! by that crate alone. The checks of the invariants of an RC network
//! shared by `pex/tests/rc.rs` and `pex/tests/reduce.rs` are in
//! [`network`](network.rs), declared by path by those two crates alone.
//!
//! A deck is run by `ngspice -b` in a private directory under the system
//! temporary directory, which is removed again whatever ngspice did, and
//! the ASCII raw file the deck had ngspice write is read back. A test
//! calls [`ngspice_on_path`] first and returns, printing that it is
//! skipped, when ngspice is not installed: the simulator checks are
//! reproduced where ngspice is on `PATH` and are not required elsewhere.

use std::fs;
use std::path::Path;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Whether `ngspice` can be started from `PATH`.
pub fn ngspice_on_path() -> bool {
    match Command::new("ngspice").arg("--version").output() {
        Ok(_) => true,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => false,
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
