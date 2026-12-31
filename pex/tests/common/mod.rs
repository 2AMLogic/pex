//! The ngspice harness shared by the acceptance tests of the written
//! subcircuits: `pex/tests/resistance.rs` of a resistor network and
//! `pex/tests/capacitance.rs` of a shunt RC network. Each test crate that
//! needs it declares `mod common;`. The OpenSTA harness of the SPEF tests,
//! `pex/tests/spef.rs` and `pex/tests/pipeline.rs`, with the buffer cell
//! their designs are built from, is in [`openroad`](openroad.rs), declared
//! by path by those two crates. The checks of the invariants of an RC
//! network, and the dense linear solver, that `pex/tests/rc.rs`,
//! `pex/tests/reduce.rs` and `pex/tests/pipeline.rs` share are in
//! [`network`](network.rs), declared by path by those crates. The wire
//! fixtures, and the tolerance rule of those checks, that
//! `pex/tests/rc.rs` and `pex/tests/rc_windowed.rs` share are in
//! [`wire_fixtures`](wire_fixtures.rs), declared by path by those two
//! crates alone. The positive definiteness check of a matrix that
//! `pex/tests/capacitance.rs` and `pex/tests/floating.rs` share is in
//! [`positive_definite`](positive_definite.rs), declared by path by those
//! two crates alone.
//!
//! A deck is run by `ngspice -b` in a private directory under the system
//! temporary directory, which is removed again whatever ngspice did, and
//! the ASCII raw file the deck had ngspice write is read back, to be
//! parsed by [`parse_raw`]. A test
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

/// The variables and the points of an ASCII raw file.
pub struct Raw {
    /// The name of each variable, in the order of the file.
    pub names: Vec<String>,
    /// At each point, the value of each variable in the order of `names`,
    /// as `[real, imaginary]`; the imaginary part of a real file is zero.
    pub points: Vec<Vec<[f64; 2]>>,
}

/// Parses the ASCII raw file `text` that ngspice wrote: the `Flags:` line
/// says whether its values are real or complex, the `Variables:` section
/// lists the variables, as many as `No. Variables:` says, and the `Values:`
/// section holds, for each point, its index and then one value per
/// variable, a complex one a pair `real,imaginary` without a space. Panics
/// with `text` on a file of any other shape.
pub fn parse_raw(text: &str) -> Raw {
    let line_after = |key: &str| {
        text.split_once(key)
            .and_then(|(_, rest)| rest.lines().next())
            .unwrap_or_else(|| panic!("no {key:?} line:\n{text}"))
            .trim()
    };
    let complex = match line_after("Flags: ") {
        "real" => false,
        "complex" => true,
        flags => panic!("unknown flags {flags:?}:\n{text}"),
    };
    let (header, values) = text
        .split_once("\nVariables:\n")
        .and_then(|(_, rest)| rest.split_once("\nValues:\n"))
        .unwrap_or_else(|| panic!("no Variables and Values sections:\n{text}"));
    let names: Vec<String> = header
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            line.split('\t')
                .nth(2)
                .unwrap_or_else(|| panic!("no name in {line:?}:\n{text}"))
                .to_string()
        })
        .collect();
    assert_eq!(
        line_after("No. Variables: ").parse(),
        Ok(names.len()),
        "{text}"
    );
    let number = |token: &str| -> f64 {
        token
            .parse()
            .unwrap_or_else(|_| panic!("no number in {token:?}:\n{text}"))
    };
    let value = |token: &&str| {
        if complex {
            let (re, im) = token
                .split_once(',')
                .unwrap_or_else(|| panic!("no pair in {token:?}:\n{text}"));
            [number(re), number(im)]
        } else {
            [number(token), 0.0]
        }
    };
    let tokens: Vec<&str> = values.split_whitespace().collect();
    assert_eq!(tokens.len() % (names.len() + 1), 0, "{text}");
    let points = tokens
        .chunks(names.len() + 1)
        .map(|point| point[1..].iter().map(value).collect())
        .collect();
    Raw { names, points }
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
    fn a_raw_file_parses_as_its_flags_say_and_a_malformed_one_panics() {
        let file = |flags: &str, values: &str| {
            format!(
                "Flags: {flags}\nNo. Variables: 2\nNo. Points: 2\nVariables:\n\
                 \t0\ttime\ttime\n\t1\tv(a)\tvoltage\nValues:\n{values}"
            )
        };
        let real = parse_raw(&file("real", "0\t1\n\t2\n\n1\t3\n\t4\n"));
        assert_eq!(real.names, ["time", "v(a)"]);
        assert_eq!(
            real.points,
            [[[1.0, 0.0], [2.0, 0.0]], [[3.0, 0.0], [4.0, 0.0]]]
        );
        let complex = parse_raw(&file("complex", "0\t1,2\n\t3,-4\n"));
        assert_eq!(complex.points, [[[1.0, 2.0], [3.0, -4.0]]]);
        for (flags, values) in [
            ("real", "0\t1\n"),
            ("real", "0\t1,0\n\t2,0\n"),
            ("complex", "0\t1,0\n\t2\n"),
            ("padded", "0\t1\n\t2\n"),
        ] {
            let text = file(flags, values);
            assert!(
                std::panic::catch_unwind(|| parse_raw(&text)).is_err(),
                "{text}"
            );
        }
    }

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
