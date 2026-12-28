//! The OpenSTA harness of the acceptance tests of written SPEF files,
//! `pex/tests/spef.rs` and `pex/tests/pipeline.rs`, which declare it by
//! path, and the buffer cell their designs are built from, [LEF] and
//! [Liberty](liberty), written here from scratch. OpenSTA is run as the
//! program `openroad`, which reads a LEF; it is used as an external
//! program and none of its source is read.
//!
//! A Tcl script is run by `openroad -no_splash -exit` in a private
//! directory under the system temporary directory, which is removed
//! again whatever the program did. A test calls [`openroad_version`]
//! first and returns, printing that it is skipped, when the program is
//! not installed: the reader check is reproduced where `openroad` is on
//! `PATH`, and elsewhere the committed capture of a run stands in for
//! it. Where it is required, as in CI, which installs the pinned build
//! of the committed captures, `PEX_REQUIRE_OPENROAD` turns that skip
//! into a failure that names the variable: a skipped test prints `ok`
//! as a test that ran does.
//!
//! A run that exits non-zero is refused by [`openroad_output`]: with
//! `-exit`, the program exits with 1 on every error of the script, a
//! command it does not know, a file it cannot read or a line of the SPEF
//! file it cannot parse. A warning does not stop it, as for a net of the
//! file the design does not have, nor does a report of nothing: both are
//! left to the caller's check of the report, which refuses a warning, an
//! error, a net not reported and another capacitance.

use std::fs;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

/// The version `openroad -version` prints, or `None` when the program is
/// not on `PATH`. When it is not found and `PEX_REQUIRE_OPENROAD` is
/// set, panics with a message that names the variable; when it exits
/// non-zero, panics with what it wrote.
pub fn openroad_version() -> Option<String> {
    let output = match Command::new("openroad")
        .arg("-version")
        .stdin(Stdio::null())
        .output()
    {
        Ok(output) => output,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            assert!(
                std::env::var_os("PEX_REQUIRE_OPENROAD").is_none(),
                "openroad is not on PATH and PEX_REQUIRE_OPENROAD is set: install openroad, or \
                 unset the variable to skip the OpenSTA checks"
            );
            return None;
        }
        Err(error) => panic!("cannot start openroad: {error}"),
    };
    assert!(
        output.status.success(),
        "openroad -version exited with {}:\n{}{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    Some(String::from_utf8_lossy(&output.stdout).trim().to_string())
}

/// Runs the Tcl script `script` by `openroad -no_splash -exit` in a
/// directory of its own, holding the `files` by name, that is removed
/// afterwards, and returns what the program wrote to its standard output
/// and then to its standard error. The script names the files as given:
/// the output then holds no path, so that it can be compared with a
/// committed capture. Panics with what the program wrote when it exited
/// non-zero.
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
    assert!(
        output.status.success(),
        "openroad exited with {}:\n{text}",
        output.status
    );
    text
}

/// The LEF of the OpenSTA design: one routing layer and one cell, a
/// buffer with the input `A` and the output `Z`.
pub const LEF: &str = "VERSION 5.8 ;\n\
BUSBITCHARS \"[]\" ;\n\
DIVIDERCHAR \"/\" ;\n\
UNITS\n\
  DATABASE MICRONS 1000 ;\n\
END UNITS\n\
MANUFACTURINGGRID 0.005 ;\n\
SITE unit\n\
  SIZE 0.46 BY 2.72 ;\n\
  CLASS CORE ;\n\
END unit\n\
LAYER met1\n\
  TYPE ROUTING ;\n\
  DIRECTION HORIZONTAL ;\n\
  PITCH 0.34 ;\n\
  WIDTH 0.14 ;\n\
  END met1\n\
MACRO BUF\n\
  CLASS CORE ;\n\
  ORIGIN 0 0 ;\n\
  SIZE 1.38 BY 2.72 ;\n\
  PIN A\n\
    DIRECTION INPUT ;\n\
    USE SIGNAL ;\n\
    PORT\n\
      LAYER met1 ;\n\
        RECT 0 1.2 0.2 1.4 ;\n\
    END\n\
  END A\n\
  PIN Z\n\
    DIRECTION OUTPUT ;\n\
    USE SIGNAL ;\n\
    PORT\n\
      LAYER met1 ;\n\
        RECT 1.18 1.2 1.38 1.4 ;\n\
    END\n\
  END Z\n\
END BUF\n\
END LIBRARY\n";

/// The Liberty of the OpenSTA design: the library `demo` and the cell
/// `BUF`, its pins with a capacitance and one combinational timing arc
/// with 2 by 2 tables.
const LIBERTY: &str = "library (demo) {\n\
  technology (cmos);\n\
  delay_model : table_lookup;\n\
  time_unit : \"1ns\";\n\
  capacitive_load_unit (1, fF);\n\
  pulling_resistance_unit : \"1kohm\";\n\
  voltage_unit : \"1V\";\n\
  current_unit : \"1mA\";\n\
  operating_conditions (typical) {\n\
    process : 1;\n\
    voltage : 1;\n\
    temperature : 25;\n\
  }\n\
  default_operating_conditions : typical;\n\
  lu_table_template (timing_2x2) {\n\
    variable_1 : input_net_transition;\n\
    variable_2 : total_output_net_capacitance;\n\
    index_1 (\"0.0, 1.0\");\n\
    index_2 (\"0.0, 1.0\");\n\
  }\n\
  cell (BUF) {\n\
    area : 3.75;\n\
    pin (A) {\n\
      direction : input;\n\
      capacitance : 1.0;\n\
    }\n\
    pin (Z) {\n\
      direction : output;\n\
      function : \"A\";\n\
      timing () {\n\
        related_pin : \"A\";\n\
        timing_sense : positive_unate;\n\
        timing_type : combinational;\n\
";
const LIBERTY_ARCS: [&str; 4] = [
    "cell_rise",
    "cell_fall",
    "rise_transition",
    "fall_transition",
];
const LIBERTY_END: &str = "      }\n\
    }\n\
  }\n\
}\n";

/// The Liberty text, its four tables written by one rule.
pub fn liberty() -> String {
    let mut text = String::from(LIBERTY);
    for arc in LIBERTY_ARCS {
        text.push_str(&format!("        {arc} (timing_2x2) {{\n"));
        text.push_str("          index_1 (\"0.0, 1.0\");\n");
        text.push_str("          index_2 (\"0.0, 1.0\");\n");
        text.push_str("          values (\"0.0, 0.1\", \"0.1, 0.2\");\n");
        text.push_str("        }\n");
    }
    text.push_str(LIBERTY_END);
    text
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::{Path, PathBuf};

    /// The mark of the run of the test binary that each test of this
    /// module starts, where the function under test is called alone under
    /// the environment the parent chose: `PATH` and the variables are
    /// process-wide, so they are set in a child.
    const CHILD: &str = "PEX_OPENROAD_HARNESS_CHILD";

    /// Runs the test of this module named `test` in a child whose `PATH`
    /// is `dir`, marked by `CHILD` with `test`, with `PEX_REQUIRE_OPENROAD`
    /// set when `required` is set, and returns whether the child passed
    /// with what it wrote.
    fn run_child(test: &str, dir: &Path, required: bool) -> (bool, String) {
        let mut command = Command::new(std::env::current_exe().unwrap());
        command
            .args(["--exact", &format!("openroad::tests::{test}")])
            .env("PATH", dir)
            .env(CHILD, test)
            .env_remove("PEX_REQUIRE_OPENROAD");
        if required {
            command.env("PEX_REQUIRE_OPENROAD", "1");
        }
        let output = command.output().unwrap();
        (
            output.status.success(),
            format!(
                "{}{}",
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr)
            ),
        )
    }

    #[test]
    fn a_missing_openroad_fails_only_when_it_is_required() {
        if std::env::var_os(CHILD).is_some() {
            openroad_version();
            return;
        }
        // An empty directory, the whole of the `PATH` of each run started
        // below.
        let empty = std::env::temp_dir().join(format!("pex-no-openroad-{}", std::process::id()));
        fs::create_dir_all(&empty).unwrap();
        let test = "a_missing_openroad_fails_only_when_it_is_required";
        let skipped = run_child(test, &empty, false);
        let refused = run_child(test, &empty, true);
        fs::remove_dir_all(&empty).unwrap();
        assert!(skipped.0 && skipped.1.contains("1 passed"), "{}", skipped.1);
        assert!(
            !refused.0 && refused.1.contains("1 failed"),
            "{}",
            refused.1
        );
        assert!(refused.1.contains("PEX_REQUIRE_OPENROAD"), "{}", refused.1);
    }

    /// A directory holding an `openroad` that writes `output` and exits
    /// with `status`: the whole of the `PATH` of the run started below.
    #[cfg(unix)]
    fn broken_openroad(output: &str, status: i32) -> PathBuf {
        use std::os::unix::fs::PermissionsExt;
        let dir = std::env::temp_dir().join(format!("pex-broken-openroad-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let script = dir.join("openroad");
        fs::write(
            &script,
            format!("#!/bin/sh\necho '{output}' >&2\nexit {status}\n"),
        )
        .unwrap();
        fs::set_permissions(&script, fs::Permissions::from_mode(0o755)).unwrap();
        dir
    }

    #[cfg(unix)]
    #[test]
    fn a_run_that_exits_non_zero_is_refused() {
        if std::env::var_os(CHILD).is_some() {
            openroad_output(&[], "report_net in");
            return;
        }
        let dir = broken_openroad("[ERROR STA-0001] a broken run", 1);
        let test = "a_run_that_exits_non_zero_is_refused";
        let refused = run_child(test, &dir, false);
        fs::remove_dir_all(&dir).unwrap();
        assert!(
            !refused.0 && refused.1.contains("1 failed"),
            "{}",
            refused.1
        );
        assert!(
            refused.1.contains("openroad exited with")
                && refused.1.contains("[ERROR STA-0001] a broken run"),
            "{}",
            refused.1
        );
    }
}
