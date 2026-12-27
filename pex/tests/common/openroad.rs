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
