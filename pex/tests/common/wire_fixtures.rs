//! The wire fixtures that the acceptance tests `pex/tests/rc.rs` of the
//! dense RC join and `pex/tests/rc_windowed.rs` of the windowed one
//! share, which declare it by path: lengths are micrometres, drawn in a
//! database unit of 1 nm; a wire is of 10 ohm per square; and [`check`]
//! holds a network to the invariants within one tolerance rule, so that
//! both joins are held to it alike. The three-metal process of the
//! multilayer suites, and a run of a net on one of its layers, are in
//! [`multilayer`].
//!
//! [`check`] hands the network to [`check_invariants`] of the `network`
//! module, which the two crates declare by path as well.

use std::fmt::Write as _;
use std::sync::OnceLock;

use super::network::check_invariants;
use pex::capacitance::Shape;
use pex::reduce::{Kind, Network};
use pex::resistance::{Conductor, Point, Terminal};
use pex::stackup::Stackup;

pub const DBU_UM: f64 = 0.001;

pub const R_SQ: f64 = 10.0;

pub fn dbu(um: f64) -> i64 {
    (um / DBU_UM).round() as i64
}

pub fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    vec![
        Point::new(dbu(x0), dbu(y0)),
        Point::new(dbu(x1), dbu(y0)),
        Point::new(dbu(x1), dbu(y1)),
        Point::new(dbu(x0), dbu(y1)),
    ]
}

/// Tolerances of [`check_invariants`] from the scale of `network`: its
/// largest element of each kind, times `1e-12`.
pub fn check(network: &Network) {
    let scale = |conductance: bool| {
        network
            .elements()
            .iter()
            .filter(|e| {
                matches!(
                    (conductance, e.kind),
                    (true, Kind::Conductance(_)) | (false, Kind::Capacitance(_))
                )
            })
            .map(|e| e.kind.value())
            .fold(0.0, f64::max)
    };
    check_invariants(network, 1e-12 * scale(true), 1e-12 * scale(false));
}

/// The three-metal process of the multilayer suites, `M1` under `M2`
/// under `M3`, and a run of a net on one of its layers.
pub mod multilayer {
    use super::*;

    pub const RSQ: [f64; 3] = [10.0, 5.0, 2.0];
    pub const R_VIA: f64 = 100.0;

    /// Thin sheets are at 0.5, 1.3 and 2.1 µm above the ground plane.
    pub fn process() -> &'static Stackup {
        static ONCE: OnceLock<Stackup> = OnceLock::new();
        ONCE.get_or_init(|| {
            let mut text = String::from(
                "[[dielectrics]]\nz_bottom_um = 0.0\nthickness_um = 0.35\nepsilon_r = 3.9\n",
            );
            for (i, rsq) in RSQ.iter().enumerate() {
                write!(
                    text,
                    "[[conductors]]\nname = \"M{n}\"\ngds_layer = {n}\ngds_datatype = 0\n\
                     z_bottom_um = {z}\nthickness_um = 0.3\n\
                     sheet_resistance_ohm_per_sq = {rsq}\netch_bias_um = 0.0\n",
                    n = i + 1,
                    z = 0.35 + 0.8 * i as f64,
                )
                .unwrap();
            }
            for n in 1..3 {
                write!(
                    text,
                    "[[vias]]\nlower = \"M{n}\"\nupper = \"M{}\"\n\
                     resistance_per_cut_ohm = {R_VIA}\ncut_width_um = 1.0\n",
                    n + 1
                )
                .unwrap();
            }
            Stackup::from_toml(&text).unwrap()
        })
    }

    /// One wire 1 µm wide of a net: its layer (from 0), its ends along `x`,
    /// its bottom edge `y`, and the terminals at its left and right ends.
    #[derive(Clone, Copy)]
    pub struct Run {
        layer: usize,
        x: [f64; 2],
        y: f64,
        terminals: [Option<&'static str>; 2],
    }

    pub fn run(layer: usize, x0: f64, x1: f64, y: f64) -> Run {
        Run {
            layer,
            x: [x0, x1],
            y,
            terminals: [None, None],
        }
    }

    impl Run {
        pub fn left(mut self, name: &'static str) -> Self {
            self.terminals[0] = Some(name);
            self
        }

        pub fn right(mut self, name: &'static str) -> Self {
            self.terminals[1] = Some(name);
            self
        }

        pub fn name(&self) -> String {
            format!("M{}", self.layer + 1)
        }

        pub fn conductor(&self) -> Conductor {
            let [x0, x1] = self.x;
            let (low, high) = (dbu(self.y), dbu(self.y + 1.0));
            let mut terminals = Vec::new();
            if let Some(name) = self.terminals[0] {
                terminals.push(Terminal::edge(
                    name,
                    Point::new(dbu(x0), low),
                    Point::new(dbu(x0), high),
                ));
            }
            if let Some(name) = self.terminals[1] {
                terminals.push(Terminal::edge(
                    name,
                    Point::new(dbu(x1), high),
                    Point::new(dbu(x1), low),
                ));
            }
            Conductor {
                sheet_resistance: RSQ[self.layer],
                outline: rect(x0, self.y, x1, self.y + 1.0),
                holes: Vec::new(),
                terminals,
            }
        }

        pub fn shape(&self, conductor: &str) -> Shape {
            Shape {
                layer: self.name(),
                conductor: conductor.into(),
                outline: rect(self.x[0], self.y, self.x[1], self.y + 1.0),
                holes: Vec::new(),
            }
        }
    }
}
