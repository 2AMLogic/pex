//! A layout to a reduced RC network, its SPEF file, its SPICE subcircuit
//! and a JSON summary. [`extract`] resolves the [`Layout`] against the
//! [`Stackup`], cuts every region of every net into panels and solves them,
//! in one dense solve or, above its limit, window by window, extracts
//! the stitched resistance mesh of each net, joins
//! the two into one [`Network`] as [`rc::extract_multilayer`] does and
//! reduces it by a time-constant threshold; an [`Extraction`] holds the
//! reduced network, the [`spef::Design`] of its nets and the [`Summary`],
//! and writes each file.
//!
//! # Extraction
//!
//! The shapes of the whole layout, every net's, are meshed with
//! [`Nets::geometry`] in the `surface` convention and under the panel
//! [`MeshControl`](capacitance::MeshControl) of [`Options`], and solved in
//! the [`Dielectric`], a homogeneous [`Medium`] or the [`StratifiedMedium`]
//! of the stackup's slabs. A conductor of the solve that no net names is
//! held at zero volts, as [`rc`](crate::rc) says, unless it is
//! [floating metal](#floating-metal), which the solve eliminates.
//!
//! Each net with a pin has its sheets from [`Nets::conductors`],
//! etched, and its cuts, and [`resistance::extract_multilayer_mesh`] keeps
//! the mesh of each; the sheets and the charges are joined into one
//! network, whose unknowns are named `<net>:<layer>:<k>` and whose kept
//! nodes are the pins, under their names. The network is reduced at
//! `threshold_s`: zero keeps every node, and the pins stay whatever the
//! threshold. The SPEF file lists one `*D_NET` per net, its connections
//! one per pin in the order of the net's pins, a `*P` record for a port and
//! an `*I` record for a pin of an instance; the SPICE subcircuit has the
//! pins as its ports. Each file is written by its writer and refuses what
//! the writer refuses.
//!
//! # Nets with one pin or none
//!
//! A net with one pin, a gate, a stub or a port seen from one side, is
//! extracted as any other: a distributed network from its one pin, the
//! mesh of its sheets with every cell a node, the pin kept and each cell's
//! capacitance at that cell. No current flows between pins, so no terminal
//! matrix is solved, its [`NetSummary::resistance_ohm`] is empty and the
//! resistances are in the SPEF and SPICE files alone; a reduction treats
//! its nodes as those of any net. Its coupling to another extracted net is
//! in the blocks of both, and no longer in that net's capacitance to ground.
//! As a net with more pins, it is to be joined: shapes of one name that no
//! cut or overlap connects are an [`Error::Resistance`], and the join
//! refuses a negative share at one of its nodes as at any other.
//!
//! A net with no pin has no node to hang a network from: it is left out of
//! every file and named in a [`Summary::warnings`] entry instead. Its metal
//! stays in the capacitance solve, where it is held at zero volts, so its
//! capacitance is counted as its neighbours' capacitance to ground. The
//! pins of a layout are unique, so the nets in the files, the nets in the
//! warnings and the floating conductors are the nets of the layout without
//! rest.
//!
//! # Floating metal
//!
//! A net is floating metal when every shape of it is
//! [`floating`](crate::layout::Shape::floating) and none gave it a name
//! ([`Net::floating`](crate::layout::Net::floating)), or, under
//! [`Options::float_unnamed`], when no shape gave it a name and it has no
//! pin ([`Net::given`](crate::layout::Net::given)): dummy fill, connected
//! to nothing. Such a conductor carries no net charge in the capacitance
//! solve and has no row or column, as
//! [`capacitance`](crate::capacitance#floating-conductors) says; it has no
//! network, no node in any file and no warning, and is counted in
//! [`Summary::floating`]. The default is as it was: an unmarked shape
//! belongs to a net, named or derived, and is held at zero volts.
//!
//! # Names
//!
//! A pin is a node under its
//! [`node_name`](crate::layout::Pin::node_name), and no two pins share
//! one, which [`Layout::resolve`] checks. A node named like an unknown of
//! a net, `<net>:<layer>:<k>` with a net of the layout, a conductor layer
//! of the stackup and a number, would be that node too, so it is
//! [`Error::PinNamesACell`] before anything is meshed. The SPICE node
//! names are the writer's rule of the pin names and are checked there.
//!
//! # Etch bias
//!
//! The panel mesh is that of the shapes as [`capacitance::mesh`] etches
//! them, so the sheets are [`Nets::conductors`] etched: under a bias both
//! engines see the same metal, and under none the sheets are as drawn.
//!
//! # Temperature
//!
//! Under [`Options::temperature_c`] the sheet resistance of every
//! conductor and the resistance per cut of every via layer that carries a
//! [temperature coefficient](crate::stackup#temperature) is scaled to that
//! temperature, in degrees Celsius, from the reference temperature of the
//! stackup by [`Stackup::at_temperature`], before the layout is resolved
//! and anything is meshed. The resistance meshes, the join, the reduction,
//! the three files and the summary all see the scaled values, and so do
//! the reports of a resistance extraction written from the resolved nets.
//! The capacitance reads none of them, so at a threshold of zero it is
//! the same at every temperature; under a reduction the network may
//! differ, as the time constants change. Without a temperature nothing is
//! scaled, and the files are those of a stackup without coefficients,
//! byte for byte.
//!
//! A layer that carries no coefficient keeps its resistance, and each is a
//! [`Warning::NoTemperatureCoefficient`] naming it: never silence. A
//! coefficient with no reference temperature to apply it from is refused,
//! and so is a factor that is not finite and positive, as an
//! [`Error::Temperature`] naming the layer. The temperature asked for and
//! the reference it was scaled from are [`Summary::temperature`]: the JSON
//! summary writes them under `temperature`, and the SPEF file carries them
//! as a comment after its header. An extraction without a temperature has
//! neither, as before.
//!
//! # Corners
//!
//! A [process corner](crate::stackup::corner) is applied by the caller,
//! before [`extract`]: it is given the stackup of
//! [`Corner::apply`](crate::stackup::corner::Corner::apply), with the
//! dielectric built from that stackup, and [`Options::corner`] names it.
//! [`Options::temperature_c`] then scales the resistances of the corner. The
//! JSON summary writes the name under `corner` and the SPEF file carries it
//! as a comment after its header, before that of a temperature. Without a
//! name neither is written.
//!
//! # Dense and windowed
//!
//! One dense electrostatic solve takes up to
//! [`MAX_SOLVE_PANELS`](capacitance::MAX_SOLVE_PANELS) panels, 8192. A
//! mesh above it is solved window by window, as
//! [`capacitance::windowed`](crate::capacitance::windowed) describes:
//! every section of a conductor, a tile of `section_um` micrometres of
//! [`Options::windows`], in a window of every panel within `halo_um`
//! micrometres of it, and the charge of every panel is joined into the
//! network as the dense one is, through
//! [`rc::extract_windowed_multilayer`] and its stratified form.
//! [`Options::windowed`] takes that path below the limit too, so that the
//! two can be compared on one layout; without it a mesh of 8192 panels or
//! fewer is solved densely. Under [`Options::default`] the halo is 5 µm
//! and the section 10 µm: in the tables of `capacitance::windowed`, nine
//! lines of 0.5 µm at a pitch of 1 µm over a ground plane, the halo lies
//! between the rows of 4.5 and 6.5 µm, whose worst entry against a dense
//! solve is 2.0e-3 and 1.2e-3 of the geometric mean of the two diagonal
//! entries, and the section is the 10 µm row of the table of sections,
//! 8.6e-4 at a halo of 4 µm. The error on another layout is to be
//! measured on it: `windowed` with a finite halo against the dense path,
//! as `pex/tests/pipeline.rs` does.
//!
//! A window above the limit is [`Error::WindowTooLarge`], with the
//! conductor, the count and the limit: shorten the section or the halo, or
//! coarsen the panels. Nothing falls back to another path. Every other
//! fault of the windowed solve and of its join is an [`Error::Join`] that
//! names the [`rc::Error`]: an invalid control, a window that does not
//! solve or a matrix that breaks an invariant (`Window`), a coupling whose
//! two estimates disagree (`InconsistentCoupling`) or a node of negative
//! share (`NegativeShare`).
//!
//! *Cost, measured.* `cargo test --release -p pex --test pipeline -- \
//! --ignored --nocapture` runs the two gated tests of `pex/tests/pipeline.rs`
//! and prints their times, and `/usr/bin/time -v` around each gives the
//! peak memory of its process. Measured on 2026-12-27 with rustc 1.100.0,
//! each test on one thread of a shared host, in two runs whose times
//! differed with its load. 250 lines of 4 µm by 0.5 µm at a pitch of 1 µm,
//! thin sheets in a dielectric of 3.9 over a ground plane at zero, in
//! panels of 0.25 µm and cells of 0.5 µm, 8000 panels and just below the
//! limit, at threshold zero: the dense path took 166 to 197 s and peaked
//! at 856 to 910 MB; the windowed path, with a halo of 2.5 µm and each
//! line whole, 10 to 12 s in 250 windows of at most 192 panels, and
//! differed from the dense one by at most 6.1e-5 on a net's total
//! capacitance and 3.6e-3 on a coupling over the geometric mean of the
//! two totals, alike in both runs. The same bus of twenty lines of 10 µm
//! in panels of 0.5 µm, with a halo of 1.5 µm in sections of 2.5 µm, runs
//! in every test run and differs by at most 3.2e-3 and 9.6e-3. 192 lines
//! of 16 µm, 24,576 panels, took 17 to 20 s by the windowed path with a
//! halo of 1 µm in sections of 4 µm, 768 windows of at most 144 panels,
//! in a test that peaks at 112 MB with the matrix solved once more.
//!
//! *Threads.* [`Options::windows`] carries
//! [`threads`](capacitance::WindowControl::threads), one by default: the
//! windows are solved in the order of the sections on the calling thread,
//! which starts no thread. Two or more share the windows between threads
//! and give the same SPEF, SPICE and JSON bytes bit for bit; the `pex`
//! command takes the count as `--threads`. What the count costs and what
//! it saves is in [capacitance::windowed](crate::capacitance::windowed#threads).
//!
//! # Narrowband
//!
//! Under a positive [`Options::frequency_hz`], over a [`StratifiedMedium`]
//! with a conducting or lossy slab, the capacitance solve is complex: one dense
//! solve, [`solve_admittance_charges`](capacitance::solve_admittance_charges),
//! up to 5792 panels, and the
//! [windowed admittance](capacitance::windowed#conducting-slabs) above that
//! or under [`Options::windowed`], with the halo, the section side and the
//! threads of [`Options::windows`]. A window above 5792 panels is an
//! [`Error::WindowTooLarge`]. The halo a layout needs depends on its
//! substrate and is larger than over an insulator; the default is not a
//! claim of accuracy. The join is the
//! [narrowband network](crate::rc#narrowband-network):
//! the metal resistances, `C_eff` and the substrate conductances to ground
//! and between nets, at that frequency alone. The reduction treats the
//! substrate conductances as any other. SPICE and JSON carry the network.
//! [`Extraction::spef`] refuses one with a conductance to ground or between
//! nets, a [`spef::Error::ResistorToGround`] or
//! [`spef::Error::ResistorBetweenNets`], as SPEF has no record for either;
//! a SPEF file that a complex solve does give names the frequency in a
//! comment. For timing SPEF, extract electrostatically.
//!
//! No frequency and zero are the electrostatic extraction, which ignores
//! conductivity, a [`Warning::ConductivityIgnored`] when a slab conducts,
//! and dielectric loss, a [`Warning::DielectricLossIgnored`] when a slab
//! has one. A stack with a
//! [`loss_tangent`](crate::stackup::DielectricLayer::loss_tangent) and no
//! conductivity takes the complex solve at a positive frequency as a
//! conducting one does, and what this section says of conducting slabs and
//! substrate conductances holds for it too.
//! Zero is not the limit of a conductive solve at DC
//! ([zero frequency](capacitance::admittance#zero-frequency-and-lossless-stacks)).
//! A positive frequency over slabs that all insulate without loss is the
//! electrostatic extraction too, windowed above the dense limit as that is.
//! A frequency with a homogeneous dielectric is refused.
//!
//! The JSON summary writes a frequency that was asked for under
//! `narrowband`. After a complex solve each net has a
//! `substrate_conductance`, its totals to ground (`ground_s`) and to each
//! other net (`coupling_s`) in siemens, of the network *before* reduction
//! (`conductance_stage`); the capacitances beside them are as reduced.
//! `resistance_ohm` is the metal alone.
//!
//! # Summary
//!
//! [`Extraction::json`] writes the summary as one JSON object: the design,
//! the panel count, which solve ran (`solve`: `dense`, or `windowed` with
//! the halo and the section, the number of windows, the panels of the
//! largest, whether every window held the whole mesh, the pairs of nets
//! whose coupling the halo dropped and the asymmetry), the net and port
//! counts, one object per net with its
//! pins, its node count, its capacitance to ground
//! (`ground_capacitance_f`), its capacitance to each other net
//! (`coupling_capacitance_f`, by net name) and the resistance in ohms
//! between each pair of its pins (`resistance_ohm`), what the reduction
//! did, and the warnings. The asymmetry is the largest disagreement
//! between the two estimates of one coupling before they were combined,
//! over the geometric mean of the two diagonal entries; it is not an error
//! estimate, and says nothing of the error against a dense solve, which is
//! that of the halo. The dropped pairs are every pair of nets neither of
//! which has a window that held the other, lower name first and in byte
//! order, as many as there are; and `cut_floating` the floating conductors
//! a window held only in part, when there are any. The members are in a
//! fixed order and the couplings by net name, so that the same layout
//! gives the same bytes whatever the order of its shapes, cuts and pins,
//! on either path.
//!
//! `refinement` is written only by [`refine`], as
//! [Refinement](#refinement) says.
//!
//! `floating` is written only when a conductor floats: how many did
//! ([`Floating::conductors`]), and which a window cut
//! ([`Floating::cut`]). The JSON of a layout without floating shapes is
//! as it was before either, byte for byte: `cargo test --test floating`
//! holds the three files of one to the bytes the `pex` command wrote
//! before floating conductors were introduced. `temperature` is written
//! only under [`Options::temperature_c`], as [Temperature](#temperature)
//! says, and the files without one are those of a stackup without
//! coefficients, byte for byte: `cargo test --test pipeline
//! a_stackup_with_coefficients` holds the golden files to it.
//!
//! # Refinement
//!
//! [`refine`] tells whether a mesh is fine enough by solving finer ones. It
//! extracts at the mesh of [`Options`] and again with every cell of the panel
//! mesh and of the sheet mesh cut in two along each axis
//! ([`Options::halvings`]), once for each step: [`Goal::Meshes`] asks for a
//! number of steps, [`Goal::Target`] steps until the largest change is no
//! more than the target. The extraction returned, its network, summary and
//! files, is that of the finest mesh, and is what [`extract`] gives at its
//! `halvings`. The cells are cut rather than the limits halved, because a
//! limit above a length cuts nothing when halved, as the unlimited default
//! does, and two equal meshes would report a change of zero. The cells graded
//! towards an edge are cut with the rest, `edge_grading` unchanged. Both
//! meshes are cut alike; a mesh the join refuses (a negative share) is an
//! error, [`Error::FinerMesh`] for a finer one. Each step has about four
//! times the panels and cells of the one before. A layout of which no net
//! is extracted has no value to compare and is [`Error::NothingToCompare`].
//!
//! The [`RefinementReport`] holds, between the two finest meshes, each net's
//! capacitance to ground, couplings and resistances between pins on both and
//! `|fine − coarse| / |fine|`, and the worst net for each. A coupling below
//! [`Refinement::small_coupling`] ([`DEFAULT_SMALL_COUPLING`], 1 %) of its
//! net's total capacitance on the finest mesh, on both meshes, is not judged
//! by its own size: the net's small couplings are summed, and their change is
//! the largest `|fine − coarse|` of one of them over that total. A coupling
//! one mesh lacks, dropped by the halo, is zero there. A net with one pin has
//! no resistance, and the substrate conductances of a
//! [narrowband](#narrowband) solve are not compared, so such a solve is
//! [`Error::RefinementNarrowband`].
//!
//! When a finer mesh passes the dense limit and is windowed, the mesh before
//! it is solved windowed too, so that a change is never that of the path;
//! `levels` then lists that mesh twice, with the change measured by each. The
//! error of the halo is not in any change, as a finer mesh does not reduce
//! it; the report says the halo apart (`halo`). The halo cuts between panels,
//! so a finer mesh may move what a window holds.
//!
//! A target that the next mesh, of more than `max_panels` panels, would be
//! needed for is [`Error::NotConverged`]; the limit is checked on the mesh
//! before its panels are made. It does not bound the sheet cells, whose own limit is
//! an [`Error::Resistance`] in [`Error::FinerMesh`].
//!
//! ## What a change says of the error
//!
//! A change is the distance between two meshes, not a bound on the distance
//! to the answer, and a met target is a target on the change alone. On the
//! two analytic benchmarks, `cargo test --test refinement benchmarks_ --
//! --nocapture` prints the change of the benchmark's quantity beside the
//! error of the finer mesh against its reference, with one step (`--refine
//! 1`) unless two are named. Thin sheets; `change` is that of the quantity
//! itself, `reported` the largest change of the report:
//!
//! | case and quantity | `--max-edge`, `--edge-grading` | panels | reported | change | error |
//! |---|---|---|---|---|---|
//! | plates, differential | 6, 0 | 20, 80 | 3.0 % | 0.070 % | 1.53 % |
//! | plates, `--refine 2` | 6, 0 | 80, 320 | 1.7 % | 0.10 % | 1.43 % |
//! | plates, differential | 6, 4 | 260, 1040 | 0.28 % | 0.19 % | 0.93 % |
//! | plates, `--refine 2` | 6, 4 | 1040, 4160 | 0.15 % | 0.15 % | 0.78 % |
//! | strips, self | 250, 0 | 128, 512 | 10.9 % | 3.4 % | 3.6 % |
//! | strips, mutual | 250, 0 | 128, 512 | 10.9 % | 10.8 % | 10.6 % |
//! | strips, self | 250, 2 | 432, 1728 | 2.8 % | 0.92 % | 1.0 % |
//! | strips, mutual | 250, 2 | 432, 1728 | 2.8 % | 2.7 % | 3.0 % |
//!
//! `parallel-plates` is 12 by 30 µm, 0.25 µm apart in 3.9, open; its error
//! is against Palmer's approximation. `coupled-strips` is two strips 500 µm
//! wide and 250 µm apart on 500 µm of ε_r 10 over ground, stratified, per
//! length as the difference of strips of 8 and 16 widths (panels are those of
//! the longer), against the published line. **The change of a quantity is
//! below its error in every row but one, by up to twenty times for the
//! plates**, whose capacitance moves little under even cuts although it is
//! 1.5 % off. The reported largest change is that of the worst entry, which
//! for the plates is a small capacitance to ground and not the quantity of the
//! benchmark. References are approximations themselves, so an error below
//! about 1 % is not resolved by them.
//!
//! # Errors
//!
//! An [`Error`] names the stage that failed and what it reported: the
//! stackup brought to a temperature, the resolution of the layout, a pin
//! named like an unknown, the panel mesh,
//! the dense solve, a window above the dense limit, the resistance of a
//! net, the join, with the windowed solve, or the
//! reduction. Nothing is built on a fault.
//!
//! # Example
//!
//! Two wires on `M1`, each with a port at either end, in a dielectric of
//! 3.9 over a ground plane:
//!
//! ```
//! use pex::capacitance::{Boundary, Medium};
//! use pex::layout::{Direction, Layout, Pin, PinKind, Shape};
//! use pex::pipeline::{extract, Dielectric, Options, Solve};
//! use pex::resistance::Point;
//! use pex::stackup::{ConductorLayer, Stackup};
//!
//! let conductor = |name: &str, gds_layer: u32, sheet: f64| ConductorLayer {
//!     name: name.into(),
//!     gds_layer,
//!     gds_datatype: 20,
//!     z_bottom_um: 0.5,
//!     thickness_um: 0.3,
//!     sheet_resistance_ohm_per_sq: sheet,
//!     etch_bias_um: 0.0,
//!     tc1_per_k: None,
//!     tc2_per_k2: None,
//! };
//! let stackup = Stackup {
//!     dielectrics: vec![],
//!     conductors: vec![conductor("M1", 68, 0.1)],
//!     vias: vec![],
//!     reference_temperature_c: None,
//! };
//! let rect = |x0, y0, x1, y1| {
//!     vec![
//!         Point::new(x0, y0),
//!         Point::new(x1, y0),
//!         Point::new(x1, y1),
//!         Point::new(x0, y1),
//!     ]
//! };
//! let port = |name: &str, x: i64, y: i64| Pin {
//!     name: name.into(),
//!     kind: PinKind::Port,
//!     direction: Direction::InOut,
//!     layer: "M1".into(),
//!     min: Point::new(x, y),
//!     max: Point::new(x + 1000, y + 1000),
//! };
//! let layout = Layout {
//!     dbu_um: 0.001,
//!     shapes: vec![
//!         Shape { layer: "M1".into(), floating: false, net: Some("a".into()), outline: rect(0, 0, 10_000, 2000), holes: vec![] },
//!         Shape { layer: "M1".into(), floating: false, net: Some("b".into()), outline: rect(0, 4000, 10_000, 6000), holes: vec![] },
//!     ],
//!     cuts: vec![],
//!     pins: vec![
//!         port("a0", 0, 500),
//!         port("a1", 9000, 500),
//!         port("b0", 0, 4500),
//!         port("b1", 9000, 4500),
//!     ],
//! };
//! let medium = Medium {
//!     epsilon_r: 3.9,
//!     boundary: Boundary::GroundPlane { z_um: 0.0 },
//! };
//! let mut options = Options::default();
//! options.panels.max_edge_um = 1.0;
//! options.sheets.max_cell = 1000.0;
//! let extraction = extract(&layout, &stackup, &Dielectric::Homogeneous(medium), &options).unwrap();
//!
//! assert_eq!(extraction.summary.nets.len(), 2);
//! assert_eq!(extraction.summary.port_count, 4);
//! assert!(extraction.summary.warnings.is_empty());
//! // The mesh is small, so one dense solve gave the charges.
//! assert_eq!(extraction.summary.solve, Solve::Dense);
//! // The wires couple: each net has a capacitance to the other.
//! assert!(extraction.summary.nets[0].coupling_capacitance_f["b"] > 0.0);
//! // One block per net, a connection per pin, and the pins as ports.
//! let spef = extraction.spef().unwrap();
//! assert_eq!(spef.lines().filter(|line| line.starts_with("*D_NET ")).count(), 2);
//! let spice = extraction.spice("wires").unwrap();
//! assert!(spice.contains(".subckt wires a0 a1 b0 b1\n"), "{spice}");
//! // The summary names the nets and their pins.
//! let json = extraction.json().unwrap();
//! assert!(json.contains(r#""schema": "pex-layout-extraction""#), "{json}");
//! ```

use std::collections::{BTreeMap, HashSet};
use std::fmt;

use serde::Serialize;

pub use refinement::{
    refine, CouplingChange, Goal, GroundChange, GroupedChange, HaloLine, Level, NetChange,
    Refinement, RefinementReport, ResistanceChange, SmallCouplings, ValueChange, Worst,
    WorstResistance, DEFAULT_MAX_PANELS, DEFAULT_SMALL_COUPLING,
};

mod refinement;

use crate::capacitance::{
    self, Maxwell, Medium, SolveError, StratifiedMedium, SurfaceConvention, WindowError, Windowed,
    WindowedAdmittance,
};
use crate::layout::{self, Layout, Net, NetPin, Nets, PinKind};
use crate::rc;
use crate::reduce::{self, Kind, Network};
use crate::resistance::{self, Conductor, MeshControl, MultilayerExtraction, Solver};
use crate::spef;
use crate::spice;
use crate::stackup::{LayerKind, Stackup, TemperatureError};

/// The halo of the windowed solve under [`Options::default`], in
/// micrometres.
pub const DEFAULT_HALO_UM: f64 = 5.0;

/// The section side of the windowed solve under [`Options::default`], in
/// micrometres.
pub const DEFAULT_SECTION_UM: f64 = 10.0;

/// The threads of the windowed solve under [`Options::default`]: one, the
/// calling thread alone, which starts no thread. The solve gives the same
/// files at every count
/// ([`threads`](capacitance::WindowControl::threads)).
pub const DEFAULT_THREADS: usize = 1;

/// What [`extract`] is given beyond the layout, the stackup and the
/// dielectric: the settings of every stage.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// The name of the design, the `*DESIGN` of the SPEF file.
    pub design: String,
    /// How the surfaces of a shape are placed in height.
    pub surface: SurfaceConvention,
    /// The panel mesh of the capacitance solve.
    pub panels: capacitance::MeshControl,
    /// The mesh of every sheet of the resistance extraction.
    pub sheets: MeshControl,
    /// The solver of every resistance extraction.
    pub solver: Solver,
    /// The settings of the capacitance solve, dense or windowed.
    pub solve: capacitance::SolveControl,
    /// The halo, the section side and the threads of the windowed solve,
    /// taken above the dense limit and, under `windowed`, below it.
    pub windows: capacitance::WindowControl,
    /// Take the windowed solve below the dense limit too, so that the two
    /// paths can be compared on one layout.
    pub windowed: bool,
    /// The time-constant threshold of the reduction, in seconds: zero
    /// keeps every node.
    pub threshold_s: f64,
    /// Let every conductor that no net names and no pin bounds float, as
    /// well as the marked [floating metal](#floating-metal): false by
    /// default, when such a conductor is a derived net held at zero volts.
    pub float_unnamed: bool,
    /// The temperature of the resistances in degrees Celsius, as
    /// [Temperature](#temperature) says: every sheet resistance and
    /// resistance per cut of a layer that carries a temperature
    /// coefficient is scaled to it before anything is meshed. `None`
    /// leaves every resistance as written.
    pub temperature_c: Option<f64>,
    /// The [process corner](#corners) the stackup and the dielectric are
    /// at, which the JSON summary and the SPEF file name. It is a label
    /// alone and changes nothing that is extracted.
    pub corner: Option<String>,
    /// The frequency of a [narrowband](#narrowband) extraction in hertz.
    /// `None` and zero are the electrostatic extraction.
    pub frequency_hz: Option<f64>,
    /// How many times every cell of the panel mesh and of the sheet mesh is
    /// cut in two along each of its axes, over what `panels` and `sheets`
    /// say: zero, the default, is their mesh. Each step is strictly finer,
    /// whatever their limits are, and is what [`refine`] takes: see
    /// [Refinement](#refinement).
    pub halvings: u32,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            design: String::from("top"),
            surface: SurfaceConvention::FiniteThickness,
            panels: capacitance::MeshControl::default(),
            sheets: MeshControl::default(),
            solver: Solver::default(),
            solve: capacitance::SolveControl::default(),
            windows: capacitance::WindowControl {
                halo_um: DEFAULT_HALO_UM,
                section_um: DEFAULT_SECTION_UM,
                threads: DEFAULT_THREADS,
            },
            windowed: false,
            threshold_s: 0.0,
            float_unnamed: false,
            temperature_c: None,
            corner: None,
            frequency_hz: None,
            halvings: 0,
        }
    }
}

/// The dielectric of the capacitance solve: one [`Medium`] everywhere, or
/// the dielectric slabs of the stackup resolved into a
/// [`StratifiedMedium`].
#[derive(Debug, Clone)]
pub enum Dielectric {
    /// A homogeneous dielectric and its boundary.
    Homogeneous(Medium),
    /// Planar dielectric slabs. Their conductivity enters under a positive
    /// [`Options::frequency_hz`] alone.
    Stratified(StratifiedMedium),
}

/// What [`extract`] returns: the reduced network, the nets and connections
/// the SPEF writer takes, and the summary.
#[derive(Debug, Clone, PartialEq)]
pub struct Extraction {
    /// The network of every net with a pin, reduced.
    pub network: Network,
    /// The design the SPEF file names: its nets, their nodes and pins.
    pub design: spef::Design,
    /// The counts, capacitances, resistances and warnings of the layout.
    pub summary: Summary,
}

impl Extraction {
    /// The [SPEF file](crate::spef) of the design, by [`spef::write`].
    ///
    /// # Errors
    ///
    /// A [`spef::Error`] for the first fault of the design, as
    /// [`spef::write`] names it.
    pub fn spef(&self) -> Result<String, spef::Error> {
        spef::write(&self.network, &self.design)
    }

    /// The [SPICE subcircuit](crate::spice#rc-networks) `name` of the
    /// network, its pins as ports, by [`spice::write_network_subckt`].
    ///
    /// # Errors
    ///
    /// A [`spice::Error`] for a name that cannot be written or two nodes
    /// that map to one SPICE node.
    pub fn spice(&self, name: &str) -> Result<String, spice::Error> {
        spice::write_network_subckt(&self.network, name)
    }

    /// The [summary](#summary) as JSON, one member per line, ending in one
    /// newline.
    ///
    /// # Errors
    ///
    /// A [`serde_json::Error`], which no summary of finite values gives.
    pub fn json(&self) -> Result<String, serde_json::Error> {
        let summary = &self.summary;
        let report = Report {
            schema: "pex-layout-extraction",
            schema_version: 2,
            pex_version: env!("CARGO_PKG_VERSION"),
            design: &self.design.name,
            dbu_um: summary.dbu_um,
            panels: summary.panels,
            solve: &summary.solve,
            net_count: summary.net_count,
            port_count: summary.port_count,
            nets: &summary.nets,
            reduction: Reduction {
                threshold_s: summary.reduction.threshold_s,
                nodes_before: summary.reduction.nodes_before,
                nodes_after: summary.reduction.nodes_after,
                elements_before: summary.reduction.elements_before,
                elements_after: summary.reduction.elements_after,
            },
            corner: summary.corner.as_deref(),
            narrowband: summary.narrowband.as_ref(),
            temperature: summary.temperature.as_ref(),
            floating: (summary.floating.conductors > 0).then_some(&summary.floating),
            refinement: summary.refinement.as_ref(),
            warnings: summary.warnings.iter().map(WarningJson::of).collect(),
        };
        let mut text = serde_json::to_string_pretty(&report)?;
        text.push('\n');
        Ok(text)
    }
}

/// The counts, the capacitances, the resistances and the warnings of an
/// [`Extraction`]; the JSON summary writes them.
#[derive(Debug, Clone, PartialEq)]
pub struct Summary {
    /// Length of one coordinate unit of the layout, in micrometres.
    pub dbu_um: f64,
    /// The panels of the capacitance solve.
    pub panels: usize,
    /// Which capacitance solve ran, and what the windowed one reports.
    pub solve: Solve,
    /// The nets in the files: those with a pin.
    pub net_count: usize,
    /// The pins of those nets, the ports of the SPICE subcircuit.
    pub port_count: usize,
    /// One per net in the files, by name.
    pub nets: Vec<NetSummary>,
    /// What the reduction did.
    pub reduction: reduce::Report,
    /// The floating metal the capacitance solve eliminated: how many
    /// conductors, and those a window cut. Of no conductor by default.
    pub floating: Floating,
    /// The temperature the resistances were scaled to, under
    /// [`Options::temperature_c`]: `None` without one, when every
    /// resistance is as written.
    pub temperature: Option<Temperature>,
    /// The name of the process corner, [`Options::corner`].
    pub corner: Option<String>,
    /// The frequency asked for, under [`Options::frequency_hz`].
    pub narrowband: Option<Narrowband>,
    /// Omitted nets, layers without temperature coefficients, and any
    /// material warnings from the CLI's structure reader, bottom to top.
    pub warnings: Vec<Warning>,
    /// The sheet cells of the resistance meshes of every extracted net.
    pub cells: usize,
    /// What [`refine`] found between its meshes: `None` from [`extract`].
    pub refinement: Option<RefinementReport>,
}

/// The [`conductance_stage`](Narrowband::conductance_stage) of the substrate
/// conductance totals.
pub const CONDUCTANCE_STAGE: &str = "extracted_before_reduction";

/// The frequency of an extraction that asked for one, as
/// [`Summary::narrowband`] holds it and the JSON summary writes it under
/// `narrowband`: see [Narrowband](#narrowband).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Narrowband {
    /// The frequency asked for, in hertz.
    pub frequency_hz: f64,
    /// Which network the substrate conductance totals of the nets describe,
    /// [`CONDUCTANCE_STAGE`]; absent when the solve was electrostatic, at
    /// zero frequency or with no conducting or lossy slab, and no net has totals.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conductance_stage: Option<&'static str>,
}

/// The substrate conductances of one net in the network as extracted,
/// before any reduction, in siemens. Metal conductances, which join nodes
/// of one net, are in neither.
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
pub struct SubstrateConductance {
    /// The sum of the conductances from the nodes of the net to ground.
    pub ground_s: f64,
    /// The sum of the conductances between the nodes of the net and those
    /// of each other net, by its name, at its full value in both.
    pub coupling_s: BTreeMap<String, f64>,
}

/// The temperature the resistances were scaled to, as
/// [`Summary::temperature`] holds it and the JSON summary writes it under
/// `temperature`, and only when one was asked for.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Temperature {
    /// The temperature of the resistances, in degrees Celsius.
    pub celsius: f64,
    /// The reference temperature of the stackup the coefficients apply
    /// from, in degrees Celsius; absent when the stackup gives none, and
    /// then no layer carries a coefficient.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_celsius: Option<f64>,
}

impl Temperature {
    /// The comment the SPEF file carries after its header.
    fn comment(&self) -> String {
        match self.reference_celsius {
            Some(reference) => format!(
                "resistances at {} C (reference {reference} C)",
                self.celsius
            ),
            None => format!("resistances at {} C", self.celsius),
        }
    }
}

/// The floating metal of a layout, as [`Summary::floating`] counts it and
/// the JSON summary writes it under `floating`, and only when there is
/// any: a layout without floating shapes gives the same bytes as before.
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
pub struct Floating {
    /// The conductors that floated, each with no net charge and no row or
    /// column, and with no node in any file.
    pub conductors: usize,
    /// Those a window of the windowed solve held only in part, by name in
    /// byte order, each eliminated through the panels the window held of
    /// it ([`Windowed::cut_floating`](crate::capacitance::Windowed::cut_floating)).
    /// Empty in a dense solve.
    pub cut: Vec<String>,
}

/// Which capacitance solve gave the charges of the network.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "path", rename_all = "snake_case")]
pub enum Solve {
    /// One dense solve of the whole mesh.
    Dense,
    /// A windowed solve, and what it reports.
    Windowed(Windows),
}

/// What the windowed solve of an [`Extraction`] reports: the controls it
/// ran with and what it dropped, as [`Windowed`] holds them, by net name.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Windows {
    /// The halo, in micrometres: the distance within which metal enters
    /// the window of a section. Infinite, which takes everything, is
    /// written as `null`.
    pub halo_um: f64,
    /// The side of the tiles that divide a conductor into sections, in
    /// micrometres. Infinite, which leaves each conductor whole, is
    /// written as `null`.
    pub section_um: f64,
    /// The windows solved, one per section.
    pub windows: usize,
    /// The panels of the largest window.
    pub largest_window: usize,
    /// Whether every window held the whole mesh, so nothing was dropped.
    pub complete: bool,
    /// Every pair of nets neither of which has a window that held the
    /// other: their coupling was dropped and is absent from the network
    /// and from the maps of both. A net a window held only in part is
    /// coupled through that part and is not listed.
    pub dropped: DroppedPairs,
    /// The two estimates of one coupling that differed most before they
    /// were combined, `None` when no two nets shared a window. It is not
    /// an error estimate: see [Summary](#summary).
    pub asymmetry: Option<Asymmetry>,
    /// The same of the substrate conductance of a [complex](#narrowband)
    /// windowed solve, its couplings in siemens and `relative` over `ω`
    /// times the geometric mean of the two diagonal capacitances; absent
    /// otherwise.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conductance_asymmetry: Option<Box<Asymmetry>>,
    /// The floating conductors a window held only in part, as
    /// [`Floating::cut`] lists them; absent when there are none.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub cut_floating: Vec<String>,
}

/// The pairs of nets whose coupling the halo dropped: each name held once
/// and each pair as two indices, as the pairs grow with the square of the
/// nets. Written as a list of pairs of names.
#[derive(Debug, Clone, PartialEq)]
pub struct DroppedPairs {
    /// The names of the nets, in byte order.
    nets: Vec<String>,
    /// Indices into `nets`, lower first, in order.
    pairs: Vec<[usize; 2]>,
}

impl DroppedPairs {
    /// The pairs by net name, lower first, in byte order.
    pub fn iter(&self) -> impl Iterator<Item = [&str; 2]> + '_ {
        self.pairs
            .iter()
            .map(|pair| pair.map(|net| self.nets[net].as_str()))
    }

    /// The number of pairs.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// Whether no pair was dropped.
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }
}

impl Serialize for DroppedPairs {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_seq(self.iter())
    }
}

/// The two estimates of one coupling that differed most before they were
/// combined.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Asymmetry {
    /// The two nets, in byte order.
    pub nets: [String; 2],
    /// The coupling from the windows of the first net, in farads, or in
    /// siemens for [`Windows::conductance_asymmetry`].
    pub from_first: f64,
    /// The coupling from the windows of the second, in the same unit.
    pub from_second: f64,
    /// `|from_first − from_second|` over the geometric mean of the two
    /// diagonal entries.
    pub relative: f64,
}

impl Windows {
    /// The report of `solve`, a windowed solve over nets.
    fn of(solve: Windowed) -> Self {
        let asymmetry = Asymmetry::of(solve.asymmetry, &solve.conductors);
        Self {
            halo_um: solve.control.halo_um,
            section_um: solve.control.section_um,
            windows: solve.windows,
            largest_window: solve.largest_window,
            complete: solve.complete,
            dropped: DroppedPairs {
                nets: solve.conductors,
                pairs: solve.dropped,
            },
            asymmetry,
            conductance_asymmetry: None,
            cut_floating: solve.cut_floating,
        }
    }

    /// The report of `solve`, a complex windowed solve over nets.
    fn of_admittance(solve: WindowedAdmittance) -> Self {
        let nets = solve.admittance.conductors;
        let asymmetry = Asymmetry::of(solve.capacitance_asymmetry, &nets);
        let conductance_asymmetry = Asymmetry::of(solve.conductance_asymmetry, &nets).map(Box::new);
        Self {
            halo_um: solve.control.halo_um,
            section_um: solve.control.section_um,
            windows: solve.windows,
            largest_window: solve.largest_window,
            complete: solve.complete,
            dropped: DroppedPairs {
                nets,
                pairs: solve.dropped,
            },
            asymmetry,
            conductance_asymmetry,
            cut_floating: solve.cut_floating,
        }
    }
}

impl Asymmetry {
    fn of(worst: Option<capacitance::windowed::Asymmetry>, conductors: &[String]) -> Option<Self> {
        worst.map(|worst| Self {
            nets: [worst.row, worst.column].map(|k| conductors[k].clone()),
            from_first: worst.from_row,
            from_second: worst.from_column,
            relative: worst.relative,
        })
    }
}

/// One net of a [`Summary`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NetSummary {
    /// The name of the net.
    pub name: String,
    /// Its pins, the order of every resistance below: by layer, then by
    /// name.
    pub pins: Vec<String>,
    /// The nodes of the reduced network on the net, its pins included.
    pub nodes: usize,
    /// The capacitance of the net to ground in farads: the sum over its
    /// nodes, as reduced.
    pub ground_capacitance_f: f64,
    /// The capacitance of the net to each other net in farads, the sum over
    /// the nodes of both, as reduced; by the name of the other net, at its
    /// full value in the map of each of the two. A net that couples to none
    /// has an empty map.
    pub coupling_capacitance_f: BTreeMap<String, f64>,
    /// The resistance in ohms between each pair of the net's pins, the
    /// others floating: the resistance extraction's own, which the
    /// reduction keeps at direct current. Empty for a net with one pin.
    pub resistance_ohm: Vec<Resistance>,
    /// The [substrate conductances](#narrowband) of the net, from a
    /// complex solve alone.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub substrate_conductance: Option<SubstrateConductance>,
}

/// The resistance between two pins of a net.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Resistance {
    /// One pin, the lower in the order of the net's pins.
    pub a: String,
    /// The other pin.
    pub b: String,
    /// The resistance between them in ohms, the other pins floating.
    pub ohm: f64,
}

/// A diagnostic about a net or layer in the extraction.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Warning {
    /// The net has no pin, so no network.
    TooFewPins {
        /// The name of the net.
        net: String,
        /// How many pins the net has: zero in a warning of [`extract`].
        pins: usize,
    },
    /// A temperature was asked for and the conductor or via layer carries
    /// no temperature coefficient, so its resistance is as written.
    NoTemperatureCoefficient {
        /// Which kind of layer.
        kind: LayerKind,
        /// The conductor by name, or the via layer as
        /// [`ViaLayer::name`](crate::stackup::ViaLayer::name) writes it.
        layer: String,
    },
    /// A slab of the stratified medium conducts and the extraction is
    /// electrostatic, which ignores it: see [Narrowband](#narrowband).
    ConductivityIgnored,
    /// A slab of the stratified medium has a dielectric loss and the
    /// extraction is electrostatic, which ignores it: see
    /// [Narrowband](#narrowband).
    DielectricLossIgnored,
    /// A structure layer names a material and omits its conductivity.
    NonConductingMaterial {
        /// The dielectric layer's name in the structure file.
        layer: String,
    },
}

impl Warning {
    /// Which warning it is.
    pub fn code(&self) -> Code {
        match self {
            Self::TooFewPins { .. } => Code::TooFewPins,
            Self::NoTemperatureCoefficient { .. } => Code::NoTemperatureCoefficient,
            Self::NonConductingMaterial { .. } => Code::NonConductingMaterial,
            Self::ConductivityIgnored => Code::ConductivityIgnored,
            Self::DielectricLossIgnored => Code::DielectricLossIgnored,
        }
    }
}

/// The kinds of [`Warning`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Code {
    /// The net has no pin, so no network.
    TooFewPins,
    /// A temperature was asked for and the layer carries no temperature
    /// coefficient, so its resistance is as written.
    NoTemperatureCoefficient,
    /// A material reference with no explicit conductivity in the structure file.
    NonConductingMaterial,
    /// The electrostatic extraction ignored the conductivity of a slab.
    ConductivityIgnored,
    /// The electrostatic extraction ignored the dielectric loss of a slab.
    DielectricLossIgnored,
}

impl fmt::Display for Code {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::TooFewPins => "too_few_pins",
            Self::NoTemperatureCoefficient => "no_temperature_coefficient",
            Self::NonConductingMaterial => "non_conducting_material",
            Self::ConductivityIgnored => "conductivity_ignored",
            Self::DielectricLossIgnored => "dielectric_loss_ignored",
        })
    }
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFewPins { net, pins } => write!(
                f,
                "net `{net}` has {pins} pin{} and no network: at least two are needed. Its \
                 metal is held at zero volts in the capacitance solve, so its capacitance \
                 counts as its neighbours' to ground and its pin has none",
                if *pins == 1 { "" } else { "s" }
            ),
            Self::NoTemperatureCoefficient { kind, layer } => write!(
                f,
                "{} `{layer}` carries no temperature coefficient: its resistance is as \
                 written at the temperature of the extraction",
                kind.layer()
            ),
            Self::NonConductingMaterial { layer } => write!(
                f,
                "dielectric layer `{layer}` gives `material` and `eps_r` but omits \
                 `conductivity_s_m`. pex treats it as nonconducting"
            ),
            Self::ConductivityIgnored => write!(
                f,
                "a dielectric slab conducts and the extraction is electrostatic: its \
                 conductivity is ignored and the network holds no substrate conductance. \
                 Give a positive frequency to include it"
            ),
            Self::DielectricLossIgnored => write!(
                f,
                "a dielectric slab has a loss and the extraction is electrostatic: its loss is \
                 ignored and the network holds no loss conductance. Give a positive frequency to \
                 include it"
            ),
        }
    }
}

#[derive(Serialize)]
struct Report<'a> {
    schema: &'static str,
    schema_version: usize,
    pex_version: &'static str,
    design: &'a str,
    dbu_um: f64,
    panels: usize,
    solve: &'a Solve,
    net_count: usize,
    port_count: usize,
    nets: &'a [NetSummary],
    reduction: Reduction,
    #[serde(skip_serializing_if = "Option::is_none")]
    corner: Option<&'a str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    narrowband: Option<&'a Narrowband>,
    #[serde(skip_serializing_if = "Option::is_none")]
    temperature: Option<&'a Temperature>,
    #[serde(skip_serializing_if = "Option::is_none")]
    floating: Option<&'a Floating>,
    #[serde(skip_serializing_if = "Option::is_none")]
    refinement: Option<&'a RefinementReport>,
    warnings: Vec<WarningJson<'a>>,
}

/// A [`Warning`] as the JSON summary writes it: its code, what it names
/// and its message.
#[derive(Serialize)]
struct WarningJson<'a> {
    code: Code,
    #[serde(skip_serializing_if = "Option::is_none")]
    net: Option<&'a str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pins: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    layer: Option<&'a str>,
    message: String,
}

impl<'a> WarningJson<'a> {
    fn of(warning: &'a Warning) -> Self {
        let (net, pins, layer) = match warning {
            Warning::TooFewPins { net, pins } => (Some(net.as_str()), Some(*pins), None),
            Warning::NoTemperatureCoefficient { layer, .. }
            | Warning::NonConductingMaterial { layer } => (None, None, Some(layer.as_str())),
            Warning::ConductivityIgnored | Warning::DielectricLossIgnored => (None, None, None),
        };
        Self {
            code: warning.code(),
            net,
            pins,
            layer,
            message: warning.to_string(),
        }
    }
}

#[derive(Serialize)]
struct Reduction {
    threshold_s: f64,
    nodes_before: usize,
    nodes_after: usize,
    elements_before: usize,
    elements_after: usize,
}

/// Why nothing was extracted.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// The stackup could not be brought to [`Options::temperature_c`]: a
    /// coefficient with no reference temperature, a factor that is not
    /// finite and positive, or a temperature that is not finite.
    Temperature(TemperatureError),
    /// [`Layout::resolve`] refused the layout, or the etch bias could not
    /// be applied to a sheet.
    Layout(layout::Error),
    /// The node name of a pin is `pin`, `<net>:<layer>:<k>`, the name of an
    /// unknown of a net.
    PinNamesACell { pin: String },
    /// [`Options::frequency_hz`] is negative or not finite.
    InvalidFrequency(f64),
    /// [`Options::frequency_hz`] with a homogeneous dielectric, which has
    /// no conductivity.
    HomogeneousFrequency,
    /// The panel mesh could not be cut.
    Mesh(capacitance::Error),
    /// The dense solve failed.
    Solve(SolveError),
    /// The window of the sections of conductor `conductor` has `panels`
    /// panels, above the `limit` of one dense solve.
    WindowTooLarge {
        conductor: String,
        panels: usize,
        limit: usize,
    },
    /// The resistance extraction of a net failed.
    Resistance(resistance::Error),
    /// The sheets and the charges could not be joined, or the windowed
    /// solve failed: see [Dense and windowed](#dense-and-windowed).
    Join(rc::Error),
    /// The network could not be reduced.
    Reduce(reduce::Error),
    /// [`refine`] with a positive frequency over a conducting or lossy slab: the
    /// changes of substrate conductances are not measured.
    RefinementNarrowband,
    /// [`refine`] of a layout of which no net is extracted: there is no
    /// value to compare between two meshes.
    NothingToCompare,
    /// [`Refinement`] asks for no finer mesh, or for a target or a small
    /// coupling fraction that is not finite and positive.
    InvalidRefinement,
    /// A finer mesh of [`refine`], with `halvings` halvings over that of the
    /// options, could not be extracted.
    FinerMesh { halvings: u32, error: Box<Error> },
    /// The target of [`refine`] was not met within its limit of panels: the
    /// next mesh, of `panels` panels, is above `max_panels`. `change` is the
    /// largest change between the two finest meshes solved, `None` when
    /// fewer than two were.
    NotConverged {
        target: f64,
        change: Option<f64>,
        panels: usize,
        max_panels: usize,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Temperature(error) => write!(f, "{error}"),
            Self::Layout(error) => write!(f, "{error}"),
            Self::PinNamesACell { pin } => write!(
                f,
                "the node name of a pin, {pin:?}, is that of an unknown of a net, \
                 `<net>:<layer>:<k>`: rename it"
            ),
            Self::InvalidFrequency(hertz) => write!(
                f,
                "the frequency must be finite and not negative, in hertz, not {hertz}"
            ),
            Self::HomogeneousFrequency => write!(
                f,
                "a frequency needs the stratified dielectric of the stackup slabs: a \
                 homogeneous dielectric has no conductivity. Extract stratified, or give \
                 no frequency"
            ),
            Self::Mesh(error) => write!(f, "{error}"),
            Self::Solve(error) => write!(f, "{error}"),
            Self::WindowTooLarge {
                conductor,
                panels,
                limit,
            } => write!(
                f,
                "the window of conductor `{conductor}` holds {panels} panels, above the limit \
                 of {limit} of one dense solve: shorten the section or the halo, or coarsen \
                 the panels"
            ),
            Self::Resistance(error) => write!(f, "{error}"),
            Self::Join(error) => write!(f, "{error}"),
            Self::Reduce(error) => write!(f, "{error}"),
            Self::RefinementNarrowband => write!(
                f,
                "mesh refinement does not measure substrate conductances: give no positive \
                 frequency over a conducting or lossy slab with it"
            ),
            Self::NothingToCompare => write!(
                f,
                "no net is extracted, so a mesh refinement has nothing to compare. Nothing is \
                 written"
            ),
            Self::InvalidRefinement => write!(
                f,
                "a refinement needs one finer mesh or more, or a finite positive target, and a \
                 finite, not negative small coupling fraction"
            ),
            Self::FinerMesh { halvings, error } => write!(
                f,
                "the mesh refined by {halvings} halving{} cannot be extracted: {error}",
                if *halvings == 1 { "" } else { "s" }
            ),
            Self::NotConverged {
                target,
                change,
                panels,
                max_panels,
            } => {
                write!(f, "the refinement target {target} was not met: ")?;
                match change {
                    Some(change) => write!(
                        f,
                        "the largest change between the two finest meshes solved is {change:.3e}"
                    )?,
                    None => write!(f, "fewer than two meshes could be compared")?,
                }
                write!(
                    f,
                    ", and the next mesh holds {panels} panels, above the limit of {max_panels}. \
                     Nothing is written"
                )
            }
        }
    }
}

impl std::error::Error for Error {}

/// Extracts the parasitic network of `layout` drawn against `stackup`, in
/// `dielectric` and under `options`: see [Extraction](#extraction).
///
/// # Errors
///
/// An [`Error`] for the first stage that fails; nothing is extracted.
pub fn extract(
    layout: &Layout,
    stackup: &Stackup,
    dielectric: &Dielectric,
    options: &Options,
) -> Result<Extraction, Error> {
    match extract_within(layout, stackup, dielectric, options, None) {
        Ok(extraction) => Ok(extraction),
        Err(Stopped::Failed(error)) => Err(error),
        Err(Stopped::OverLimit(_)) => unreachable!("there is no limit"),
    }
}

/// Why [`extract_within`] gave no extraction.
enum Stopped {
    Failed(Error),
    /// The panels of the mesh, above the limit: nothing was solved.
    OverLimit(usize),
}

impl From<Error> for Stopped {
    fn from(error: Error) -> Self {
        Self::Failed(error)
    }
}

/// [`extract`], solving no mesh of more than `max_panels` panels.
fn extract_within(
    layout: &Layout,
    stackup: &Stackup,
    dielectric: &Dielectric,
    options: &Options,
    max_panels: Option<usize>,
) -> Result<Extraction, Stopped> {
    if let Some(hertz) = options.frequency_hz {
        if !(hertz.is_finite() && hertz >= 0.0) {
            return Err(Error::InvalidFrequency(hertz).into());
        }
        if matches!(dielectric, Dielectric::Homogeneous(_)) {
            return Err(Error::HomogeneousFrequency.into());
        }
    }
    // The frequency of a complex solve, when this extraction has one.
    let lossy = matches!(dielectric, Dielectric::Stratified(m) if !m.is_lossless());
    let frequency = options.frequency_hz.filter(|&hz| hz > 0.0 && lossy);
    // The stackup at the temperature, before anything reads a resistance.
    let scaled = options
        .temperature_c
        .map(|celsius| stackup.at_temperature(celsius))
        .transpose()
        .map_err(Error::Temperature)?;
    let stackup = scaled.as_ref().unwrap_or(stackup);
    let temperature = options.temperature_c.map(|celsius| Temperature {
        celsius,
        reference_celsius: stackup.reference_temperature_c,
    });
    let nets = layout.resolve(stackup).map_err(Error::Layout)?;
    check_pin_names(&nets, stackup)?;
    let (extracted, mut warnings) = partition(&nets, options.float_unnamed);
    if temperature.is_some() {
        warnings.extend(
            stackup
                .layers_without_coefficients()
                .map(|(kind, layer)| Warning::NoTemperatureCoefficient { kind, layer }),
        );
    }
    if let (Dielectric::Stratified(medium), None) = (dielectric, frequency) {
        if !medium.is_insulating() {
            warnings.push(Warning::ConductivityIgnored);
        }
        if medium.has_dielectric_loss() {
            warnings.push(Warning::DielectricLossIgnored);
        }
    }
    let mut geometry = nets.geometry(options.surface);
    for net in nets.nets().iter() {
        if is_floating(net, options.float_unnamed) {
            geometry.floating.insert(net.name.clone());
        }
    }
    let split = 1usize.checked_shl(options.halvings).unwrap_or(usize::MAX);
    let panels = capacitance::mesh_split(&geometry, &options.panels, split, max_panels)
        .map_err(Error::Mesh)?
        .map_err(Stopped::OverLimit)?;
    let sheets = extracted
        .iter()
        .map(|&net| nets.conductors(net, true).map_err(Error::Layout))
        .collect::<Result<Vec<_>, _>>()?;
    let extractions = sheets
        .iter()
        .map(|sheet| {
            resistance::extract_multilayer_mesh_split(
                &layers(sheet),
                &sheet.cuts,
                nets.dbu_um(),
                &options.sheets,
                split,
                &options.solver,
            )
            .map_err(Error::Resistance)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let multilayer: Vec<rc::MultilayerNet<'_>> = extracted
        .iter()
        .zip(&extractions)
        .map(|(&net, extraction)| rc::MultilayerNet {
            conductor: &nets.nets()[net].name,
            extraction,
        })
        .collect();
    let (joined, solved) = match (frequency, dielectric) {
        (Some(hz), Dielectric::Stratified(medium)) => join_narrowband(
            &multilayer,
            &panels,
            medium,
            hz,
            options,
            stackup,
            nets.dbu_um(),
        )?,
        _ => join(
            &multilayer,
            &panels,
            dielectric,
            options,
            stackup,
            nets.dbu_um(),
        )?,
    };
    let reduction = joined
        .network
        .reduce(options.threshold_s)
        .map_err(Error::Reduce)?;
    let design = design(
        &options.design,
        &nets,
        &extracted,
        &joined,
        &reduction.network,
        options
            .corner
            .iter()
            .map(|corner| format!("corner {corner}"))
            .chain(temperature.as_ref().map(Temperature::comment))
            .chain(frequency.map(|hz| format!("capacitance extracted at {hz} Hz")))
            .collect(),
    );
    let summary = Summary {
        temperature,
        corner: options.corner.clone(),
        narrowband: options.frequency_hz.map(|frequency_hz| Narrowband {
            frequency_hz,
            conductance_stage: frequency.map(|_| CONDUCTANCE_STAGE),
        }),
        ..summary(
            &nets,
            &extracted,
            &extractions,
            &joined,
            &reduction,
            solved,
            warnings,
        )
    };
    Ok(Extraction {
        network: reduction.network,
        design,
        summary,
    })
}

/// Refuses a pin whose node name is that of an unknown of a net,
/// `<net>:<layer>:<k>` with a net of the layout, a conductor layer of the
/// stackup and a number.
fn check_pin_names(nets: &Nets<'_>, stackup: &Stackup) -> Result<(), Error> {
    let net_names: HashSet<&str> = nets.nets().iter().map(|net| net.name.as_str()).collect();
    let layer_names: HashSet<&str> = stackup
        .conductors
        .iter()
        .map(|layer| layer.name.as_str())
        .collect();
    for pin in nets.nets().iter().flat_map(Net::pins) {
        let node = pin.node_name();
        let mut parts = node.splitn(3, ':');
        if let (Some(net), Some(layer), Some(k)) = (parts.next(), parts.next(), parts.next()) {
            if net_names.contains(net) && layer_names.contains(layer) && k.parse::<usize>().is_ok()
            {
                return Err(Error::PinNamesACell { pin: node });
            }
        }
    }
    Ok(())
}

/// Whether a net is floating metal under `float_unnamed`: marked so by
/// every shape of it, or, with `float_unnamed`, given no name by them and
/// holding no pin.
fn is_floating(net: &Net, float_unnamed: bool) -> bool {
    net.floating || (float_unnamed && !net.given && net.pins().count() == 0)
}

fn partition(nets: &Nets<'_>, float_unnamed: bool) -> (Vec<usize>, Vec<Warning>) {
    let mut extracted = Vec::new();
    let mut warnings = Vec::new();
    for (index, net) in nets.nets().iter().enumerate() {
        if is_floating(net, float_unnamed) {
            continue;
        }
        let pins = net.pins().count();
        if pins == 0 {
            warnings.push(Warning::TooFewPins {
                net: net.name.clone(),
                pins,
            });
        } else {
            extracted.push(index);
        }
    }
    (extracted, warnings)
}

/// What the capacitance solve gives the summary: the panels of the mesh
/// and which solve charged them.
struct Solved {
    /// The panels of the mesh.
    panels: usize,
    /// The solve that charged them.
    solve: Solve,
    /// The floating conductors, and those a window held only in part.
    floating: Floating,
    /// Whether the solve was complex, so each net has substrate totals.
    complex: bool,
}

/// Joins the resistive `nets` with the charges of their panels: those of
/// one dense solve of `panels` in `dielectric`, or, when `options.windowed`
/// is set or the mesh is above the dense limit, those of a windowed solve
/// under the windows of `options`; see [Dense and
/// windowed](#dense-and-windowed). Returns the join and what the solve
/// reports, for the summary.
fn join(
    nets: &[rc::MultilayerNet<'_>],
    panels: &capacitance::PanelMesh,
    dielectric: &Dielectric,
    options: &Options,
    stackup: &Stackup,
    dbu_um: f64,
) -> Result<(rc::Extraction, Solved), Error> {
    let solved = |solve, cut| Solved {
        panels: panels.panels.len(),
        solve,
        floating: Floating {
            conductors: panels.floating.len(),
            cut,
        },
        complex: false,
    };
    if options.windowed || panels.panels.len() > capacitance::MAX_SOLVE_PANELS {
        let (window, control) = (&options.windows, &options.solve);
        let found = match dielectric {
            Dielectric::Homogeneous(medium) => rc::extract_windowed_multilayer(
                nets, panels, medium, window, control, stackup, dbu_um,
            ),
            Dielectric::Stratified(medium) => rc::extract_windowed_multilayer_stratified(
                nets, panels, medium, window, control, stackup, dbu_um,
            ),
        }
        .map_err(windowed_error)?;
        let cut = found.solve.cut_floating.clone();
        let solve = Solve::Windowed(Windows::of(found.solve));
        return Ok((found.extraction, solved(solve, cut)));
    }
    let maxwell = solve(panels, dielectric, &options.solve)?;
    let joined =
        rc::extract_multilayer(nets, panels, &maxwell, stackup, dbu_um).map_err(Error::Join)?;
    Ok((joined, solved(Solve::Dense, Vec::new())))
}

/// [`join`] from a complex solve at `frequency_hz`, with the substrate
/// conductances: one dense solve, or, when `options.windowed` is set or the
/// mesh is above the limit of one, a windowed solve; see
/// [Narrowband](#narrowband).
fn join_narrowband(
    nets: &[rc::MultilayerNet<'_>],
    panels: &capacitance::PanelMesh,
    medium: &StratifiedMedium,
    frequency_hz: f64,
    options: &Options,
    stackup: &Stackup,
    dbu_um: f64,
) -> Result<(rc::Extraction, Solved), Error> {
    let solved = |solve, cut| Solved {
        panels: panels.panels.len(),
        solve,
        floating: Floating {
            conductors: panels.floating.len(),
            cut,
        },
        complex: true,
    };
    if options.windowed || panels.panels.len() > capacitance::admittance::MAX_COMPLEX_PANELS {
        let found = rc::extract_windowed_multilayer_admittance(
            nets,
            panels,
            medium,
            frequency_hz,
            &options.windows,
            &options.solve,
            stackup,
            dbu_um,
        )
        .map_err(windowed_error)?;
        let cut = found.solve.cut_floating.clone();
        let solve = Solve::Windowed(Windows::of_admittance(found.solve));
        return Ok((found.extraction, solved(solve, cut)));
    }
    let solve = capacitance::solve_admittance_charges(panels, medium, frequency_hz, &options.solve)
        .map_err(Error::Solve)?;
    let joined = rc::extract_multilayer_admittance(nets, panels, &solve, stackup, dbu_um)
        .map_err(Error::Join)?;
    Ok((joined, solved(Solve::Dense, Vec::new())))
}

/// The error of a windowed join: a window above the dense limit is
/// [`Error::WindowTooLarge`], every other fault the [`Error::Join`] that
/// names it.
fn windowed_error(error: rc::Error) -> Error {
    match error {
        rc::Error::Window(WindowError::Solve {
            conductor: Some(conductor),
            error: SolveError::TooManyPanels { panels, limit },
        }) => Error::WindowTooLarge {
            conductor,
            panels,
            limit,
        },
        error => Error::Join(error),
    }
}

/// The dense solve of `panels` in `dielectric`.
fn solve(
    panels: &capacitance::PanelMesh,
    dielectric: &Dielectric,
    control: &capacitance::SolveControl,
) -> Result<Maxwell, Error> {
    let result = match dielectric {
        Dielectric::Homogeneous(medium) => capacitance::solve(panels, medium, control),
        Dielectric::Stratified(medium) => capacitance::solve_stratified(panels, medium, control),
    };
    result.map_err(Error::Solve)
}

/// The sheets of a net as [`resistance::extract_multilayer_mesh`] takes them.
fn layers<'a>(sheet: &'a layout::Resistance<'_>) -> Vec<(&'a str, &'a Conductor)> {
    sheet
        .layers
        .iter()
        .map(|(name, conductor)| (name.as_str(), conductor))
        .collect()
}

/// The SPEF design: one net per extracted net, its nodes that the reduction
/// kept, terminals first, and one connection per pin.
fn design(
    name: &str,
    nets: &Nets<'_>,
    extracted: &[usize],
    joined: &rc::Extraction,
    reduced: &Network,
    comments: Vec<String>,
) -> spef::Design {
    let kept: HashSet<&str> = reduced
        .nodes()
        .iter()
        .map(|node| node.name.as_str())
        .collect();
    let mut design = Vec::with_capacity(joined.nets.len());
    for (nodes, &net) in joined.nets.iter().zip(extracted) {
        let net = &nets.nets()[net];
        let nodes: Vec<String> = nodes
            .terminals
            .iter()
            .chain(&nodes.cells)
            .filter_map(|&k| {
                let name = &joined.network.nodes()[k].name;
                kept.contains(name.as_str()).then(|| name.clone())
            })
            .collect();
        let connections = net.pins().map(connection).collect();
        design.push(spef::Net {
            name: net.name.clone(),
            nodes,
            connections,
        });
    }
    spef::Design {
        name: name.to_owned(),
        comments,
        nets: design,
    }
}

/// The `*CONN` record of a pin: its kind, its direction and its node.
fn connection(pin: &NetPin) -> spef::Connection {
    let kind = match &pin.kind {
        PinKind::Port => spef::Pin::Port(pin.name.clone()),
        PinKind::Instance { path } => spef::Pin::Instance {
            path: path.clone(),
            pin: pin.name.clone(),
        },
    };
    spef::Connection {
        pin: kind,
        direction: pin.direction,
        node: pin.node_name(),
    }
}

/// The summary of the extraction: what the reduced network holds on each
/// net, what the resistance extraction says of its pins, and the warnings.
fn summary(
    nets: &Nets<'_>,
    extracted: &[usize],
    extractions: &[MultilayerExtraction],
    joined: &rc::Extraction,
    reduction: &reduce::Reduction,
    solved: Solved,
    warnings: Vec<Warning>,
) -> Summary {
    let count = joined.nets.len();
    let mut net_of: BTreeMap<&str, usize> = BTreeMap::new();
    for (net, nodes) in joined.nets.iter().enumerate() {
        for &k in nodes.terminals.iter().chain(&nodes.cells) {
            net_of.insert(joined.network.nodes()[k].name.as_str(), net);
        }
    }
    let mut nodes_after = vec![0; count];
    let mut ground = vec![0.0; count];
    let mut coupling: Vec<BTreeMap<String, f64>> = vec![BTreeMap::new(); count];
    let mut substrate = vec![SubstrateConductance::default(); count];
    for element in joined.network.elements() {
        let Kind::Conductance(siemens) = element.kind else {
            continue;
        };
        let a = net_of[element.a.as_str()];
        match &element.b {
            None => substrate[a].ground_s += siemens,
            Some(b) => {
                // Within one net it is metal.
                let b = net_of[b.as_str()];
                if a != b {
                    for (from, to) in [(a, b), (b, a)] {
                        let name = nets.nets()[extracted[to]].name.clone();
                        *substrate[from].coupling_s.entry(name).or_insert(0.0) += siemens;
                    }
                }
            }
        }
    }
    for node in reduction.network.nodes() {
        nodes_after[net_of[node.name.as_str()]] += 1;
    }
    for element in reduction.network.elements() {
        let Kind::Capacitance(farads) = element.kind else {
            continue;
        };
        let a = net_of[element.a.as_str()];
        match &element.b {
            None => ground[a] += farads,
            Some(b) => {
                let b = net_of[b.as_str()];
                let (name_a, name_b) = (
                    &nets.nets()[extracted[a]].name,
                    &nets.nets()[extracted[b]].name,
                );
                *coupling[a].entry(name_b.clone()).or_insert(0.0) += farads;
                if a != b {
                    *coupling[b].entry(name_a.clone()).or_insert(0.0) += farads;
                }
            }
        }
    }
    let solved_complex = solved.complex;
    let summaries: Vec<NetSummary> = extracted
        .iter()
        .enumerate()
        .map(|(net, &index)| {
            let network = &extractions[net].network;
            let pins = &network.terminals;
            let mut resistance = Vec::with_capacity(pins.len() * (pins.len() - 1) / 2);
            for a in 0..pins.len() {
                for b in a + 1..pins.len() {
                    resistance.push(Resistance {
                        a: pins[a].clone(),
                        b: pins[b].clone(),
                        ohm: network.effective_resistance_at(a, b),
                    });
                }
            }
            NetSummary {
                name: nets.nets()[index].name.clone(),
                pins: pins.clone(),
                nodes: nodes_after[net],
                ground_capacitance_f: ground[net],
                coupling_capacitance_f: std::mem::take(&mut coupling[net]),
                resistance_ohm: resistance,
                substrate_conductance: solved_complex.then(|| std::mem::take(&mut substrate[net])),
            }
        })
        .collect();
    let port_count = summaries.iter().map(|net| net.pins.len()).sum();
    let Solved {
        panels,
        solve,
        floating,
        ..
    } = solved;
    Summary {
        dbu_um: nets.dbu_um(),
        panels,
        solve,
        net_count: summaries.len(),
        port_count,
        nets: summaries,
        cells: extractions
            .iter()
            .map(|extraction| extraction.network.diagnostics.cells)
            .sum(),
        refinement: None,
        reduction: reduction.report.clone(),
        floating,
        temperature: None,
        corner: None,
        narrowband: None,
        warnings,
    }
}
