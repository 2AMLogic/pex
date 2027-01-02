//! Windowed admittance over a conducting substrate against the dense complex
//! solve of the same mesh.
//!
//! The fixture: parallel M1 wires 1 µm wide, 0.4 µm thick, 1 µm apart,
//! resting on 10 S/m silicon (ε_r 11.9) under 3 µm of oxide (ε_r 3.9) and
//! air, panels of at most 1 µm, thick surfaces, the default solver settings.
//! Metal on the silicon is what has passive branches: see
//! `tests/narrowband.rs`.
//!
//! `cargo test --release -p pex --test windowed_narrowband -- --nocapture`
//! prints the tables. The extraction above the dense limit is ignored by
//! default:
//! `cargo test --release -p pex --test windowed_narrowband -- --ignored
//! --nocapture`.

use std::f64::consts::TAU;
use std::time::Instant;

use pex::capacitance::{
    mesh, solve_admittance, solve_windowed_admittance, solve_windowed_stratified, Admittance,
    Backside, PanelMesh, SolveControl, SolveError, StratifiedMedium, WindowControl, WindowError,
    WindowedAdmittance,
};
use pex::layout::{Direction, Layout, Pin, PinKind, Shape};
use pex::pipeline::{extract, Dielectric, Error, Extraction, Options, Solve};
use pex::reduce::Kind;
use pex::resistance::Point;
use pex::stackup::{ConductorLayer, DielectricLayer, Stackup};

const SIGMA: f64 = 10.0;
const FREQUENCY: f64 = 1e10;
const OPEN: Backside = Backside::Open { epsilon_r: 1.0 };

/// Silicon `depth` µm deep and 3 µm of oxide, M1 with its bottom at `z`.
fn stackup(sigma: f64, depth: f64, z: f64) -> Stackup {
    let slab = |z_bottom_um, thickness_um, epsilon_r, conductivity_s_per_m| DielectricLayer {
        z_bottom_um,
        thickness_um,
        epsilon_r,
        conductivity_s_per_m,
        loss_tangent: 0.0,
    };
    Stackup {
        dielectrics: vec![slab(-depth, depth, 11.9, sigma), slab(0.0, 3.0, 3.9, 0.0)],
        conductors: vec![ConductorLayer {
            name: "M1".into(),
            gds_layer: 68,
            gds_datatype: 20,
            z_bottom_um: z,
            thickness_um: 0.4,
            sheet_resistance_ohm_per_sq: 0.1,
            etch_bias_um: 0.0,
            tc1_per_k: None,
            tc2_per_k2: None,
        }],
        vias: vec![],
        reference_temperature_c: None,
    }
}

fn medium(stack: &Stackup, backside: Backside) -> StratifiedMedium {
    StratifiedMedium::new(stack, 1.0, backside).unwrap()
}

fn rectangle(net: String, [x0, y0, x1, y1]: [i64; 4], floating: bool) -> Shape {
    Shape {
        layer: "M1".into(),
        floating,
        net: Some(net),
        outline: vec![
            Point::new(x0, y0),
            Point::new(x1, y0),
            Point::new(x1, y1),
            Point::new(x0, y1),
        ],
        holes: vec![],
    }
}

/// `count` wires along `x`, `length` µm long at a pitch of 2 µm, each with a
/// port at either end; named so that byte order is the order across the bus.
fn bus(count: usize, length: i64) -> Layout {
    let end = 1000 * length;
    let mut shapes = Vec::new();
    let mut pins = Vec::new();
    for i in 0..count {
        let y = 2000 * i as i64;
        shapes.push(rectangle(format!("n{i:04}"), [0, y, end, y + 1000], false));
        for (side, x) in [0, end - 1000].into_iter().enumerate() {
            pins.push(Pin {
                name: format!("p{i:04}_{side}"),
                kind: PinKind::Port,
                direction: Direction::InOut,
                layer: "M1".into(),
                min: Point::new(x, y),
                max: Point::new(x + 1000, y + 1000),
            });
        }
    }
    Layout {
        dbu_um: 0.001,
        shapes,
        cuts: vec![],
        pins,
    }
}

/// Two wires 8 µm long, 3 µm apart, with four floating squares between them.
fn filled() -> Layout {
    let mut layout = bus(2, 8);
    for shape in &mut layout.shapes[1..] {
        for point in &mut shape.outline {
            point.y += 2000;
        }
    }
    for pin in &mut layout.pins[2..] {
        pin.min.y += 2000;
        pin.max.y += 2000;
    }
    for k in 0..4 {
        let x = 500 + 2000 * k;
        let mut square = rectangle(String::new(), [x, 1500, x + 1000, 2500], true);
        square.net = None;
        layout.shapes.push(square);
    }
    layout
}

fn panels(layout: &Layout, stack: &Stackup) -> PanelMesh {
    let options = options(None);
    let nets = layout.resolve(stack).unwrap();
    let mut geometry = nets.geometry(options.surface);
    for net in nets.nets().iter().filter(|net| net.floating) {
        geometry.floating.insert(net.name.clone());
    }
    mesh(&geometry, &options.panels).unwrap()
}

fn options(frequency_hz: Option<f64>) -> Options {
    let mut options = Options {
        frequency_hz,
        ..Options::default()
    };
    options.panels.max_edge_um = 1.0;
    options.sheets.max_cell = 1000.0;
    options
}

fn window(halo_um: f64, section_um: f64, threads: usize) -> WindowControl {
    WindowControl {
        halo_um,
        section_um,
        threads,
    }
}

fn windowed(
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    hertz: f64,
    control: WindowControl,
) -> Result<WindowedAdmittance, WindowError> {
    solve_windowed_admittance(panels, medium, hertz, &control, &SolveControl::default())
}

fn dense(panels: &PanelMesh, medium: &StratifiedMedium, hertz: f64) -> Admittance {
    solve_admittance(panels, medium, hertz, &SolveControl::default()).unwrap()
}

/// `Y` rows and columns of `reference` in the order of `result`.
fn matched(result: &WindowedAdmittance, reference: &Admittance) -> Vec<usize> {
    result
        .admittance
        .conductors
        .iter()
        .map(|name| reference.conductors.iter().position(|r| r == name).unwrap())
        .collect()
}

fn magnitude([re, im]: [f64; 2]) -> f64 {
    re.hypot(im)
}

/// The largest `|Y_w − Y_d|` entry over (the largest `|Y_d[i][i]|`, the
/// geometric mean of the two diagonal entries of the pair), and the largest
/// error of `G` and of `C_eff` over the means of their own diagonals.
fn errors(result: &WindowedAdmittance, reference: &Admittance) -> [f64; 4] {
    let index = matched(result, reference);
    let largest = index
        .iter()
        .map(|&p| magnitude(reference.admittance(p, p)))
        .fold(0.0, f64::max);
    let mut worst = [0.0_f64; 4];
    for (i, &p) in index.iter().enumerate() {
        for (j, &q) in index.iter().enumerate() {
            let [g, b] = result.admittance.admittance(i, j);
            let [g0, b0] = reference.admittance(p, q);
            let y = magnitude([g - g0, b - b0]);
            let pair =
                magnitude(reference.admittance(p, p)) * magnitude(reference.admittance(q, q));
            let mean = |m: &[Vec<f64>]| (m[p][p] * m[q][q]).sqrt();
            let found = [
                y / largest,
                y / pair.sqrt(),
                (g - g0).abs() / mean(&reference.conductance),
                (result.admittance.capacitance[i][j] - reference.capacitance[p][q]).abs()
                    / mean(&reference.capacitance),
            ];
            for (worst, found) in worst.iter_mut().zip(found) {
                *worst = worst.max(found);
            }
        }
    }
    worst
}

fn check_symmetric(result: &WindowedAdmittance) {
    for matrix in [
        &result.admittance.conductance,
        &result.admittance.capacitance,
    ] {
        for (i, row) in matrix.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                assert_eq!(value.to_bits(), matrix[j][i].to_bits(), "[{i}][{j}]");
            }
        }
    }
}

#[test]
fn a_halo_over_the_whole_layout_reproduces_the_dense_admittance() {
    let stack = stackup(SIGMA, 4.0, 0.0);
    for (layout, floating) in [(bus(5, 4), 0), (filled(), 4)] {
        let panels = panels(&layout, &stack);
        assert_eq!(panels.floating.len(), floating);
        for backside in [Backside::Ground, OPEN] {
            let medium = medium(&stack, backside);
            let reference = dense(&panels, &medium, FREQUENCY);
            for section in [f64::INFINITY, 2.5] {
                let control = window(f64::INFINITY, section, 1);
                let result = windowed(&panels, &medium, FREQUENCY, control).unwrap();
                check_symmetric(&result);
                assert!(result.complete && result.dropped.is_empty());
                assert!(result.cut_floating.is_empty());
                assert_eq!(
                    result.admittance.conductors.len(),
                    reference.conductors.len()
                );
                let [error, ..] = errors(&result, &reference);
                println!(
                    "{floating} floating, {backside:?}, section {section}: {error:.1e} of the \
                     largest diagonal entry"
                );
                assert!(error <= 1e-9, "{error:e}");
            }
        }
    }
}

/// The ends of an element, and whether it is a conductance.
type Ends = (bool, String, Option<String>);

/// Every element of the network by its ends.
fn elements(extraction: &Extraction) -> Vec<(Ends, f64)> {
    let mut found: Vec<_> = extraction
        .network
        .elements()
        .into_iter()
        .map(|e| {
            let conductance = matches!(e.kind, Kind::Conductance(_));
            ((conductance, e.a.clone(), e.b.clone()), e.kind.value())
        })
        .collect();
    found.sort_by(|a, b| a.0.cmp(&b.0));
    found
}

/// The wire of a node of [`bus`]: a pin `p0001_0` or a cell `n0001:…`.
fn net_index(node: &str) -> usize {
    node[1..5].parse().unwrap()
}

fn run(layout: &Layout, stack: &Stackup, options: &Options) -> Result<Extraction, Error> {
    let dielectric = Dielectric::Stratified(medium(stack, Backside::Ground));
    extract(layout, stack, &dielectric, options)
}

#[test]
fn the_join_of_whole_windows_is_the_dense_network() {
    let stack = stackup(SIGMA, 4.0, 0.0);
    for layout in [bus(5, 4), filled()] {
        let reference = run(&layout, &stack, &options(Some(FREQUENCY))).unwrap();
        assert_eq!(reference.summary.solve, Solve::Dense);
        for section in [f64::INFINITY, 2.5] {
            let mut asked = options(Some(FREQUENCY));
            asked.windowed = true;
            asked.windows = window(f64::INFINITY, section, 1);
            let found = run(&layout, &stack, &asked).unwrap();
            assert!(matches!(&found.summary.solve, Solve::Windowed(w) if w.complete));
            let (a, b) = (elements(&found), elements(&reference));
            assert_eq!(a.len(), b.len());
            let capacitance = b
                .iter()
                .filter(|e| !e.0 .0)
                .fold(0.0_f64, |m, e| m.max(e.1));
            // The largest diagonal entry of the substrate `G`. Metal links
            // are many decades above it, so they are no scale for it.
            let substrate = reference
                .summary
                .nets
                .iter()
                .map(|net| {
                    let totals = net.substrate_conductance.as_ref().unwrap();
                    totals.ground_s + totals.coupling_s.values().sum::<f64>()
                })
                .fold(0.0_f64, f64::max);
            assert!(capacitance > 0.0 && substrate > 0.0);
            let (mut branches, mut links) = (0, 0);
            for (a, b) in a.iter().zip(&b) {
                assert_eq!(a.0, b.0);
                let (conductance, from, to) = &a.0;
                let metal = *conductance
                    && to
                        .as_ref()
                        .is_some_and(|to| net_index(to) == net_index(from));
                let scale = if !conductance {
                    capacitance
                } else if metal {
                    links += 1;
                    b.1
                } else {
                    branches += 1;
                    substrate
                };
                assert!(
                    (a.1 - b.1).abs() <= 1e-9 * scale,
                    "{:?} {} {}",
                    a.0,
                    a.1,
                    b.1
                );
            }
            assert!(branches > 0 && links > 0);
        }
    }
}

#[test]
fn metal_beyond_every_window_does_not_size_the_kernel() {
    let stack = stackup(SIGMA, 4.0, 0.0);
    // Two wires, the second moved to `pitch_um` from the first: each
    // window of a 3.5 um halo holds one wire at either pitch.
    let apart = |pitch_um: i64| {
        let mut layout = bus(2, 4);
        let shift = 1000 * pitch_um - 2000;
        for point in &mut layout.shapes[1].outline {
            point.y += shift;
        }
        for pin in &mut layout.pins[2..] {
            pin.min.y += shift;
            pin.max.y += shift;
        }
        layout
    };
    let mut asked = options(Some(FREQUENCY));
    asked.windowed = true;
    asked.windows = window(3.5, f64::INFINITY, 2);
    let near = run(&apart(8), &stack, &asked).unwrap();
    let far = run(&apart(3002), &stack, &asked).unwrap();
    let (near, far) = (elements(&near), elements(&far));
    assert_eq!(near.len(), far.len());
    for (near, far) in near.iter().zip(&far) {
        assert_eq!(near.0, far.0);
        assert!(
            (near.1 - far.1).abs() <= 1e-9 * near.1,
            "{:?} {} {}",
            near.0,
            near.1,
            far.1
        );
    }
    // The electrostatic windows over the same slabs share the kernel sizing.
    let medium = medium(&stack, Backside::Ground);
    let panels = panels(&apart(3002), &stack);
    solve_windowed_stratified(
        &panels,
        &medium,
        &window(3.5, f64::INFINITY, 1),
        &SolveControl::default(),
    )
    .unwrap();
}

const HALOS: [f64; 3] = [1.5, 3.5, 7.5];

/// The measured errors of `Y`, rounded up: at each halo, for each substrate
/// and frequency of [`the_error_at_three_halos`].
const BOUNDS: [[[f64; 3]; 2]; 3] = [
    [[2.7e-2, 6.9e-3, 6.3e-4], [3.6e-2, 1.2e-2, 1.8e-3]],
    [[6.2e-2, 3.3e-2, 1.5e-2], [6.8e-2, 3.4e-2, 1.5e-2]],
    [[1.3e-1, 7.6e-2, 4.8e-2], [1.0e-1, 5.7e-2, 2.8e-2]],
];

#[test]
fn the_error_at_three_halos() {
    let layout = bus(9, 4);
    let substrates = [
        ("grounded at 4 um", 4.0, Backside::Ground),
        ("grounded at 40 um", 40.0, Backside::Ground),
        ("open, 4 um thick", 4.0, OPEN),
    ];
    for ((name, depth, backside), bounds) in substrates.into_iter().zip(BOUNDS) {
        let stack = stackup(SIGMA, depth, 0.0);
        let panels = panels(&layout, &stack);
        let medium = medium(&stack, backside);
        for (hertz, bounds) in [1e9, 1e11].into_iter().zip(bounds) {
            let reference = dense(&panels, &medium, hertz);
            let ratio = SIGMA / (TAU * hertz * 8.854_187_812_8e-12 * 11.9);
            let mut last = f64::INFINITY;
            for (halo, bound) in HALOS.into_iter().zip(bounds) {
                let control = window(halo, f64::INFINITY, 2);
                let result = windowed(&panels, &medium, hertz, control).unwrap();
                check_symmetric(&result);
                assert!(!result.dropped.is_empty() || halo > 3.5);
                let [_, y, g, c] = errors(&result, &reference);
                println!(
                    "{name}, {hertz:e} Hz (sigma/(omega eps) {ratio:.3}), halo {halo} um: \
                     Y {y:.2e}, G {g:.2e}, C {c:.2e}, {} panels, {} dropped",
                    result.largest_window,
                    result.dropped.len()
                );
                assert!(y <= bound && y <= last, "{name} {hertz} {halo}: {y:e}");
                last = y;
            }
        }
    }
}

#[test]
fn conductivity_and_frequency_act_through_their_ratio() {
    // The quasi-static field depends on σ/(ω ε) alone: ten times both gives
    // the same C_eff and ten times G, windowed as dense.
    let layout = bus(5, 4);
    let solve = |sigma: f64, hertz: f64| {
        let stack = stackup(sigma, 4.0, 0.0);
        let panels = panels(&layout, &stack);
        let medium = medium(&stack, Backside::Ground);
        windowed(&panels, &medium, hertz, window(1.5, f64::INFINITY, 1)).unwrap()
    };
    let (a, b) = (
        solve(SIGMA, FREQUENCY),
        solve(10.0 * SIGMA, 10.0 * FREQUENCY),
    );
    let (a, b) = (a.admittance, b.admittance);
    for i in 0..5 {
        for j in 0..5 {
            let c = (a.capacitance[i][j] - b.capacitance[i][j]).abs();
            assert!(c <= 1e-9 * a.capacitance[i][i]);
            let g = (10.0 * a.conductance[i][j] - b.conductance[i][j]).abs();
            assert!(g <= 1e-9 * b.conductance[i][i]);
        }
    }
}

#[test]
fn a_cut_floating_square_is_named() {
    let stack = stackup(SIGMA, 4.0, 0.0);
    let panels = panels(&filled(), &stack);
    let medium = medium(&stack, Backside::Ground);
    let result = windowed(&panels, &medium, FREQUENCY, window(0.75, 2.0, 1)).unwrap();
    check_symmetric(&result);
    assert!(!result.complete);
    assert_eq!(result.cut_floating.len(), 4, "{:?}", result.cut_floating);
    assert_eq!(result.admittance.conductors, ["n0000", "n0001"]);

    // The extraction reports the same names in the same order, twice.
    let mut asked = options(Some(FREQUENCY));
    asked.windowed = true;
    asked.windows = window(0.75, 2.0, 1);
    let summary = run(&filled(), &stack, &asked).unwrap().summary;
    let Solve::Windowed(windows) = &summary.solve else {
        panic!("windowed")
    };
    assert_eq!(windows.cut_floating, result.cut_floating);
    assert_eq!(summary.floating.cut, result.cut_floating);
    assert_eq!(summary.floating.conductors, 4);
    assert_eq!(summary.panels, panels.panels.len());
    assert!(summary
        .nets
        .iter()
        .all(|net| net.substrate_conductance.is_some()));
}

#[test]
fn every_thread_count_gives_the_same_files() {
    let stack = stackup(SIGMA, 4.0, 0.0);
    let extraction = |threads: usize| {
        let mut asked = options(Some(FREQUENCY));
        asked.windowed = true;
        asked.windows = window(1.5, 2.0, threads);
        let found = run(&bus(5, 4), &stack, &asked).unwrap();
        (found.spice("dut").unwrap(), found.json().unwrap())
    };
    let one = extraction(1);
    for threads in [2, 8] {
        assert_eq!(extraction(threads), one, "{threads} threads");
    }
}

#[test]
fn no_conduction_is_the_lossless_windowed_solve() {
    let layout = bus(5, 4);
    let control = window(1.5, f64::INFINITY, 1);
    for (sigma, hertz) in [(SIGMA, 0.0), (0.0, FREQUENCY)] {
        let stack = stackup(sigma, 4.0, 0.0);
        let panels = panels(&layout, &stack);
        let medium = medium(&stack, Backside::Ground);
        let found = windowed(&panels, &medium, hertz, control).unwrap();
        let lossless =
            solve_windowed_stratified(&panels, &medium, &control, &SolveControl::default())
                .unwrap();
        assert_eq!(found.admittance.capacitance, lossless.matrix);
        assert!(found
            .admittance
            .conductance
            .iter()
            .flatten()
            .all(|&g| g == 0.0));
        assert_eq!(found.dropped, lossless.dropped);
        assert_eq!(found.capacitance_asymmetry, lossless.asymmetry);
        assert_eq!(found.conductance_asymmetry, None);
    }
}

#[test]
fn what_is_not_passive_or_too_large_is_refused() {
    let stack = stackup(SIGMA, 4.0, 0.0);
    let panels_of = panels(&bus(3, 4), &stack);
    let medium_of = medium(&stack, Backside::Ground);
    let control = window(1.5, f64::INFINITY, 1);
    for hertz in [-1.0, f64::NAN, f64::INFINITY] {
        let error = windowed(&panels_of, &medium_of, hertz, control).unwrap_err();
        assert!(matches!(
            error,
            WindowError::Solve {
                error: SolveError::InvalidFrequency(_),
                ..
            }
        ));
    }

    // Raised off the silicon, G couples every wire to every other with one
    // sign, and a short halo leaves no positive semidefinite matrix of it.
    let raised = stackup(SIGMA, 4.0, 0.5);
    let panels_of = panels(&bus(9, 4), &raised);
    let medium_of = medium(&raised, OPEN);
    let control = window(1.5, f64::INFINITY, 2);
    let error = windowed(&panels_of, &medium_of, 1e9, control).unwrap_err();
    assert!(
        matches!(
            error,
            WindowError::NotPassive {
                conductance: true,
                value
            } if value < 0.0
        ),
        "{error}"
    );
    // And a branch below zero is refused by the join, as the dense one does.
    let mut asked = options(Some(FREQUENCY));
    asked.windowed = true;
    let error = run(&bus(3, 4), &stackup(SIGMA, 4.0, 0.8), &asked).unwrap_err();
    assert!(
        matches!(
            error,
            Error::Join(pex::rc::Error::NegativeConductanceShare { .. })
        ),
        "{error}"
    );

    // A window above the limit of one complex solve is refused by name,
    // before any window is solved.
    let layout = bus(340, 4);
    let mut asked = options(Some(FREQUENCY));
    asked.windows = window(f64::INFINITY, f64::INFINITY, 1);
    let error = run(&layout, &stack, &asked).unwrap_err();
    assert!(
        matches!(
            &error,
            Error::WindowTooLarge { conductor, panels, limit: 5792 }
                if conductor == "n0000" && *panels > 5792
        ),
        "{error}"
    );
}

/// Self conductance and capacitance of a net: every branch at its nodes.
fn totals(extraction: &Extraction, net: &str) -> [f64; 2] {
    let of = |node: &str| {
        node.strip_prefix(net)
            .is_some_and(|rest| rest.starts_with(':'))
            || node.starts_with(&net.replacen('n', "p", 1))
    };
    let mut found = [0.0; 2];
    for e in extraction.network.elements() {
        let b_is = e.b.as_deref().is_some_and(of);
        if of(&e.a) != b_is {
            let part = usize::from(matches!(e.kind, Kind::Capacitance(_)));
            found[part] += e.kind.value();
        }
    }
    found
}

#[test]
#[ignore = "minutes: run with --release -- --ignored --nocapture"]
fn a_layout_above_the_complex_limit_is_extracted_end_to_end() {
    let stack = stackup(SIGMA, 4.0, 0.0);
    let layout = bus(340, 4);
    let mut asked = options(Some(FREQUENCY));
    asked.windows = window(3.5, f64::INFINITY, 4);
    let started = Instant::now();
    let found = run(&layout, &stack, &asked).unwrap();
    let elapsed = started.elapsed();
    let summary = &found.summary;
    assert!(summary.panels > 5792, "{}", summary.panels);
    let Solve::Windowed(windows) = &summary.solve else {
        panic!("{:?}", summary.solve);
    };
    println!(
        "{} panels, {} nets, {} windows of at most {}, {} elements, {:.1} s",
        summary.panels,
        summary.net_count,
        windows.windows,
        windows.largest_window,
        found.network.elements().len(),
        elapsed.as_secs_f64()
    );
    // The middle of the bus against the middle of nine wires, dense. The
    // conductor matrix, since the dense *network* of nine is refused: the
    // branch between its two end wires is negative, a pair this halo drops.
    let nine = bus(9, 4);
    let refused = run(&nine, &stack, &options(Some(FREQUENCY))).unwrap_err();
    assert!(
        matches!(
            refused,
            Error::Join(pex::rc::Error::NegativeConductanceShare { .. })
        ),
        "{refused}"
    );
    let reference = dense(
        &panels(&nine, &stack),
        &medium(&stack, Backside::Ground),
        FREQUENCY,
    );
    assert_eq!(reference.conductors[4], "n0004");
    let a = totals(&found, "n0170");
    let b = [reference.conductance[4][4], reference.capacitance[4][4]];
    for (name, a, b) in [("G", a[0], b[0]), ("C", a[1], b[1])] {
        let error = (a - b).abs() / b;
        println!("self {name} of the middle net: {error:.2e} from nine wires dense");
        assert!(error < 2e-2, "{name}: {a:e} {b:e}");
    }
}
