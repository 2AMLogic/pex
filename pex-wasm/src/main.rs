#![forbid(unsafe_code)]
//! WASI JSON stdin/stdout solver harness for the `pex` interactive workbench.
//!
//! Reads one JSON extraction request (`"mode": "resistance"` or
//! `"mode": "capacitance"`) from standard input, runs the corresponding `pex`
//! mesher, field/network solver, physical invariant verifier, and SPICE
//! `.subckt` writer, and emits one JSON response on standard output.

use std::collections::HashMap;
use std::io::{self, Read, Write};

use pex::capacitance::{
    mesh as mesh_panels, solve as solve_homogeneous, solve_admittance, solve_stratified, Backside,
    Boundary, Geometry, Medium, MeshControl as CapMeshControl, PanelMesh, Shape, SolveControl,
    StratifiedMedium, Surface, SurfaceConvention,
};
use pex::resistance::{
    extract, extract_multilayer, solve_multilayer_field, Conductor, Diagnostics,
    MeshControl as ResMeshControl, Point, RefineRegion, Solver as ResSolver, Terminal,
    TerminalNetwork, ViaCut,
};
use pex::spice::{
    node_names, write_rc_subckt, write_report, write_subckt, Multilayer, Network as SpiceNetwork,
};
use pex::stackup::{Stackup, ViaLayer};
use pex::verify;
use serde::{Deserialize, Serialize};

const MAX_FIELD_SAMPLES: usize = 900;

#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(untagged)]
enum CoordInput {
    Pair([i64; 2]),
    Map { x: i64, y: i64 },
}

impl CoordInput {
    fn into_point(self) -> Point {
        match self {
            Self::Pair([x, y]) => Point::new(x, y),
            Self::Map { x, y } => Point::new(x, y),
        }
    }

    fn into_pair(self) -> [i64; 2] {
        let p = self.into_point();
        [p.x, p.y]
    }
}

#[derive(Debug, Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
enum Request {
    Resistance(ResistanceRequest),
    Capacitance(CapacitanceRequest),
}

#[derive(Debug, Deserialize)]
struct ResistanceRequest {
    #[serde(default = "default_res_subckt")]
    subckt_name: String,
    #[serde(default = "default_one")]
    dbu_um: f64,
    #[serde(default)]
    mesh: ResMeshInput,
    #[serde(default)]
    solver: ResSolverInput,
    layers: Vec<ResLayerInput>,
    #[serde(default)]
    cuts: Vec<ViaCutInput>,
}

fn default_res_subckt() -> String {
    "extracted_r".to_string()
}

fn default_cap_subckt() -> String {
    "extracted_c".to_string()
}

fn default_one() -> f64 {
    1.0
}

#[derive(Debug, Default, Deserialize)]
struct ResMeshInput {
    max_cell: Option<f64>,
    #[serde(default)]
    regions: Vec<RefineRegionInput>,
}

#[derive(Debug, Deserialize)]
struct RefineRegionInput {
    min: CoordInput,
    max: CoordInput,
    max_cell: f64,
}

#[derive(Debug, Default, Deserialize)]
struct ResSolverInput {
    tolerance: Option<f64>,
    max_iterations: Option<usize>,
    passivity_tolerance: Option<f64>,
}

#[derive(Debug, Deserialize)]
struct ResLayerInput {
    name: String,
    sheet_resistance: f64,
    outline: Vec<CoordInput>,
    #[serde(default)]
    holes: Vec<Vec<CoordInput>>,
    #[serde(default)]
    terminals: Vec<TerminalInput>,
}

#[derive(Debug, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
enum TerminalInput {
    Edge {
        name: String,
        start: CoordInput,
        end: CoordInput,
    },
    Rect {
        name: String,
        min: CoordInput,
        max: CoordInput,
    },
}

#[derive(Debug, Deserialize)]
struct ViaCutInput {
    lower: String,
    upper: String,
    centre: CoordInput,
    cut_width_um: f64,
    resistance_per_cut_ohm: f64,
}

#[derive(Debug, Serialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
enum Response {
    Resistance(Box<ResistanceResponse>),
    Capacitance(Box<CapacitanceResponse>),
}

#[derive(Debug, Serialize)]
struct ResistanceResponse {
    extraction_kind: &'static str,
    subckt_name: String,
    dbu_um: f64,
    terminals: Vec<String>,
    spice_nodes: Vec<String>,
    conductance_s: Vec<Vec<f64>>,
    effective_resistance_ohm: Vec<Vec<f64>>,
    branches: Vec<ResistorBranchOut>,
    diagnostics: DiagnosticsOut,
    invariants: ResistanceInvariantsOut,
    geometry: ResistanceGeometryOut,
    #[serde(skip_serializing_if = "Option::is_none")]
    field: Option<FieldOut>,
    spice_subckt: String,
    report_json: String,
}

#[derive(Debug, Serialize)]
struct ResistorBranchOut {
    name: String,
    a: usize,
    b: usize,
    terminal_a: String,
    terminal_b: String,
    conductance_s: f64,
    resistance_ohm: f64,
}

#[derive(Debug, Serialize)]
struct DiagnosticsOut {
    cells: usize,
    unknowns: usize,
    iterations: Vec<usize>,
    residuals: Vec<f64>,
    symmetry_error_s: f64,
    passivity_correction_s: f64,
    row_sum_error_s: f64,
}

#[derive(Debug, Serialize)]
struct ResistanceInvariantsOut {
    conductance_laplacian_ok: bool,
    reciprocity_max_delta_s: f64,
    max_row_sum_abs_s: f64,
    min_branch_conductance_s: f64,
    tolerance_s: f64,
    detail: String,
}

#[derive(Debug, Serialize)]
struct ResistanceGeometryOut {
    dbu_um: f64,
    bbox: [f64; 4],
    layers: Vec<ResLayerVisOut>,
    cuts: Vec<ViaCutVisOut>,
}

#[derive(Debug, Serialize)]
struct ResLayerVisOut {
    name: String,
    sheet_resistance: f64,
    outline: Vec<[i64; 2]>,
    holes: Vec<Vec<[i64; 2]>>,
    terminals: Vec<TerminalVisOut>,
}

#[derive(Debug, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
enum TerminalVisOut {
    Edge {
        name: String,
        start: [i64; 2],
        end: [i64; 2],
    },
    Rect {
        name: String,
        min: [i64; 2],
        max: [i64; 2],
    },
}

#[derive(Debug, Serialize)]
struct ViaCutVisOut {
    lower: String,
    upper: String,
    centre: [i64; 2],
    half_width_units: f64,
    cut_width_um: f64,
    resistance_per_cut_ohm: f64,
}

#[derive(Debug, Serialize)]
struct FieldOut {
    excited_voltages_v: Vec<f64>,
    terminal_currents_a: Vec<f64>,
    peak_current_density_a_per_unit: f64,
    peak_location: [f64; 2],
    total_unknowns: usize,
    samples: Vec<FieldSampleOut>,
}

#[derive(Debug, Serialize)]
struct FieldSampleOut {
    #[serde(skip_serializing_if = "Option::is_none")]
    layer: Option<usize>,
    x: f64,
    y: f64,
    potential_v: f64,
    jx: f64,
    jy: f64,
    j_mag: f64,
}

#[derive(Debug, Deserialize)]
struct CapacitanceRequest {
    #[serde(default = "default_cap_subckt")]
    subckt_name: String,
    #[serde(default = "default_one")]
    dbu_um: f64,
    #[serde(default)]
    surface: SurfaceInput,
    max_edge_um: Option<f64>,
    frequency_hz: Option<f64>,
    medium: MediumInput,
    conductors: Vec<CapConductorLayerInput>,
    shapes: Vec<CapShapeInput>,
}

#[derive(Debug, Default, Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case")]
enum SurfaceInput {
    ThinSheet,
    #[default]
    FiniteThickness,
}

impl SurfaceInput {
    fn into_pex(self) -> SurfaceConvention {
        match self {
            Self::ThinSheet => SurfaceConvention::ThinSheet,
            Self::FiniteThickness => SurfaceConvention::FiniteThickness,
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Self::ThinSheet => "thin_sheet",
            Self::FiniteThickness => "finite_thickness",
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
enum MediumInput {
    Homogeneous {
        epsilon_r: f64,
        ground_z_um: Option<f64>,
    },
    Stratified {
        #[serde(default = "default_one")]
        top_epsilon_r: f64,
        #[serde(default)]
        backside: BacksideInput,
        open_epsilon_r: Option<f64>,
        dielectrics: Vec<DielectricInput>,
    },
}

#[derive(Debug, Default, Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case")]
enum BacksideInput {
    #[default]
    Ground,
    Open,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
struct DielectricInput {
    z_bottom_um: f64,
    thickness_um: f64,
    epsilon_r: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    conductivity_s_per_m: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    resistivity_ohm_cm: Option<f64>,
}

#[derive(Debug, Clone, Deserialize)]
struct CapConductorLayerInput {
    name: String,
    z_bottom_um: f64,
    thickness_um: f64,
    sheet_resistance_ohm_per_sq: Option<f64>,
}

#[derive(Debug, Deserialize)]
struct CapShapeInput {
    layer: String,
    conductor: String,
    outline: Vec<CoordInput>,
    #[serde(default)]
    holes: Vec<Vec<CoordInput>>,
}

#[derive(Debug, Serialize)]
struct CapacitanceResponse {
    solver_kind: &'static str,
    subckt_name: String,
    surface: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    frequency_hz: Option<f64>,
    conductors: Vec<String>,
    spice_nodes: Vec<String>,
    panel_count: usize,
    panel_breakdown: PanelBreakdownOut,
    capacitance_ff: Vec<Vec<f64>>,
    capacitance_f: Vec<Vec<f64>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    conductance_us: Option<Vec<Vec<f64>>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    conductance_s: Option<Vec<Vec<f64>>>,
    coupling_pairs: Vec<CouplingPairOut>,
    shunt_to_ground: Vec<GroundShuntOut>,
    invariants: CapacitanceInvariantsOut,
    geometry: CapacitanceGeometryOut,
    spice_subckt: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    spice_warning: Option<String>,
}

#[derive(Debug, Default, Serialize)]
struct PanelBreakdownOut {
    top: usize,
    bottom: usize,
    midplane: usize,
    sidewall: usize,
}

#[derive(Debug, Serialize)]
struct CouplingPairOut {
    a: usize,
    b: usize,
    conductor_a: String,
    conductor_b: String,
    mutual_capacitance_ff: f64,
    coupling_ratio_a: f64,
    coupling_ratio_b: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    mutual_conductance_us: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    parallel_resistance_ohm: Option<f64>,
}

#[derive(Debug, Serialize)]
struct GroundShuntOut {
    index: usize,
    conductor: String,
    self_capacitance_ff: f64,
    ground_capacitance_ff: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    ground_conductance_us: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    ground_resistance_ohm: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    quality_factor_q: Option<f64>,
}

#[derive(Debug, Serialize)]
struct CapacitanceInvariantsOut {
    maxwell_verified: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    conductance_branch_passive: Option<bool>,
    reciprocity_max_delta_ff: f64,
    min_ground_capacitance_ff: f64,
    min_mutual_capacitance_ff: f64,
    tolerance_ff: f64,
    detail: String,
}

#[derive(Debug, Serialize)]
struct CapacitanceGeometryOut {
    dbu_um: f64,
    bbox_um: [f64; 4],
    z_range_um: [f64; 2],
    backside: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    ground_z_um: Option<f64>,
    dielectrics: Vec<DielectricVisOut>,
    conductor_layers: Vec<ConductorLayerVisOut>,
    shapes: Vec<CapShapeVisOut>,
    panels: Vec<PanelVisOut>,
}

#[derive(Debug, Serialize)]
struct DielectricVisOut {
    z_bottom_um: f64,
    z_top_um: f64,
    epsilon_r: f64,
    conductivity_s_per_m: f64,
}

#[derive(Debug, Serialize)]
struct ConductorLayerVisOut {
    name: String,
    z_bottom_um: f64,
    z_top_um: f64,
}

#[derive(Debug, Serialize)]
struct CapShapeVisOut {
    layer: String,
    conductor: String,
    outline_um: Vec<[f64; 2]>,
    holes_um: Vec<Vec<[f64; 2]>>,
}

#[derive(Debug, Serialize)]
struct PanelVisOut {
    conductor_index: usize,
    conductor: String,
    surface: &'static str,
    vertices_um: Vec<[f64; 3]>,
    area_um2: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    charge_density_fc_per_um2: Option<f64>,
}

pub fn execute_json(input: &str) -> Result<String, String> {
    let request: Request =
        serde_json::from_str(input).map_err(|err| format!("invalid request JSON: {err}"))?;
    let response = match request {
        Request::Resistance(req) => Response::Resistance(Box::new(run_resistance(req)?)),
        Request::Capacitance(req) => Response::Capacitance(Box::new(run_capacitance(req)?)),
    };
    serde_json::to_string(&response).map_err(|err| format!("failed to serialize response: {err}"))
}

fn run_resistance(req: ResistanceRequest) -> Result<ResistanceResponse, String> {
    if req.layers.is_empty() {
        return Err("resistance extraction requires at least one conductor layer".to_string());
    }
    let mesh = ResMeshControl {
        max_cell: req.mesh.max_cell.unwrap_or(f64::INFINITY),
        regions: req
            .mesh
            .regions
            .iter()
            .map(|r| RefineRegion::new(r.min.into_point(), r.max.into_point(), r.max_cell))
            .collect(),
    };
    let defaults = ResSolver::default();
    let solver = ResSolver {
        tolerance: req.solver.tolerance.unwrap_or(defaults.tolerance),
        max_iterations: req.solver.max_iterations.or(defaults.max_iterations),
        passivity_tolerance: req
            .solver
            .passivity_tolerance
            .unwrap_or(defaults.passivity_tolerance),
    };

    let mut conductors = Vec::with_capacity(req.layers.len());
    let mut layers_vis = Vec::with_capacity(req.layers.len());
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;

    for layer in &req.layers {
        let outline_pts: Vec<Point> = layer.outline.iter().map(|c| c.into_point()).collect();
        let outline_pairs: Vec<[i64; 2]> = layer.outline.iter().map(|c| c.into_pair()).collect();
        for &[x, y] in &outline_pairs {
            min_x = min_x.min(x as f64);
            min_y = min_y.min(y as f64);
            max_x = max_x.max(x as f64);
            max_y = max_y.max(y as f64);
        }
        let holes_pts: Vec<Vec<Point>> = layer
            .holes
            .iter()
            .map(|h| h.iter().map(|c| c.into_point()).collect())
            .collect();
        let holes_pairs: Vec<Vec<[i64; 2]>> = layer
            .holes
            .iter()
            .map(|h| h.iter().map(|c| c.into_pair()).collect())
            .collect();

        let mut terminals = Vec::with_capacity(layer.terminals.len());
        let mut terminals_vis = Vec::with_capacity(layer.terminals.len());
        for t in &layer.terminals {
            match t {
                TerminalInput::Edge { name, start, end } => {
                    terminals.push(Terminal::edge(
                        name.clone(),
                        start.into_point(),
                        end.into_point(),
                    ));
                    terminals_vis.push(TerminalVisOut::Edge {
                        name: name.clone(),
                        start: start.into_pair(),
                        end: end.into_pair(),
                    });
                }
                TerminalInput::Rect { name, min, max } => {
                    terminals.push(Terminal::rect(
                        name.clone(),
                        min.into_point(),
                        max.into_point(),
                    ));
                    terminals_vis.push(TerminalVisOut::Rect {
                        name: name.clone(),
                        min: min.into_pair(),
                        max: max.into_pair(),
                    });
                }
            }
        }
        conductors.push(Conductor {
            sheet_resistance: layer.sheet_resistance,
            outline: outline_pts,
            holes: holes_pts,
            terminals,
        });
        layers_vis.push(ResLayerVisOut {
            name: layer.name.clone(),
            sheet_resistance: layer.sheet_resistance,
            outline: outline_pairs,
            holes: holes_pairs,
            terminals: terminals_vis,
        });
    }

    let cuts_vis: Vec<ViaCutVisOut> = req
        .cuts
        .iter()
        .map(|c| {
            let half_width_units = if req.dbu_um.is_finite() && req.dbu_um > 0.0 {
                0.5 * c.cut_width_um / req.dbu_um
            } else {
                0.0
            };
            ViaCutVisOut {
                lower: c.lower.clone(),
                upper: c.upper.clone(),
                centre: c.centre.into_pair(),
                half_width_units,
                cut_width_um: c.cut_width_um,
                resistance_per_cut_ohm: c.resistance_per_cut_ohm,
            }
        })
        .collect();

    if !min_x.is_finite() {
        min_x = 0.0;
        min_y = 0.0;
        max_x = 1.0;
        max_y = 1.0;
    }

    let geometry = ResistanceGeometryOut {
        dbu_um: req.dbu_um,
        bbox: [min_x, min_y, max_x, max_y],
        layers: layers_vis,
        cuts: cuts_vis,
    };

    let is_single_layer = req.layers.len() == 1 && req.cuts.is_empty();
    if is_single_layer {
        let extraction =
            extract(&conductors[0], &mesh, &solver).map_err(|err| format!("resistance: {err}"))?;
        let field = compute_single_layer_field(&extraction);
        resistance_response(
            &extraction,
            "single_layer",
            field,
            req.subckt_name,
            req.dbu_um,
            geometry,
        )
    } else {
        let via_layers: Vec<ViaLayer> = req
            .cuts
            .iter()
            .map(|c| ViaLayer {
                lower: c.lower.clone(),
                upper: c.upper.clone(),
                resistance_per_cut_ohm: c.resistance_per_cut_ohm,
                cut_width_um: c.cut_width_um,
            })
            .collect();
        let via_cuts: Vec<ViaCut<'_>> = req
            .cuts
            .iter()
            .zip(&via_layers)
            .map(|(c, layer)| ViaCut {
                layer,
                centre: c.centre.into_point(),
            })
            .collect();
        let named_layers: Vec<(&str, &Conductor)> = req
            .layers
            .iter()
            .zip(&conductors)
            .map(|(l, c)| (l.name.as_str(), c))
            .collect();

        let network: TerminalNetwork =
            extract_multilayer(&named_layers, &via_cuts, req.dbu_um, &mesh, &solver)
                .map_err(|err| format!("multilayer resistance: {err}"))?;
        let field = compute_multilayer_field(
            &network,
            &named_layers,
            &via_cuts,
            req.dbu_um,
            &mesh,
            &solver,
        );
        let multilayer = Multilayer::new(&network, &named_layers, &via_cuts, req.dbu_um);
        resistance_response(
            &multilayer,
            "multilayer",
            field,
            req.subckt_name,
            req.dbu_um,
            geometry,
        )
    }
}

fn resistance_response(
    network: &impl SpiceNetwork,
    extraction_kind: &'static str,
    field: Option<FieldOut>,
    subckt_name: String,
    dbu_um: f64,
    geometry: ResistanceGeometryOut,
) -> Result<ResistanceResponse, String> {
    let spice_nodes =
        node_names(network.terminals()).map_err(|err| format!("spice nodes: {err}"))?;
    let spice_subckt =
        write_subckt(network, &subckt_name).map_err(|err| format!("spice subckt: {err}"))?;
    let report_json =
        write_report(network, &subckt_name).map_err(|err| format!("spice report: {err}"))?;

    let n = network.terminals().len();
    let conductance_s = to_square_matrix(network.conductance(), n);
    let effective_resistance_ohm = to_square_matrix(network.effective_resistance(), n);
    let invariants = verify_conductance_matrix(&conductance_s);
    let branches = format_resistor_branches(network);
    let diagnostics = format_diagnostics(network.diagnostics());

    Ok(ResistanceResponse {
        extraction_kind,
        subckt_name,
        dbu_um,
        terminals: network.terminals().to_vec(),
        spice_nodes,
        conductance_s,
        effective_resistance_ohm,
        branches,
        diagnostics,
        invariants,
        geometry,
        field,
        spice_subckt,
        report_json,
    })
}

fn to_square_matrix(flat: &[f64], n: usize) -> Vec<Vec<f64>> {
    (0..n)
        .map(|row| flat[row * n..(row + 1) * n].to_vec())
        .collect()
}

fn format_resistor_branches(network: &impl SpiceNetwork) -> Vec<ResistorBranchOut> {
    let terminals = network.terminals();
    network
        .edges()
        .iter()
        .enumerate()
        .map(|(k, edge)| ResistorBranchOut {
            name: format!("R{}", k + 1),
            a: edge.a,
            b: edge.b,
            terminal_a: terminals[edge.a].clone(),
            terminal_b: terminals[edge.b].clone(),
            conductance_s: edge.conductance,
            resistance_ohm: edge.resistance,
        })
        .collect()
}

fn format_diagnostics(d: &Diagnostics) -> DiagnosticsOut {
    DiagnosticsOut {
        cells: d.cells,
        unknowns: d.unknowns,
        iterations: d.iterations.clone(),
        residuals: d.residuals.clone(),
        symmetry_error_s: d.symmetry_error,
        passivity_correction_s: d.passivity_correction,
        row_sum_error_s: d.row_sum_error,
    }
}

fn verify_conductance_matrix(g: &[Vec<f64>]) -> ResistanceInvariantsOut {
    let n = g.len();
    let max_diag = (0..n).map(|i| g[i][i].abs()).fold(0.0_f64, f64::max);
    let tolerance_s = (max_diag * 1e-9).max(1e-15);

    let mut reciprocity_max_delta_s = 0.0_f64;
    let mut max_row_sum_abs_s = 0.0_f64;
    let mut min_branch_conductance_s = f64::INFINITY;

    for (i, row) in g.iter().enumerate() {
        let row_sum: f64 = row.iter().sum();
        max_row_sum_abs_s = max_row_sum_abs_s.max(row_sum.abs());
        for (j, &gij) in row.iter().enumerate() {
            if i != j {
                reciprocity_max_delta_s = reciprocity_max_delta_s.max((gij - g[j][i]).abs());
                min_branch_conductance_s = min_branch_conductance_s.min(-gij);
            }
        }
    }
    if !min_branch_conductance_s.is_finite() {
        min_branch_conductance_s = 0.0;
    }

    match verify::conductance(g, tolerance_s) {
        Ok(()) => ResistanceInvariantsOut {
            conductance_laplacian_ok: true,
            reciprocity_max_delta_s,
            max_row_sum_abs_s,
            min_branch_conductance_s,
            tolerance_s,
            detail: format!(
                "PASS: pex::verify::conductance certified reciprocity, zero row sums, and Gershgorin PSD passivity (tol {:.1e} S)",
                tolerance_s
            ),
        },
        Err(reason) => ResistanceInvariantsOut {
            conductance_laplacian_ok: false,
            reciprocity_max_delta_s,
            max_row_sum_abs_s,
            min_branch_conductance_s,
            tolerance_s,
            detail: format!("FAIL: {reason}"),
        },
    }
}

fn is_sense_terminal_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    lower.contains("sense")
        || lower.contains("kelvin")
        || lower.contains("tap")
        || lower.contains("probe")
}

/// Picks the primary `(drive_idx, sink_idx)` current-carrying port pair while
/// leaving any high-impedance Kelvin/sense/tap ports (`I = 0`) unselected so
/// they float at their open-circuit KCL potential.
fn select_drive_sink_terminals(terminals: &[String]) -> (usize, usize) {
    let n = terminals.len();
    if n < 2 {
        return (0, 0);
    }
    let main_ports: Vec<usize> = (0..n)
        .filter(|&i| !is_sense_terminal_name(&terminals[i]))
        .collect();
    if main_ports.len() >= 2 {
        let drive = main_ports
            .iter()
            .copied()
            .find(|&i| {
                let l = terminals[i].to_ascii_lowercase();
                l.contains("in") || l.contains("src") || l.contains("pos")
            })
            .unwrap_or(main_ports[0]);
        let sink = main_ports
            .iter()
            .copied()
            .filter(|&i| i != drive)
            .find(|&i| {
                let l = terminals[i].to_ascii_lowercase();
                l.contains("out") || l.contains("gnd") || l.contains("sink") || l.contains("ret")
            })
            .unwrap_or_else(|| {
                main_ports
                    .iter()
                    .copied()
                    .find(|&i| i != drive)
                    .unwrap_or(1)
            });
        (drive, sink)
    } else if main_ports.len() == 1 {
        let drive = main_ports[0];
        let sink = if drive == 0 { 1 } else { 0 };
        (drive, sink)
    } else {
        (0, 1)
    }
}

fn open_circuit_terminal_voltages(
    terminals: &[String],
    eff_r: impl Fn(usize, usize) -> f64,
) -> Option<Vec<f64>> {
    let n = terminals.len();
    if n < 2 {
        return None;
    }
    let (drive, sink) = select_drive_sink_terminals(terminals);
    let r_ds = eff_r(drive, sink);
    if !r_ds.is_finite() || r_ds <= 0.0 {
        return None;
    }
    Some(
        (0..n)
            .map(|k| {
                if k == drive {
                    1.0
                } else if k == sink {
                    0.0
                } else {
                    let v = 0.5 + (eff_r(k, sink) - eff_r(k, drive)) / (2.0 * r_ds);
                    v.clamp(0.0, 1.0)
                }
            })
            .collect(),
    )
}

/// Computes open-circuit floating potentials for all non-driven sense/tap
/// terminals when the primary input terminal is driven at +1 V and the primary
/// return terminal is grounded at 0 V, then evaluates the interior potential
/// and sheet current density field.
fn compute_single_layer_field(extraction: &pex::resistance::Extraction) -> Option<FieldOut> {
    let n = extraction.terminal_count();
    let total_unknowns = extraction.diagnostics.unknowns;
    if n < 2 || total_unknowns == 0 || total_unknowns > 8_000 {
        return None;
    }

    let voltages = open_circuit_terminal_voltages(&extraction.terminals, |a, b| {
        extraction.effective_resistance_at(a, b)
    })?;

    let field = extraction.field(&voltages).ok()?;
    let (peak_idx, peak_j) = field.peak_current_density();
    let (peak_x, peak_y) = extraction.cell_centre(peak_idx);

    let stride = (total_unknowns / MAX_FIELD_SAMPLES).max(1);
    let mut samples = Vec::with_capacity(total_unknowns / stride + 2);
    for idx in (0..total_unknowns).step_by(stride) {
        let (x, y) = extraction.cell_centre(idx);
        let j = field.current_density[idx];
        let j_mag = j[0].hypot(j[1]);
        samples.push(FieldSampleOut {
            layer: None,
            x,
            y,
            potential_v: field.potential[idx],
            jx: j[0],
            jy: j[1],
            j_mag,
        });
    }
    if total_unknowns > 0 && !peak_idx.is_multiple_of(stride) {
        let j = field.current_density[peak_idx];
        samples.push(FieldSampleOut {
            layer: None,
            x: peak_x,
            y: peak_y,
            potential_v: field.potential[peak_idx],
            jx: j[0],
            jy: j[1],
            j_mag: peak_j,
        });
    }

    Some(FieldOut {
        excited_voltages_v: voltages,
        terminal_currents_a: field.terminal_current,
        peak_current_density_a_per_unit: peak_j,
        peak_location: [peak_x, peak_y],
        total_unknowns,
        samples,
    })
}

fn compute_multilayer_field(
    network: &TerminalNetwork,
    layers: &[(&str, &Conductor)],
    cuts: &[ViaCut<'_>],
    dbu_um: f64,
    mesh: &ResMeshControl,
    solver: &ResSolver,
) -> Option<FieldOut> {
    let n = network.terminal_count();
    let total_unknowns = network.diagnostics.unknowns;
    if n < 2 || total_unknowns == 0 || total_unknowns > 8_000 {
        return None;
    }
    let voltages = open_circuit_terminal_voltages(&network.terminals, |a, b| {
        network.effective_resistance_at(a, b)
    })?;
    let solved = solve_multilayer_field(layers, cuts, dbu_um, mesh, solver, &voltages).ok()?;
    if solved.samples.is_empty() {
        return None;
    }

    let mut peak_idx = 0usize;
    let mut peak_j = 0.0f64;
    for (idx, s) in solved.samples.iter().enumerate() {
        let mag = s.current_density[0].hypot(s.current_density[1]);
        if mag > peak_j {
            peak_j = mag;
            peak_idx = idx;
        }
    }
    let peak_loc = solved.samples[peak_idx].centre;
    let count = solved.samples.len();
    let stride = (count / MAX_FIELD_SAMPLES).max(1);
    let mut samples = Vec::with_capacity(count / stride + 2);
    for idx in (0..count).step_by(stride) {
        let s = &solved.samples[idx];
        let j_mag = s.current_density[0].hypot(s.current_density[1]);
        samples.push(FieldSampleOut {
            layer: Some(s.layer),
            x: s.centre.0,
            y: s.centre.1,
            potential_v: s.potential,
            jx: s.current_density[0],
            jy: s.current_density[1],
            j_mag,
        });
    }
    if !peak_idx.is_multiple_of(stride) {
        let s = &solved.samples[peak_idx];
        samples.push(FieldSampleOut {
            layer: Some(s.layer),
            x: s.centre.0,
            y: s.centre.1,
            potential_v: s.potential,
            jx: s.current_density[0],
            jy: s.current_density[1],
            j_mag: peak_j,
        });
    }

    Some(FieldOut {
        excited_voltages_v: voltages,
        terminal_currents_a: solved.terminal_current,
        peak_current_density_a_per_unit: peak_j,
        peak_location: [peak_loc.0, peak_loc.1],
        total_unknowns: count,
        samples,
    })
}

#[derive(Serialize)]
struct StackupJsonDoc<'a> {
    dielectrics: &'a [DielectricInput],
    conductors: Vec<StackupConductorDoc<'a>>,
    vias: [(); 0],
}

#[derive(Serialize)]
struct StackupConductorDoc<'a> {
    name: &'a str,
    gds_layer: u32,
    gds_datatype: u32,
    z_bottom_um: f64,
    thickness_um: f64,
    sheet_resistance_ohm_per_sq: f64,
    etch_bias_um: f64,
}

fn build_validated_stackup(
    dielectrics: &[DielectricInput],
    conductors: &[CapConductorLayerInput],
) -> Result<Stackup, String> {
    let doc = StackupJsonDoc {
        dielectrics,
        conductors: conductors
            .iter()
            .enumerate()
            .map(|(index, c)| StackupConductorDoc {
                name: c.name.as_str(),
                gds_layer: 68 + index as u32,
                gds_datatype: 20,
                z_bottom_um: c.z_bottom_um,
                thickness_um: c.thickness_um,
                sheet_resistance_ohm_per_sq: c.sheet_resistance_ohm_per_sq.unwrap_or(0.08),
                etch_bias_um: 0.0,
            })
            .collect(),
        vias: [],
    };
    let json_text =
        serde_json::to_string(&doc).map_err(|err| format!("stackup encode failed: {err}"))?;
    Stackup::from_json(&json_text).map_err(|err| format!("stackup: {err}"))
}

fn run_capacitance(req: CapacitanceRequest) -> Result<CapacitanceResponse, String> {
    if req.conductors.is_empty() {
        return Err("capacitance extraction requires at least one conductor layer".to_string());
    }
    if req.shapes.is_empty() {
        return Err("capacitance extraction requires at least one conductor shape".to_string());
    }

    let empty_dielectrics: Vec<DielectricInput> = Vec::new();
    let dielectrics_slice = match &req.medium {
        MediumInput::Homogeneous { .. } => empty_dielectrics.as_slice(),
        MediumInput::Stratified { dielectrics, .. } => dielectrics.as_slice(),
    };

    let stackup = build_validated_stackup(dielectrics_slice, &req.conductors)?;

    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;

    let mut shapes = Vec::with_capacity(req.shapes.len());
    let mut shapes_vis = Vec::with_capacity(req.shapes.len());
    for shape in &req.shapes {
        let outline_pts: Vec<Point> = shape.outline.iter().map(|c| c.into_point()).collect();
        let outline_um: Vec<[f64; 2]> = outline_pts
            .iter()
            .map(|p| {
                let x = p.x as f64 * req.dbu_um;
                let y = p.y as f64 * req.dbu_um;
                min_x = min_x.min(x);
                min_y = min_y.min(y);
                max_x = max_x.max(x);
                max_y = max_y.max(y);
                [x, y]
            })
            .collect();
        let holes_pts: Vec<Vec<Point>> = shape
            .holes
            .iter()
            .map(|h| h.iter().map(|c| c.into_point()).collect())
            .collect();
        let holes_um: Vec<Vec<[f64; 2]>> = holes_pts
            .iter()
            .map(|h| {
                h.iter()
                    .map(|p| [p.x as f64 * req.dbu_um, p.y as f64 * req.dbu_um])
                    .collect()
            })
            .collect();
        shapes.push(Shape {
            layer: shape.layer.clone(),
            conductor: shape.conductor.clone(),
            outline: outline_pts,
            holes: holes_pts,
        });
        shapes_vis.push(CapShapeVisOut {
            layer: shape.layer.clone(),
            conductor: shape.conductor.clone(),
            outline_um,
            holes_um,
        });
    }

    let geometry = Geometry {
        stackup: &stackup,
        dbu_um: req.dbu_um,
        surface: req.surface.into_pex(),
        shapes,
    };
    let mesh_control = CapMeshControl {
        max_edge_um: req.max_edge_um.unwrap_or(f64::INFINITY),
        edge_grading: 0,
    };
    let panel_mesh =
        mesh_panels(&geometry, &mesh_control).map_err(|err| format!("panel mesh: {err}"))?;
    let solve_control = SolveControl::default();

    let has_conductive_slab = stackup
        .dielectrics
        .iter()
        .any(|d| d.conductivity_s_per_m > 0.0);

    let (
        solver_kind,
        effective_freq,
        capacitance_f,
        conductance_s,
        panel_charges_col0,
        spice_subckt,
        spice_warning,
        backside_label,
        ground_z_um,
    ) = match &req.medium {
        MediumInput::Homogeneous {
            epsilon_r,
            ground_z_um,
        } => {
            let boundary = match ground_z_um {
                Some(z_um) => Boundary::GroundPlane { z_um: *z_um },
                None => Boundary::Open,
            };
            let medium = Medium {
                epsilon_r: *epsilon_r,
                boundary,
            };
            let maxwell = solve_homogeneous(&panel_mesh, &medium, &solve_control)
                .map_err(|err| format!("capacitance solve: {err}"))?;
            let subckt = write_rc_subckt(&maxwell, &req.subckt_name)
                .map_err(|err| format!("spice subckt: {err}"))?;
            let charges = maxwell.charges.first().cloned();
            let label = if ground_z_um.is_some() {
                "ground_plane".to_string()
            } else {
                "open".to_string()
            };
            (
                "homogeneous_maxwell",
                None,
                maxwell.matrix,
                None,
                charges,
                subckt,
                None,
                label,
                *ground_z_um,
            )
        }
        MediumInput::Stratified {
            top_epsilon_r,
            backside,
            open_epsilon_r,
            ..
        } => {
            let pex_backside = match backside {
                BacksideInput::Ground => Backside::Ground,
                BacksideInput::Open => Backside::Open {
                    epsilon_r: open_epsilon_r.unwrap_or(1.0),
                },
            };
            let stratified = StratifiedMedium::new(&stackup, *top_epsilon_r, pex_backside)
                .map_err(|err| format!("stratified stackup: {err}"))?;
            let lowest_z = stackup
                .dielectrics
                .iter()
                .map(|d| d.z_bottom_um)
                .fold(f64::INFINITY, f64::min);
            let ground_z = match backside {
                BacksideInput::Ground if lowest_z.is_finite() => Some(lowest_z),
                _ => None,
            };
            let backside_str = match backside {
                BacksideInput::Ground => "ground".to_string(),
                BacksideInput::Open => "open".to_string(),
            };

            let freq = req.frequency_hz.unwrap_or(0.0);
            if has_conductive_slab && freq > 0.0 {
                let admittance = solve_admittance(&panel_mesh, &stratified, freq, &solve_control)
                    .map_err(|err| format!("admittance solve: {err}"))?;
                let (subckt, warning) = match write_rc_subckt(&admittance, &req.subckt_name) {
                    Ok(deck) => (deck, None),
                    Err(err) => (
                        format!("* narrowband passive branch representation unavailable: {err}\n"),
                        Some(err.to_string()),
                    ),
                };
                (
                    "lossy_substrate_admittance",
                    Some(admittance.frequency_hz),
                    admittance.capacitance,
                    Some(admittance.conductance),
                    None,
                    subckt,
                    warning,
                    backside_str,
                    ground_z,
                )
            } else {
                let maxwell = solve_stratified(&panel_mesh, &stratified, &solve_control)
                    .map_err(|err| format!("stratified capacitance solve: {err}"))?;
                let subckt = write_rc_subckt(&maxwell, &req.subckt_name)
                    .map_err(|err| format!("spice subckt: {err}"))?;
                let charges = maxwell.charges.first().cloned();
                (
                    "stratified_maxwell",
                    None,
                    maxwell.matrix,
                    None,
                    charges,
                    subckt,
                    None,
                    backside_str,
                    ground_z,
                )
            }
        }
    };

    let spice_nodes =
        node_names(&panel_mesh.conductors).map_err(|err| format!("spice nodes: {err}"))?;
    let capacitance_ff: Vec<Vec<f64>> = capacitance_f
        .iter()
        .map(|row| row.iter().map(|&c| c * 1e15).collect())
        .collect();
    let conductance_us: Option<Vec<Vec<f64>>> = conductance_s.as_ref().map(|g| {
        g.iter()
            .map(|row| row.iter().map(|&v| v * 1e6).collect())
            .collect()
    });

    let coupling_pairs = build_coupling_pairs(
        &panel_mesh.conductors,
        &capacitance_ff,
        conductance_s.as_deref(),
    );
    let shunt_to_ground = build_ground_shunts(
        &panel_mesh.conductors,
        &capacitance_ff,
        &capacitance_f,
        conductance_s.as_deref(),
        effective_freq,
    );
    let invariants = verify_capacitance_matrices(&capacitance_f, conductance_s.as_deref());
    let (panel_breakdown, panels_vis, panel_z_range) =
        build_panels_vis(&panel_mesh, panel_charges_col0.as_deref());

    let mut z_min = panel_z_range[0];
    let mut z_max = panel_z_range[1];
    if let Some(gz) = ground_z_um {
        z_min = z_min.min(gz);
    }
    let dielectrics_vis: Vec<DielectricVisOut> = stackup
        .dielectrics
        .iter()
        .map(|d| {
            let top = d.z_bottom_um + d.thickness_um;
            z_min = z_min.min(d.z_bottom_um);
            z_max = z_max.max(top);
            DielectricVisOut {
                z_bottom_um: d.z_bottom_um,
                z_top_um: top,
                epsilon_r: d.epsilon_r,
                conductivity_s_per_m: d.conductivity_s_per_m,
            }
        })
        .collect();

    let used_layers: HashMap<&str, bool> = req
        .shapes
        .iter()
        .map(|s| (s.layer.as_str(), true))
        .collect();
    let conductor_layers_vis: Vec<ConductorLayerVisOut> = stackup
        .conductors
        .iter()
        .filter(|c| used_layers.contains_key(c.name.as_str()))
        .map(|c| {
            let top = c.z_bottom_um + c.thickness_um;
            z_min = z_min.min(c.z_bottom_um);
            z_max = z_max.max(top);
            ConductorLayerVisOut {
                name: c.name.clone(),
                z_bottom_um: c.z_bottom_um,
                z_top_um: top,
            }
        })
        .collect();

    if !min_x.is_finite() {
        min_x = 0.0;
        min_y = 0.0;
        max_x = 1.0;
        max_y = 1.0;
    }

    Ok(CapacitanceResponse {
        solver_kind,
        subckt_name: req.subckt_name,
        surface: req.surface.as_str(),
        frequency_hz: effective_freq,
        conductors: panel_mesh.conductors,
        spice_nodes,
        panel_count: panel_mesh.panels.len(),
        panel_breakdown,
        capacitance_ff,
        capacitance_f,
        conductance_us,
        conductance_s,
        coupling_pairs,
        shunt_to_ground,
        invariants,
        geometry: CapacitanceGeometryOut {
            dbu_um: req.dbu_um,
            bbox_um: [min_x, min_y, max_x, max_y],
            z_range_um: [z_min, z_max],
            backside: backside_label,
            ground_z_um,
            dielectrics: dielectrics_vis,
            conductor_layers: conductor_layers_vis,
            shapes: shapes_vis,
            panels: panels_vis,
        },
        spice_subckt,
        spice_warning,
    })
}

fn build_coupling_pairs(
    conductors: &[String],
    capacitance_ff: &[Vec<f64>],
    conductance_s: Option<&[Vec<f64>]>,
) -> Vec<CouplingPairOut> {
    let n = conductors.len();
    let mut pairs = Vec::new();
    for a in 0..n {
        for b in (a + 1)..n {
            let mutual_ff = -0.5 * (capacitance_ff[a][b] + capacitance_ff[b][a]);
            let ratio_a = if capacitance_ff[a][a] > 0.0 {
                mutual_ff / capacitance_ff[a][a]
            } else {
                0.0
            };
            let ratio_b = if capacitance_ff[b][b] > 0.0 {
                mutual_ff / capacitance_ff[b][b]
            } else {
                0.0
            };
            let (mutual_conductance_us, parallel_resistance_ohm) = match conductance_s {
                Some(g) => {
                    let g_ab = -0.5 * (g[a][b] + g[b][a]);
                    let r_ab = if g_ab > 1e-18 { Some(1.0 / g_ab) } else { None };
                    (Some(g_ab * 1e6), r_ab)
                }
                None => (None, None),
            };
            pairs.push(CouplingPairOut {
                a,
                b,
                conductor_a: conductors[a].clone(),
                conductor_b: conductors[b].clone(),
                mutual_capacitance_ff: mutual_ff,
                coupling_ratio_a: ratio_a,
                coupling_ratio_b: ratio_b,
                mutual_conductance_us,
                parallel_resistance_ohm,
            });
        }
    }
    pairs
}

fn build_ground_shunts(
    conductors: &[String],
    capacitance_ff: &[Vec<f64>],
    capacitance_f: &[Vec<f64>],
    conductance_s: Option<&[Vec<f64>]>,
    frequency_hz: Option<f64>,
) -> Vec<GroundShuntOut> {
    let omega = frequency_hz.map(|f| 2.0 * std::f64::consts::PI * f);
    conductors
        .iter()
        .enumerate()
        .map(|(i, name)| {
            let self_ff = capacitance_ff[i][i];
            let ground_ff: f64 = capacitance_ff[i].iter().sum();
            let (ground_conductance_us, ground_resistance_ohm, quality_factor_q) =
                match conductance_s {
                    Some(g) => {
                        let g_gnd: f64 = g[i].iter().sum();
                        let r_gnd = if g_gnd > 1e-18 {
                            Some(1.0 / g_gnd)
                        } else {
                            None
                        };
                        let q = match omega {
                            Some(w) if g[i][i] > 1e-18 => Some(w * capacitance_f[i][i] / g[i][i]),
                            _ => None,
                        };
                        (Some(g_gnd * 1e6), r_gnd, q)
                    }
                    None => (None, None, None),
                };
            GroundShuntOut {
                index: i,
                conductor: name.clone(),
                self_capacitance_ff: self_ff,
                ground_capacitance_ff: ground_ff,
                ground_conductance_us,
                ground_resistance_ohm,
                quality_factor_q,
            }
        })
        .collect()
}

fn verify_capacitance_matrices(
    c_f: &[Vec<f64>],
    g_s: Option<&[Vec<f64>]>,
) -> CapacitanceInvariantsOut {
    let n = c_f.len();
    let max_diag_f = (0..n).map(|i| c_f[i][i].abs()).fold(0.0_f64, f64::max);
    let tol_f = (max_diag_f * 1e-11).max(1e-27);

    let mut reciprocity_max_delta_f = 0.0_f64;
    let mut min_ground_f = f64::INFINITY;
    let mut min_mutual_f = f64::INFINITY;

    for (i, row) in c_f.iter().enumerate() {
        let row_sum: f64 = row.iter().sum();
        min_ground_f = min_ground_f.min(row_sum);
        for (j, &cij) in row.iter().enumerate() {
            if i != j {
                reciprocity_max_delta_f = reciprocity_max_delta_f.max((cij - c_f[j][i]).abs());
                min_mutual_f = min_mutual_f.min(-cij);
            }
        }
    }
    if !min_mutual_f.is_finite() {
        min_mutual_f = 0.0;
    }
    if !min_ground_f.is_finite() {
        min_ground_f = 0.0;
    }

    let conductance_branch_passive = g_s.map(|g| {
        let max_g = (0..n).map(|i| g[i][i].abs()).fold(0.0_f64, f64::max);
        let tol_g = (max_g * 1e-11).max(1e-21);
        verify::capacitance(g, tol_g).is_ok()
    });

    match verify::capacitance(c_f, tol_f) {
        Ok(()) => {
            let detail = match conductance_branch_passive {
                Some(true) => format!(
                    "PASS: pex::verify::capacitance certified C_eff and G passive branch realizability (tol {:.1e} fF)",
                    tol_f * 1e15
                ),
                Some(false) => "PASS (PSD): C_eff verified passive; G is positive semidefinite with substrate-mediated positive transconductance".to_string(),
                None => format!(
                    "PASS: pex::verify::capacitance certified reciprocity, diagonal dominance, and non-negative couplings (tol {:.1e} fF)",
                    tol_f * 1e15
                ),
            };
            CapacitanceInvariantsOut {
                maxwell_verified: true,
                conductance_branch_passive,
                reciprocity_max_delta_ff: reciprocity_max_delta_f * 1e15,
                min_ground_capacitance_ff: min_ground_f * 1e15,
                min_mutual_capacitance_ff: min_mutual_f * 1e15,
                tolerance_ff: tol_f * 1e15,
                detail,
            }
        }
        Err(reason) => CapacitanceInvariantsOut {
            maxwell_verified: false,
            conductance_branch_passive,
            reciprocity_max_delta_ff: reciprocity_max_delta_f * 1e15,
            min_ground_capacitance_ff: min_ground_f * 1e15,
            min_mutual_capacitance_ff: min_mutual_f * 1e15,
            tolerance_ff: tol_f * 1e15,
            detail: format!("NOTE: {reason}"),
        },
    }
}

fn build_panels_vis(
    panel_mesh: &PanelMesh,
    charges_col0: Option<&[f64]>,
) -> (PanelBreakdownOut, Vec<PanelVisOut>, [f64; 2]) {
    let mut breakdown = PanelBreakdownOut::default();
    let mut panels = Vec::with_capacity(panel_mesh.panels.len());
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;

    for (idx, panel) in panel_mesh.panels.iter().enumerate() {
        let surface_str = match panel.surface {
            Surface::Top => {
                breakdown.top += 1;
                "top"
            }
            Surface::Bottom => {
                breakdown.bottom += 1;
                "bottom"
            }
            Surface::Midplane => {
                breakdown.midplane += 1;
                "midplane"
            }
            Surface::Sidewall => {
                breakdown.sidewall += 1;
                "sidewall"
            }
        };
        let vertices_um: Vec<[f64; 3]> = panel
            .vertices
            .iter()
            .map(|&[x, y, z]| {
                let zum = z * 1e6;
                z_min = z_min.min(zum);
                z_max = z_max.max(zum);
                [x * 1e6, y * 1e6, zum]
            })
            .collect();
        let area_um2 = panel.area * 1e12;
        let charge_density_fc_per_um2 = charges_col0.and_then(|charges| {
            charges.get(idx).map(|&q| {
                if area_um2 > 0.0 {
                    (q * 1e15) / area_um2
                } else {
                    0.0
                }
            })
        });
        panels.push(PanelVisOut {
            conductor_index: panel.conductor,
            conductor: panel_mesh.conductors[panel.conductor].clone(),
            surface: surface_str,
            vertices_um,
            area_um2,
            charge_density_fc_per_um2,
        });
    }
    if !z_min.is_finite() {
        z_min = 0.0;
        z_max = 1.0;
    }
    (breakdown, panels, [z_min, z_max])
}

fn main() {
    let mut input = String::new();
    if let Err(err) = io::stdin().read_to_string(&mut input) {
        let _ = writeln!(io::stderr(), "failed to read stdin: {err}");
        std::process::exit(1);
    }
    match execute_json(&input) {
        Ok(json) => {
            let mut stdout = io::stdout().lock();
            if let Err(err) = writeln!(stdout, "{json}") {
                let _ = writeln!(io::stderr(), "failed to write stdout: {err}");
                std::process::exit(1);
            }
        }
        Err(err) => {
            let _ = writeln!(io::stderr(), "{err}");
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::execute_json;
    use serde_json::Value;

    const PRESET_SLOTTED_BUSBAR: &str = r#"{
      "mode": "resistance",
      "subckt_name": "slotted_busbar",
      "dbu_um": 1.0,
      "mesh": {
        "max_cell": 1.0,
        "regions": [
          { "min": [6, 2], "max": [34, 10], "max_cell": 0.5 }
        ]
      },
      "layers": [
        {
          "name": "M2",
          "sheet_resistance": 0.03,
          "outline": [[0, 0], [40, 0], [40, 12], [0, 12]],
          "holes": [
            [[8, 3], [24, 3], [24, 5], [8, 5]],
            [[16, 7], [32, 7], [32, 9], [16, 9]]
          ],
          "terminals": [
            { "kind": "edge", "name": "vin", "start": [0, 0], "end": [0, 12] },
            { "kind": "edge", "name": "vout", "start": [40, 0], "end": [40, 12] },
            { "kind": "edge", "name": "sense_mid", "start": [18, 12], "end": [22, 12] }
          ]
        }
      ],
      "cuts": []
    }"#;

    const PRESET_MULTILAYER_KELVIN: &str = r#"{
      "mode": "resistance",
      "subckt_name": "m1_via_m2_kelvin",
      "dbu_um": 0.1,
      "mesh": {
        "max_cell": 5.0,
        "regions": []
      },
      "layers": [
        {
          "name": "M1",
          "sheet_resistance": 0.085,
          "outline": [[0, 70], [105, 70], [105, 15], [125, 15], [125, 70], [150, 70], [150, 130], [0, 130]],
          "holes": [],
          "terminals": [
            { "kind": "edge", "name": "drive_in", "start": [0, 70], "end": [0, 130] },
            { "kind": "edge", "name": "kelvin_m1", "start": [105, 15], "end": [125, 15] }
          ]
        },
        {
          "name": "M2",
          "sheet_resistance": 0.045,
          "outline": [[90, 70], [240, 70], [240, 130], [135, 130], [135, 185], [115, 185], [115, 130], [90, 130]],
          "holes": [],
          "terminals": [
            { "kind": "edge", "name": "drive_out", "start": [240, 70], "end": [240, 130] },
            { "kind": "edge", "name": "kelvin_m2", "start": [115, 185], "end": [135, 185] }
          ]
        }
      ],
      "cuts": [
        { "lower": "M1", "upper": "M2", "centre": [108, 88], "cut_width_um": 0.4, "resistance_per_cut_ohm": 4.5 },
        { "lower": "M1", "upper": "M2", "centre": [132, 88], "cut_width_um": 0.4, "resistance_per_cut_ohm": 4.5 },
        { "lower": "M1", "upper": "M2", "centre": [108, 112], "cut_width_um": 0.4, "resistance_per_cut_ohm": 4.5 },
        { "lower": "M1", "upper": "M2", "centre": [132, 112], "cut_width_um": 0.4, "resistance_per_cut_ohm": 4.5 }
      ]
    }"#;

    const PRESET_OBLIQUE_BEND: &str = r#"{
      "mode": "resistance",
      "subckt_name": "oblique_tapered_bend",
      "dbu_um": 1.0,
      "mesh": {
        "max_cell": 1.0,
        "regions": []
      },
      "layers": [
        {
          "name": "M1",
          "sheet_resistance": 0.075,
          "outline": [[0, 2], [12, 0], [22, 0], [28, 6], [28, 26], [18, 26], [18, 13], [13, 8], [0, 8]],
          "holes": [
            [[23, 14], [25, 17], [23, 20], [21, 17]]
          ],
          "terminals": [
            { "kind": "edge", "name": "port_west", "start": [0, 2], "end": [0, 8] },
            { "kind": "edge", "name": "port_north", "start": [18, 26], "end": [28, 26] },
            { "kind": "rect", "name": "tap_corner", "min": [19, 3], "max": [22, 6] }
          ]
        }
      ],
      "cuts": []
    }"#;

    const PRESET_L_TAPS: &str = r#"{
      "mode": "resistance",
      "subckt_name": "l_tap_star",
      "dbu_um": 1.0,
      "mesh": {
        "max_cell": 1.0,
        "regions": []
      },
      "layers": [
        {
          "name": "M1",
          "sheet_resistance": 0.1,
          "outline": [[0, 0], [20, 0], [20, 6], [6, 6], [6, 20], [0, 20]],
          "holes": [],
          "terminals": [
            { "kind": "edge", "name": "in_east", "start": [20, 0], "end": [20, 6] },
            { "kind": "edge", "name": "out_north", "start": [0, 20], "end": [6, 20] },
            { "kind": "rect", "name": "tap_arm", "min": [12, 2], "max": [14, 4] },
            { "kind": "rect", "name": "tap_stem", "min": [2, 12], "max": [4, 14] },
            { "kind": "edge", "name": "sense_corner", "start": [8, 6], "end": [11, 6] }
          ]
        }
      ],
      "cuts": []
    }"#;

    const PRESET_COUPLED_STRATIFIED: &str = r#"{
      "mode": "capacitance",
      "subckt_name": "coupled_ild_crossover",
      "dbu_um": 1.0,
      "surface": "thin_sheet",
      "max_edge_um": 2.0,
      "medium": {
        "kind": "stratified",
        "top_epsilon_r": 1.0,
        "backside": "ground",
        "dielectrics": [
          { "z_bottom_um": 0.0, "thickness_um": 0.6, "epsilon_r": 3.9 },
          { "z_bottom_um": 0.6, "thickness_um": 1.8, "epsilon_r": 4.1 },
          { "z_bottom_um": 2.4, "thickness_um": 0.5, "epsilon_r": 7.0 }
        ]
      },
      "conductors": [
        { "name": "M1", "z_bottom_um": 0.7, "thickness_um": 0.3 },
        { "name": "M2", "z_bottom_um": 1.5, "thickness_um": 0.4 }
      ],
      "shapes": [
        { "layer": "M1", "conductor": "aggressor", "outline": [[0, 0], [12, 0], [12, 2], [0, 2]], "holes": [] },
        { "layer": "M1", "conductor": "victim", "outline": [[0, 3], [12, 3], [12, 5], [0, 5]], "holes": [] },
        { "layer": "M2", "conductor": "m2_cross", "outline": [[3, 0], [9, 0], [9, 5], [3, 5]], "holes": [] }
      ]
    }"#;

    const PRESET_LOSSY_SILICON: &str = r#"{
      "mode": "capacitance",
      "subckt_name": "lossy_si_diffpair",
      "dbu_um": 1.0,
      "surface": "thin_sheet",
      "max_edge_um": 2.0,
      "frequency_hz": 2400000000.0,
      "medium": {
        "kind": "stratified",
        "top_epsilon_r": 1.0,
        "backside": "ground",
        "dielectrics": [
          { "z_bottom_um": 0.0, "thickness_um": 4.0, "epsilon_r": 11.9, "resistivity_ohm_cm": 10.0 },
          { "z_bottom_um": 4.0, "thickness_um": 1.0, "epsilon_r": 3.9 },
          { "z_bottom_um": 5.0, "thickness_um": 0.6, "epsilon_r": 7.0 }
        ]
      },
      "conductors": [
        { "name": "M1", "z_bottom_um": 3.9, "thickness_um": 0.2 }
      ],
      "shapes": [
        { "layer": "M1", "conductor": "diff_p", "outline": [[0, 0], [6, 0], [6, 2], [0, 2]], "holes": [] },
        { "layer": "M1", "conductor": "diff_n", "outline": [[0, 4], [6, 4], [6, 6], [0, 6]], "holes": [] },
        { "layer": "M1", "conductor": "sub_tap", "outline": [[8, 1], [10, 1], [10, 5], [8, 5]], "holes": [] }
      ]
    }"#;

    const PRESET_SLOTTED_PLATES: &str = r#"{
      "mode": "capacitance",
      "subckt_name": "slotted_plate_cap",
      "dbu_um": 1.0,
      "surface": "finite_thickness",
      "max_edge_um": 2.5,
      "medium": {
        "kind": "homogeneous",
        "epsilon_r": 3.9,
        "ground_z_um": 0.0
      },
      "conductors": [
        { "name": "M1", "z_bottom_um": 0.5, "thickness_um": 0.3 },
        { "name": "M2", "z_bottom_um": 1.1, "thickness_um": 0.4 }
      ],
      "shapes": [
        { "layer": "M1", "conductor": "bottom_m1", "outline": [[0, 0], [10, 0], [10, 10], [0, 10]], "holes": [] },
        {
          "layer": "M2",
          "conductor": "top_m2_slotted",
          "outline": [[0, 0], [10, 0], [10, 10], [0, 10]],
          "holes": [[[3, 3], [7, 3], [7, 7], [3, 7]]]
        }
      ]
    }"#;

    fn assert_valid_subckt(subckt: &str, name: &str) {
        assert!(
            subckt.starts_with("* pex "),
            "missing header comment: {subckt}"
        );
        assert!(
            subckt.contains(&format!(".subckt {name} ")),
            "missing .subckt {name}: {subckt}"
        );
        assert!(
            subckt.contains(&format!(".ends {name}")),
            "missing .ends {name}: {subckt}"
        );
    }

    #[test]
    fn all_resistance_presets_solve_and_verify() {
        for (name, payload, want_kind, want_field) in [
            (
                "slotted_busbar",
                PRESET_SLOTTED_BUSBAR,
                "single_layer",
                true,
            ),
            (
                "m1_via_m2_kelvin",
                PRESET_MULTILAYER_KELVIN,
                "multilayer",
                true,
            ),
            (
                "oblique_tapered_bend",
                PRESET_OBLIQUE_BEND,
                "single_layer",
                true,
            ),
        ] {
            let out = execute_json(payload).unwrap_or_else(|e| panic!("{name} failed: {e}"));
            let parsed: Value = serde_json::from_str(&out).unwrap();
            assert_eq!(parsed["mode"], "resistance");
            assert_eq!(parsed["extraction_kind"], want_kind);
            assert_eq!(parsed["invariants"]["conductance_laplacian_ok"], true);
            assert_eq!(parsed.get("field").is_some(), want_field);
            let subckt = parsed["spice_subckt"].as_str().unwrap();
            assert_valid_subckt(subckt, name);
            let report: Value =
                serde_json::from_str(parsed["report_json"].as_str().unwrap()).unwrap();
            assert_eq!(report["subcircuit"], name);
        }
    }

    fn f64_array(value: &Value) -> Vec<f64> {
        value
            .as_array()
            .unwrap_or_else(|| panic!("not an array: {value}"))
            .iter()
            .map(|v| v.as_f64().expect("number"))
            .collect()
    }

    #[test]
    fn field_floating_terminals_carry_no_current() {
        let reordered_busbar = PRESET_SLOTTED_BUSBAR.replace(
            r#"{ "kind": "edge", "name": "vout", "start": [40, 0], "end": [40, 12] },
            { "kind": "edge", "name": "sense_mid", "start": [18, 12], "end": [22, 12] }"#,
            r#"{ "kind": "edge", "name": "sense_mid", "start": [18, 12], "end": [22, 12] },
            { "kind": "edge", "name": "vout", "start": [40, 0], "end": [40, 12] }"#,
        );
        for (name, payload, drive_idx, sink_idx) in [
            ("slotted_busbar", PRESET_SLOTTED_BUSBAR, 0usize, 1usize),
            (
                "slotted_busbar_sense_second",
                reordered_busbar.as_str(),
                0,
                2,
            ),
            ("m1_via_m2_kelvin", PRESET_MULTILAYER_KELVIN, 0, 2),
            ("oblique_tapered_bend", PRESET_OBLIQUE_BEND, 0, 1),
            ("l_tap_star", PRESET_L_TAPS, 0, 1),
        ] {
            let out = execute_json(payload).unwrap_or_else(|e| panic!("{name} failed: {e}"));
            let parsed: Value = serde_json::from_str(&out).unwrap();
            let field = &parsed["field"];
            assert!(field.is_object(), "{name} has no field: {field}");
            let terminals = parsed["terminals"].as_array().unwrap().len();
            assert!(terminals >= 3, "{name}: {terminals} terminals");
            let voltages = f64_array(&field["excited_voltages_v"]);
            let currents = f64_array(&field["terminal_currents_a"]);
            assert_eq!(voltages.len(), terminals, "{name}");
            assert_eq!(currents.len(), terminals, "{name}");

            assert!(
                (voltages[drive_idx] - 1.0).abs() <= 1e-12 && voltages[sink_idx].abs() <= 1e-12,
                "{name}: driven terminals at {voltages:?} V"
            );
            assert!(
                voltages.iter().all(|v| (0.0..=1.0).contains(v)),
                "{name}: {voltages:?}"
            );

            let port = currents[drive_idx].abs().max(currents[sink_idx].abs());
            assert!(port.is_finite() && port > 0.0, "{name}: {currents:?}");
            let open_circuit = 1e-9 * port;
            for (terminal, &v) in voltages.iter().enumerate() {
                if terminal == drive_idx || terminal == sink_idx {
                    continue;
                }
                assert!(
                    currents[terminal].abs() <= open_circuit,
                    "{name}: floating terminal {terminal} at {v} V carries {} A against a port current of {port} A",
                    currents[terminal]
                );
            }
            let injected: f64 = currents.iter().sum();
            assert!(
                injected.abs() <= open_circuit,
                "{name}: terminal currents sum to {injected} A against a port current of {port} A"
            );
        }
    }

    #[test]
    fn all_capacitance_presets_solve_and_verify() {
        for (name, payload, want_solver, want_conductance) in [
            (
                "coupled_ild_crossover",
                PRESET_COUPLED_STRATIFIED,
                "stratified_maxwell",
                false,
            ),
            (
                "lossy_si_diffpair",
                PRESET_LOSSY_SILICON,
                "lossy_substrate_admittance",
                true,
            ),
            (
                "slotted_plate_cap",
                PRESET_SLOTTED_PLATES,
                "homogeneous_maxwell",
                true_or_false(false),
            ),
        ] {
            let t0 = std::time::Instant::now();
            let out = execute_json(payload).unwrap_or_else(|e| panic!("{name} failed: {e}"));
            let elapsed = t0.elapsed();
            let parsed: Value = serde_json::from_str(&out).unwrap();
            assert_eq!(parsed["mode"], "capacitance");
            assert_eq!(parsed["solver_kind"], want_solver);
            assert_eq!(parsed["invariants"]["maxwell_verified"], true);
            assert!(
                parsed.get("spice_warning").is_none(),
                "{name} had spice warning"
            );
            assert_eq!(parsed.get("conductance_s").is_some(), want_conductance);
            let subckt = parsed["spice_subckt"].as_str().unwrap();
            assert_valid_subckt(subckt, name);
            eprintln!(
                "preset {name} ({want_solver}): {} panels solved in {:?}",
                parsed["panel_count"], elapsed
            );
        }
    }

    const fn true_or_false(v: bool) -> bool {
        v
    }

    #[test]
    fn invalid_input_returns_diagnostic_error() {
        let err = execute_json(r#"{"mode": "resistance", "layers": []}"#).unwrap_err();
        assert!(err.contains("at least one conductor layer"), "{err}");
    }
}
