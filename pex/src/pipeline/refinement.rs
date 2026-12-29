//! [`refine`]: one layout extracted at the mesh of the options and at finer
//! ones, and what changed between the two finest. The rules are in
//! [Refinement](super#refinement).

use std::collections::{BTreeMap, BTreeSet};

use serde::Serialize;

use super::{
    extract_within, Dielectric, Error, Extraction, NetSummary, Options, Solve, Stopped, Summary,
};
use crate::layout::Layout;
use crate::stackup::Stackup;

/// The [small coupling](super#refinement) fraction of [`Refinement`] under
/// its constructors.
pub const DEFAULT_SMALL_COUPLING: f64 = 0.01;

/// The panel limit of a target refinement of the `pex` command when none is
/// given.
pub const DEFAULT_MAX_PANELS: usize = 32_768;

/// What [`refine`] is to do beyond [`Options`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Refinement {
    /// When to stop.
    pub goal: Goal,
    /// A coupling below this fraction of the total capacitance of its net
    /// is grouped: see [Refinement](super#refinement).
    pub small_coupling: f64,
}

/// When [`refine`] stops.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Goal {
    /// After this many finer meshes, one or more.
    Meshes(u32),
    /// When the largest change between the two finest meshes is no more
    /// than `change`; [`Error::NotConverged`] before a mesh of more than
    /// `max_panels` panels is solved.
    Target { change: f64, max_panels: usize },
}

impl Refinement {
    /// A refinement to `goal` with the [`DEFAULT_SMALL_COUPLING`] fraction.
    pub fn new(goal: Goal) -> Self {
        Self {
            goal,
            small_coupling: DEFAULT_SMALL_COUPLING,
        }
    }
}

/// The JSON summary's `refinement` member: the meshes solved and the change
/// between the two finest, the last of which gave every value of the
/// summary and every file.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct RefinementReport {
    /// The target of [`Goal::Target`], which this extraction met; absent
    /// under [`Goal::Meshes`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub target: Option<f64>,
    /// The small coupling fraction of [`Refinement::small_coupling`].
    pub small_coupling_fraction: f64,
    /// The largest change of any entry below, a grouped one as a fraction
    /// of its net's total.
    pub largest_change: f64,
    /// Where the largest change of each quantity is.
    pub worst: Worst,
    /// The halo of the windowed solve, whose error no finer mesh reduces;
    /// absent when the two compared meshes were solved densely.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub halo: Option<HaloLine>,
    /// Every solve compared, coarsest first. A mesh solved densely and
    /// then again windowed is listed twice.
    pub levels: Vec<Level>,
    /// The changes of each net between the two finest meshes, by name.
    pub nets: Vec<NetChange>,
}

/// The windowed solve's halo, as a line of its own in a
/// [`RefinementReport`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct HaloLine {
    /// The halo in micrometres; `null` when infinite.
    pub halo_um: f64,
    /// Whether every window of the finest mesh held the whole mesh, so
    /// that the halo has no error.
    pub complete: bool,
    /// What the changes say of the error of the halo.
    pub error: &'static str,
}

/// One solve of one mesh of a [`RefinementReport`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Level {
    /// Halvings over the mesh of the options, [`Options::halvings`] less
    /// that of the options given.
    pub halvings: u32,
    /// The panels of the capacitance solve.
    pub panels: usize,
    /// The sheet cells of the resistance extraction.
    pub cells: usize,
    /// `dense` or `windowed`.
    pub solve: &'static str,
    /// The largest change from the level before; absent for the first, and
    /// for a windowed repeat of a dense level, which is no finer.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub largest_change: Option<f64>,
}

/// A value on the two finest meshes.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ValueChange {
    /// On the mesh before the finest, in farads or ohms.
    pub coarse: f64,
    /// On the finest.
    pub fine: f64,
    /// `|fine − coarse| / |fine|`; 0 when both are zero and 1 when the
    /// finest alone is.
    pub change: f64,
}

impl ValueChange {
    fn new(coarse: f64, fine: f64) -> Self {
        let change = if coarse == fine {
            0.0
        } else if fine == 0.0 {
            1.0
        } else {
            ((fine - coarse) / fine).abs()
        };
        Self {
            coarse,
            fine,
            change,
        }
    }
}

/// The changes of one net.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NetChange {
    /// The net.
    pub name: String,
    /// Its capacitance to ground in farads.
    pub ground_capacitance_f: ValueChange,
    /// Its couplings that are not small, by the other net.
    pub coupling_capacitance_f: BTreeMap<String, ValueChange>,
    /// Its small couplings, grouped; absent when it has none.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub small_couplings: Option<SmallCouplings>,
    /// The resistance between each pair of its pins; empty for one pin.
    pub resistance_ohm: Vec<ResistanceChange>,
}

/// The couplings of a net below the small coupling fraction of its total on
/// both meshes.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SmallCouplings {
    /// The other nets.
    pub nets: Vec<String>,
    /// The sum of the couplings on the mesh before the finest, in farads.
    pub coarse_f: f64,
    /// The sum on the finest.
    pub fine_f: f64,
    /// The largest `|fine − coarse|` of one of them over the net's total
    /// capacitance on the finest mesh.
    pub largest_change_of_total: f64,
}

/// The change of the resistance between two pins.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ResistanceChange {
    /// One pin.
    pub a: String,
    /// The other.
    pub b: String,
    /// The resistance in ohms.
    #[serde(flatten)]
    pub ohm: ValueChange,
}

/// The largest change of each quantity; `None` when no net has it.
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
pub struct Worst {
    /// Of a capacitance to ground.
    pub ground_capacitance: Option<GroundChange>,
    /// Of a coupling that is not small.
    pub coupling_capacitance: Option<CouplingChange>,
    /// Of a small coupling, over its net's total.
    pub small_coupling: Option<GroupedChange>,
    /// Of a resistance between two pins.
    pub resistance: Option<WorstResistance>,
}

/// The worst capacitance to ground.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GroundChange {
    /// Its net.
    pub net: String,
    /// The change.
    pub change: f64,
}

/// The worst coupling.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CouplingChange {
    /// The net whose map holds it.
    pub net: String,
    /// The other net.
    pub to: String,
    /// The change.
    pub change: f64,
}

/// The worst resistance.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct WorstResistance {
    /// Its net.
    pub net: String,
    /// One pin.
    pub a: String,
    /// The other.
    pub b: String,
    /// The change.
    pub change: f64,
}

/// The worst group of small couplings.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GroupedChange {
    /// Its net.
    pub net: String,
    /// The change over the net's total.
    pub change_of_total: f64,
}

impl Worst {
    fn largest(&self) -> f64 {
        [
            self.ground_capacitance.as_ref().map(|w| w.change),
            self.coupling_capacitance.as_ref().map(|w| w.change),
            self.small_coupling.as_ref().map(|w| w.change_of_total),
            self.resistance.as_ref().map(|w| w.change),
        ]
        .into_iter()
        .flatten()
        .fold(0.0, f64::max)
    }
}

/// Keeps in `worst` the first of the entries of the largest `value`.
fn keep<T>(worst: &mut Option<T>, value: f64, of: impl Fn(&T) -> f64, entry: impl FnOnce() -> T) {
    if worst.as_ref().is_none_or(|held| value > of(held)) {
        *worst = Some(entry());
    }
}

/// The changes of every net from `coarse` to `fine`, two summaries of the
/// same nets and pins in the same order.
fn compare(coarse: &Summary, fine: &Summary, small: f64) -> (Vec<NetChange>, Worst) {
    let mut worst = Worst::default();
    let nets = coarse
        .nets
        .iter()
        .zip(&fine.nets)
        .map(|(coarse, fine)| net_change(coarse, fine, small, &mut worst))
        .collect();
    (nets, worst)
}

fn net_change(coarse: &NetSummary, fine: &NetSummary, small: f64, worst: &mut Worst) -> NetChange {
    let name = &fine.name;
    let total = fine.ground_capacitance_f + fine.coupling_capacitance_f.values().sum::<f64>();
    let ground = ValueChange::new(coarse.ground_capacitance_f, fine.ground_capacitance_f);
    keep(
        &mut worst.ground_capacitance,
        ground.change,
        |held| held.change,
        || GroundChange {
            net: name.clone(),
            change: ground.change,
        },
    );
    let others: BTreeSet<&String> = coarse
        .coupling_capacitance_f
        .keys()
        .chain(fine.coupling_capacitance_f.keys())
        .collect();
    let mut couplings = BTreeMap::new();
    let mut grouped: Option<SmallCouplings> = None;
    for to in others {
        let of = |net: &NetSummary| net.coupling_capacitance_f.get(to).copied().unwrap_or(0.0);
        let value = ValueChange::new(of(coarse), of(fine));
        if value.coarse.max(value.fine) < small * total {
            let group = grouped.get_or_insert_with(|| SmallCouplings {
                nets: Vec::new(),
                coarse_f: 0.0,
                fine_f: 0.0,
                largest_change_of_total: 0.0,
            });
            group.nets.push(to.clone());
            group.coarse_f += value.coarse;
            group.fine_f += value.fine;
            group.largest_change_of_total = group
                .largest_change_of_total
                .max((value.fine - value.coarse).abs() / total);
        } else {
            keep(
                &mut worst.coupling_capacitance,
                value.change,
                |held| held.change,
                || CouplingChange {
                    net: name.clone(),
                    to: to.clone(),
                    change: value.change,
                },
            );
            couplings.insert(to.clone(), value);
        }
    }
    if let Some(group) = &grouped {
        keep(
            &mut worst.small_coupling,
            group.largest_change_of_total,
            |held| held.change_of_total,
            || GroupedChange {
                net: name.clone(),
                change_of_total: group.largest_change_of_total,
            },
        );
    }
    let resistance = coarse
        .resistance_ohm
        .iter()
        .zip(&fine.resistance_ohm)
        .map(|(coarse, fine)| {
            let change = ResistanceChange {
                a: fine.a.clone(),
                b: fine.b.clone(),
                ohm: ValueChange::new(coarse.ohm, fine.ohm),
            };
            keep(
                &mut worst.resistance,
                change.ohm.change,
                |held| held.change,
                || WorstResistance {
                    net: name.clone(),
                    a: change.a.clone(),
                    b: change.b.clone(),
                    change: change.ohm.change,
                },
            );
            change
        })
        .collect();
    NetChange {
        name: name.clone(),
        ground_capacitance_f: ground,
        coupling_capacitance_f: couplings,
        small_couplings: grouped,
        resistance_ohm: resistance,
    }
}

fn level(halvings: u32, summary: &Summary, largest_change: Option<f64>) -> Level {
    Level {
        halvings,
        panels: summary.panels,
        cells: summary.cells,
        solve: match summary.solve {
            Solve::Dense => "dense",
            Solve::Windowed(_) => "windowed",
        },
        largest_change,
    }
}

/// Extracts `layout` as [`extract`](super::extract) does at the mesh of
/// `options` and at finer ones, until the goal of `refinement`, and returns
/// the extraction of the finest with its [`RefinementReport`] in
/// [`Summary::refinement`]: see [Refinement](super#refinement).
///
/// # Errors
///
/// [`Error::InvalidRefinement`] or [`Error::RefinementNarrowband`] before
/// anything is meshed; an [`Error`] of [`extract`](super::extract) for the
/// mesh of the options; [`Error::FinerMesh`] for a finer one; and
/// [`Error::NotConverged`] when a target is not met within its panels.
pub fn refine(
    layout: &Layout,
    stackup: &Stackup,
    dielectric: &Dielectric,
    options: &Options,
    refinement: &Refinement,
) -> Result<Extraction, Error> {
    let small = refinement.small_coupling;
    let (meshes, target, max_panels) = match refinement.goal {
        Goal::Meshes(meshes) if meshes > 0 => (Some(meshes), None, None),
        Goal::Target { change, max_panels } if change.is_finite() && change > 0.0 => {
            (None, Some(change), Some(max_panels))
        }
        _ => return Err(Error::InvalidRefinement),
    };
    if !(small.is_finite() && small >= 0.0) {
        return Err(Error::InvalidRefinement);
    }
    let conducting = matches!(dielectric, Dielectric::Stratified(m) if !m.is_lossless());
    if conducting && options.frequency_hz.is_some_and(|hz| hz > 0.0) {
        return Err(Error::RefinementNarrowband);
    }

    let mut options = options.clone();
    let base = options.halvings;
    let not_converged = |change, panels| Error::NotConverged {
        target: target.unwrap_or_default(),
        change,
        panels,
        max_panels: max_panels.unwrap_or_default(),
    };
    let mut previous = match extract_within(layout, stackup, dielectric, &options, max_panels) {
        Ok(extraction) => extraction,
        Err(Stopped::Failed(error)) => return Err(error),
        Err(Stopped::OverLimit(panels)) => return Err(not_converged(None, panels)),
    };
    // Every extracted net has a capacitance to ground to compare.
    if previous.summary.nets.is_empty() {
        return Err(Error::NothingToCompare);
    }
    let mut levels = vec![level(0, &previous.summary, None)];
    let mut change = None;
    let mut halvings = 0u32;
    loop {
        halvings += 1;
        options.halvings = base.saturating_add(halvings);
        let finer = |error| Error::FinerMesh {
            halvings,
            error: Box::new(error),
        };
        let mut next = match extract_within(layout, stackup, dielectric, &options, max_panels) {
            Ok(extraction) => extraction,
            Err(Stopped::Failed(error)) => return Err(finer(error)),
            Err(Stopped::OverLimit(panels)) => return Err(not_converged(change, panels)),
        };
        // A finer mesh above the dense limit is windowed: the mesh before
        // it is solved the same way, so that the change is that of the
        // mesh and not of the path.
        if matches!(next.summary.solve, Solve::Windowed(_))
            && previous.summary.solve == Solve::Dense
        {
            let windowed = Options {
                windowed: true,
                halvings: options.halvings - 1,
                ..options.clone()
            };
            previous = match extract_within(layout, stackup, dielectric, &windowed, None) {
                Ok(extraction) => extraction,
                Err(Stopped::Failed(error)) => return Err(finer(error)),
                Err(Stopped::OverLimit(_)) => unreachable!("there is no limit"),
            };
            // The dense level keeps the change it was measured with.
            levels.push(level(halvings - 1, &previous.summary, None));
        }
        let (nets, worst) = compare(&previous.summary, &next.summary, small);
        let largest = worst.largest();
        change = Some(largest);
        levels.push(level(halvings, &next.summary, change));
        let done = match (meshes, target) {
            (Some(meshes), _) => halvings >= meshes,
            (None, Some(target)) => largest <= target,
            (None, None) => unreachable!("a goal is one of the two"),
        };
        if done {
            let halo = match &next.summary.solve {
                Solve::Dense => None,
                Solve::Windowed(windows) => Some(HaloLine {
                    halo_um: windows.halo_um,
                    complete: windows.complete,
                    error: if windows.complete {
                        "none: every window held the whole mesh"
                    } else {
                        "not measured: a finer mesh does not reduce it"
                    },
                }),
            };
            next.summary.refinement = Some(RefinementReport {
                target,
                small_coupling_fraction: small,
                largest_change: largest,
                worst,
                halo,
                levels,
                nets,
            });
            return Ok(next);
        }
        previous = next;
    }
}
