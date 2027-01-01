//! The `pex` command: a [layout model](pex::layout) and a
//! [stackup](pex::stackup) to a SPEF file, a SPICE subcircuit and a JSON
//! summary, through [`pex::pipeline`].
//!
//! ```text
//! pex --layout <layout.json|gds|oas|def> --stackup <stackup.json|toml>
//!     [--structure <structure.json> [--substrate-depth <um>]]
//!     [--corners <corners.json|toml> --corner <name>]
//!     [--layer-map <map.json|toml>] [--cell <name>] [--window <x0,y0,x1,y1>]
//!     [--lef <file>]...
//!     [--spef <file>] [--spice <file>] [--json <file>]
//!     (--epsilon-r <f> [--ground-plane <z um>]
//!      | --stratified [--top-epsilon-r <f>] [--backside open|ground]
//!                     [--open-epsilon-r <f>])
//!     [--thick | --thin] [--max-edge <um>] [--edge-grading <n>]
//!     [--max-cell <units>] [--threshold <s>] [--temperature <C>] [--frequency <Hz>]
//!     [--refine <n> | --refine-target <fraction> [--max-panels <n>]]
//!     [--windowed [--halo <um>] [--section <um>] [--threads <n>]] [--float-unnamed]
//!     [--design <name>] [--subckt <name>]
//! ```
//!
//! The layout is the [JSON form](pex::layout::Layout::from_json) of the
//! model, a GDSII stream (`.gds`), or an OASIS stream identified by
//! its signature at any filename. Both stream readers use the stackup and a
//! [layer map](pex::gds::LayerMap), a JSON or TOML document by its
//! extension: the stream's top cell, or the cell `--cell` names, kept
//! to the window `--window` gives in micrometres. What the stream draws
//! that the model takes neither is a warning on the standard error, by
//! layer and datatype. The JSON layout form takes none of `--layer-map`, `--cell` and `--window`.
//! The stackup is a JSON or TOML stackup document, by its extension. With
//! `--structure` it is the process table for a [v1 dielectric structure
//! file](pex::stackup::structure). An open bottom layer requires a finite
//! positive `--substrate-depth` in micrometres. At least one output is
//! named. The dielectric is one homogeneous permittivity, open or bounded
//! below by a ground plane at `z` micrometres, or the slabs of the stackup, under a
//! half space of `--top-epsilon-r` (1.0, air) and over an open backside of
//! `--open-epsilon-r` (1.0) or a grounded one.
//!
//! `--frequency` in hertz, with `--stratified`, takes the conductivity and
//! the dielectric loss of the slabs into a [narrowband](pex::pipeline#narrowband) network of
//! metal resistances, capacitances and substrate conductances. SPICE and
//! JSON carry it; `--spef` refuses the conductances, and then no output is
//! written. Without it, or at `--frequency 0`, the extraction is
//! electrostatic and warns `conductivity_ignored` when a slab conducts and
//! `dielectric_loss_ignored` when one has a dielectric loss.
//!
//! The surfaces of a shape are thick by default, a top face, a bottom face
//! and walls, or thin, one sheet at its mid-height. The panels are cut to
//! no more than `--max-edge` micrometres, graded towards the edges
//! `--edge-grading` times, and the sheets to cells no wider than
//! `--max-cell` coordinate units; both are left unrefined by default. The
//! dense solve takes up to 8192 panels for electrostatics or 5792 for
//! complex admittance. Above the limit the solve runs window by window:
//! every section of a net, a tile of `--section`
//! micrometres, in a window of every panel within `--halo` micrometres of
//! it. `--windowed` takes the windowed path below the limit too, so that
//! the two can be compared; `--halo` and `--section` set its controls
//! (5 and 10 by default; `inf` takes every panel, and leaves each net
//! whole). `--threads` is how many threads solve the windows: one by
//! default, which starts no thread; the files are the same bytes at any
//! count, and no more threads are started than there are windows. The
//! JSON summary says which path ran and, for the windowed one, its
//! controls, its windows and the couplings the halo dropped. The
//! network is reduced at a time constant below `--threshold` seconds, not
//! at all by default. The SPEF file is the design `--design` (`top`) and
//! the subcircuit is `--subckt` (`extracted_rc`).
//!
//! `--refine <n>` extracts at the mesh asked for and at `n` finer ones, each
//! with every cell cut in two along each axis, and writes under `refinement`
//! in the JSON summary, which it needs, the change of every net's
//! capacitances and resistances between the two finest.
//! `--refine-target <fraction>` refines until the largest of those changes is
//! no more than the fraction, and fails, writing nothing, before a mesh of
//! more than `--max-panels` panels (32768) is solved. The SPEF and SPICE files
//! are those of the finest mesh. [Refinement](pex::pipeline#refinement) has
//! the rules, and what a change does and does not say of the error.
//!
//! `--corners` names a [corner file](pex::stackup::corner) and `--corner`
//! the corner of it to extract at: the stackup is taken to the corner before
//! the stream is read, the slabs are made a medium and anything is meshed,
//! and `--temperature` then scales the resistances of the corner. The JSON
//! summary and the SPEF file name the corner. The two options go together.
//! Under `--epsilon-r` a corner with a `dielectrics` entry is refused, as
//! the run reads no slab. Without `--corner` the files are as before, byte
//! for byte.
//!
//! A stackup may give its conductor and via layers temperature
//! coefficients `tc1` and `tc2` and a reference temperature
//! `reference_temperature_c`, in degrees Celsius, and
//! [`pex::stackup`](pex::stackup#temperature) states how they apply. With
//! `--temperature <C>` every sheet and cut resistance of a layer that
//! carries a coefficient is scaled to C degrees Celsius before anything is
//! meshed; the capacitance does not change. A layer that carries none
//! keeps its resistance and is named in a warning on the standard error,
//! and a coefficient with no reference temperature is refused. The JSON
//! summary records the temperature and the reference under `temperature`,
//! and the SPEF file carries them as a comment, only when a temperature
//! is given: without one the files are as before, byte for byte.
//!
//! A shape marked floating in the layout, or drawn on a pair the layer
//! map names a fill layer of a stream, is dummy metal: it carries no net
//! charge in the capacitance solve, has no node in any file, and the JSON
//! summary counts it under `floating`. With `--float-unnamed` every
//! conductor that no net names and no pin bounds floats as well. Without
//! either, such metal is held at zero volts, as it always was.
//!
//! Every file is written once the extraction is over, through a staging
//! file beside it, so a layout that fails, on a window above the dense
//! panel limit or on any other fault, leaves no output behind and a file
//! that cannot be written leaves every existing file as it was. The
//! outputs are to be distinct files, and none of them an input. A net with
//! no pin or with one is in no file and is named in a warning on the
//! standard error, whatever outputs are asked for. The exit status is 0,
//! 1 for a layout that is refused or a file that cannot be written, and 2
//! for a wrong command line, a `--threads` that is not a whole number of
//! one or more among them.

use std::env;
use std::ffi::OsString;
use std::fmt;
use std::fs;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use pex::capacitance::{
    Backside, Boundary, Medium, SolveError, StratifiedMedium, SurfaceConvention,
};
use pex::def::{self, Design, Library as LefLibrary};
use pex::gds::{self, LayerMap, Library};
use pex::layout::Layout;
use pex::oasis;
use pex::pipeline::{self, Dielectric, Goal, Options, Refinement, DEFAULT_MAX_PANELS};
use pex::spef;
use pex::spice;
use pex::stackup::corner::{Corner, CornerError, Corners};
use pex::stackup::{Stackup, StackupError, StructureError};

const USAGE: &str = "\
pex: a layout model and a stackup to a SPEF file, a SPICE subcircuit and a JSON summary

USAGE:
    pex --layout <layout.json|gds|oas|def> --stackup <stackup.json|toml>
        [--structure <structure.json> [--substrate-depth <um>]]
        [--corners <corners.json|toml> --corner <name>]
        [--layer-map <map.json|toml>] [--cell <name>] [--window <x0,y0,x1,y1>]
        [--lef <file>]...
        [--spef <file>] [--spice <file>] [--json <file>]
        (--epsilon-r <f> [--ground-plane <z um>] |
         --stratified [--top-epsilon-r <f>] [--backside open|ground] [--open-epsilon-r <f>])
        [--thick | --thin] [--max-edge <um>] [--edge-grading <n>]
        [--max-cell <units>] [--threshold <s>] [--temperature <C>] [--frequency <Hz>]
        [--refine <n> | --refine-target <fraction> [--max-panels <n>]]
        [--windowed [--halo <um>] [--section <um>] [--threads <n>]] [--float-unnamed]
        [--design <name>] [--subckt <name>]

OPTIONS:
    --layout <file>        OASIS (signature, any name), GDSII (.gds), DEF (.def, with --lef), or a
                           JSON layout model
    --stackup <file>       A stackup document, JSON or TOML by its extension
    --structure <file>     Read dielectric layers from a v1 structure JSON file. Give the
                           conductors and vias in --stackup with dielectrics = [] (TOML)
                           or \"dielectrics\": [] (JSON)
    --substrate-depth <um> Finite positive depth in micrometres. Required when the structure's
                           bottom layer omits thickness and ignored when it specifies one
    --corners <file>       A corner file, JSON or TOML by its extension; with --corner
    --corner <name>        Extract at this corner of the corner file (the stackup as
                           written by default)
    --layer-map <file>     The layer map of a GDSII or OASIS stream: via layers, label layers, pins, JSON or TOML
    --cell <name>          The cell of the stream to read; without it, the only cell no other references
    --window <x0,y0,x1,y1> Keep a GDSII or OASIS stream to the window, in micrometres; whole shapes
    --lef <file>           A LEF 5.8 file of a DEF design: repeat per file, the technology first
    --spef <file>          Write the IEEE 1481 SPEF file
    --spice <file>         Write the SPICE subcircuit of the reduced network
    --json <file>          Write the JSON summary
    --epsilon-r <f>        A homogeneous dielectric of relative permittivity f
    --ground-plane <z>     ... over a ground plane at z micrometres; open without it
    --stratified           The dielectric slabs of the stackup instead
    --top-epsilon-r <f>    ... under a half space of permittivity f (default 1.0)
    --backside <kind>      ... over an open or a ground backside (default ground)
    --open-epsilon-r <f>   ... the permittivity of an open backside (default 1.0)
    --thick                Finite-thickness surfaces, a top face, a bottom face and walls
    --thin                 One sheet per shape at its mid-height
    --max-edge <um>        Largest panel extent in micrometres (unrefined by default)
    --edge-grading <n>     Halvings of the cells next to a conductor edge (default 0)
    --max-cell <units>     Largest sheet cell in coordinate units (unrefined by default)
    --threshold <s>        Reduce at a time constant below s seconds (none by default)
    --temperature <C>      Scale every sheet and cut resistance of a layer with a temperature
                           coefficient to C degrees Celsius (as written by default)
    --frequency <Hz>       With --stratified: include the conductivity and dielectric loss
                           of the slabs at this frequency, a complex solve, windowed above
                           5792 panels; the SPICE and JSON outputs carry the conductances,
                           which --spef refuses. 0 is electrostatic, as without it
    --refine <n>           Also extract at n finer meshes, each with every cell cut in two along
                           each axis, and write the changes to --json, which it needs; the
                           files are of the finest
    --refine-target <f>    Refine until the largest change between the two finest meshes is no
                           more than the fraction f, or fail and write nothing
    --max-panels <n>       ... before a mesh of more than n panels is solved (default 32768)
    --windowed             Solve window by window even within the dense limit of 8192 panels
                           for electrostatics or 5792 for complex admittance
    --halo <um>            Distance within which metal enters a window (default 5; inf: all)
    --section <um>         Side of the tiles that divide a net into sections (default 10;
                           inf leaves each net whole)
    --threads <n>          Threads to solve the windows on (default 1, which starts no thread;
                           no more than windows; the files are the same at any count)
    --float-unnamed        Let every conductor that no net names and no pin bounds float in the
                           capacitance solve, as marked fill does; held at zero volts without it
    --design <name>        The design name of the SPEF file (default top, or the DEF design name)
    --subckt <name>        The subcircuit name (default extracted_rc)
    -h, --help             Print this help

EXAMPLE:
    pex --layout layout.json --structure structure.json --stackup process.toml \\
        --substrate-depth 4 --stratified --spef out.spef

EXIT STATUS:
    0  the files are written
    1  an input is refused, a window is above the dense panel limit, the solve fails or
       a file cannot be written, or a refinement target is not met
    2  the command line is wrong";

fn main() -> ExitCode {
    match run(env::args_os().skip(1).collect()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(fault) => {
            eprintln!("pex: {fault}");
            if fault.usage() {
                eprintln!("\n{USAGE}");
            }
            ExitCode::from(if fault.usage() { 2 } else { 1 })
        }
    }
}

/// The parsed command line: every option as given, `None` when absent.
#[derive(Default)]
struct Args {
    layout: Option<PathBuf>,
    stackup: Option<PathBuf>,
    structure: Option<PathBuf>,
    substrate_depth_um: Option<f64>,
    corners: Option<PathBuf>,
    corner: Option<String>,
    layer_map: Option<PathBuf>,
    cell: Option<String>,
    window: Option<String>,
    lef: Vec<PathBuf>,
    spef: Option<PathBuf>,
    spice: Option<PathBuf>,
    json: Option<PathBuf>,
    design: Option<String>,
    subckt: Option<String>,
    epsilon_r: Option<f64>,
    ground_plane: Option<f64>,
    stratified: bool,
    top_epsilon_r: Option<f64>,
    backside: Option<String>,
    open_epsilon_r: Option<f64>,
    surface: Option<SurfaceConvention>,
    max_edge: Option<f64>,
    edge_grading: Option<u32>,
    max_cell: Option<f64>,
    threshold: Option<f64>,
    temperature_c: Option<f64>,
    frequency_hz: Option<f64>,
    refine: Option<usize>,
    refine_target: Option<f64>,
    max_panels: Option<usize>,
    windowed: bool,
    halo: Option<f64>,
    section: Option<f64>,
    threads: Option<usize>,
    float_unnamed: bool,
}

/// The command line read one option at a time: `next` is the value of
/// `flag`, and a number or a path is refused as `Usage`.
struct Reader {
    args: Vec<OsString>,
    position: usize,
}

impl Reader {
    fn new(args: Vec<OsString>) -> Self {
        Self { args, position: 0 }
    }

    fn next(&mut self) -> Option<OsString> {
        let arg = self.args.get(self.position).cloned();
        if arg.is_some() {
            self.position += 1;
        }
        arg
    }

    fn value(&mut self, flag: &str) -> Result<String, Fault> {
        let value = self
            .next()
            .ok_or_else(|| Fault::Usage(format!("{flag} needs a value")))?;
        value
            .to_str()
            .map(str::to_owned)
            .ok_or_else(|| Fault::Usage(format!("{flag} needs a value in UTF-8")))
    }

    fn number(&mut self, flag: &str) -> Result<f64, Fault> {
        let text = self.value(flag)?;
        text.parse()
            .map_err(|_| Fault::Usage(format!("{flag} needs a number, got {text:?}")))
    }

    fn count(&mut self, flag: &str) -> Result<usize, Fault> {
        let text = self.value(flag)?;
        text.parse().ok().filter(|&count| count > 0).ok_or_else(|| {
            Fault::Usage(format!(
                "{flag} needs a whole number of 1 or more, got {text:?}"
            ))
        })
    }

    fn path(&mut self, flag: &str) -> Result<PathBuf, Fault> {
        self.next()
            .map(PathBuf::from)
            .ok_or_else(|| Fault::Usage(format!("{flag} needs a file")))
    }
}

/// Parses the options. `None` is a request for help.
fn parse(args: Vec<OsString>) -> Result<Option<Args>, Fault> {
    let mut parsed = Args::default();
    let mut reader = Reader::new(args);
    while let Some(arg) = reader.next() {
        let flag = arg
            .to_str()
            .ok_or_else(|| Fault::Usage("an option is not UTF-8".to_owned()))?
            .to_owned();
        match flag.as_str() {
            "-h" | "--help" => return Ok(None),
            "--layout" => parsed.layout = Some(reader.path(&flag)?),
            "--stackup" => parsed.stackup = Some(reader.path(&flag)?),
            "--structure" => parsed.structure = Some(reader.path(&flag)?),
            "--substrate-depth" => parsed.substrate_depth_um = Some(reader.number(&flag)?),
            "--corners" => parsed.corners = Some(reader.path(&flag)?),
            "--corner" => parsed.corner = Some(reader.value(&flag)?),
            "--layer-map" => parsed.layer_map = Some(reader.path(&flag)?),
            "--cell" => parsed.cell = Some(reader.value(&flag)?),
            "--window" => parsed.window = Some(reader.value(&flag)?),
            "--lef" => parsed.lef.push(reader.path(&flag)?),
            "--spef" => parsed.spef = Some(reader.path(&flag)?),
            "--spice" => parsed.spice = Some(reader.path(&flag)?),
            "--json" => parsed.json = Some(reader.path(&flag)?),
            "--design" => parsed.design = Some(reader.value(&flag)?),
            "--subckt" => parsed.subckt = Some(reader.value(&flag)?),
            "--epsilon-r" => parsed.epsilon_r = Some(reader.number(&flag)?),
            "--ground-plane" => parsed.ground_plane = Some(reader.number(&flag)?),
            "--stratified" => parsed.stratified = true,
            "--top-epsilon-r" => parsed.top_epsilon_r = Some(reader.number(&flag)?),
            "--backside" => parsed.backside = Some(reader.value(&flag)?),
            "--open-epsilon-r" => parsed.open_epsilon_r = Some(reader.number(&flag)?),
            "--thick" => parsed.surface = Some(SurfaceConvention::FiniteThickness),
            "--thin" => parsed.surface = Some(SurfaceConvention::ThinSheet),
            "--max-edge" => parsed.max_edge = Some(reader.number(&flag)?),
            "--edge-grading" => {
                let text = reader.value(&flag)?;
                parsed.edge_grading =
                    Some(text.parse().map_err(|_| {
                        Fault::Usage(format!("{flag} needs a count, got {text:?}"))
                    })?);
            }
            "--max-cell" => parsed.max_cell = Some(reader.number(&flag)?),
            "--threshold" => parsed.threshold = Some(reader.number(&flag)?),
            "--temperature" => parsed.temperature_c = Some(reader.number(&flag)?),
            "--frequency" => parsed.frequency_hz = Some(reader.number(&flag)?),
            "--refine" => parsed.refine = Some(reader.count(&flag)?),
            "--refine-target" => parsed.refine_target = Some(reader.number(&flag)?),
            "--max-panels" => parsed.max_panels = Some(reader.count(&flag)?),
            "--windowed" => parsed.windowed = true,
            "--halo" => parsed.halo = Some(reader.number(&flag)?),
            "--section" => parsed.section = Some(reader.number(&flag)?),
            "--threads" => parsed.threads = Some(reader.count(&flag)?),
            "--float-unnamed" => parsed.float_unnamed = true,
            _ => return Err(Fault::Usage(format!("unknown option {flag:?}"))),
        }
    }
    Ok(Some(parsed))
}

/// Why the command did not write its files.
enum Fault {
    /// The command line is wrong.
    Usage(String),
    Read {
        path: PathBuf,
        source: io::Error,
    },
    Stackup(StackupError),
    Structure(StructureError),
    Corner(CornerError),
    /// `--epsilon-r` with a corner that changes slabs it does not read.
    CornerDielectrics(String),
    Layout(serde_json::Error),
    Stream(&'static str, gds::Error),
    Oasis(oasis::Error),
    Lef(Box<def::Error>),
    Def(Box<def::Error>),
    LayerMapJson(serde_json::Error),
    LayerMapToml(toml::de::Error),
    Medium(SolveError),
    Extract(pipeline::Error),
    Spef(spef::Error),
    Spice(spice::Error),
    Json(serde_json::Error),
    Write {
        path: PathBuf,
        source: io::Error,
    },
}

impl Fault {
    fn usage(&self) -> bool {
        matches!(self, Self::Usage(_))
    }
}

impl fmt::Display for Fault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Usage(message) => write!(f, "{message}"),
            Self::Read { path, source } => write!(f, "cannot read {}: {source}", path.display()),
            Self::Stackup(error) => write!(f, "{error}"),
            Self::Structure(error) => write!(f, "{error}"),
            Self::Corner(error) => write!(f, "{error}"),
            Self::CornerDielectrics(corner) => write!(
                f,
                "corner `{corner}` has a `dielectrics` entry and --epsilon-r reads no slab of \
                 the stackup: use --stratified"
            ),
            Self::Layout(error) => write!(f, "the layout is not in its JSON form: {error}"),
            Self::Stream(format, error) => write!(f, "the {format} stream cannot be read: {error}"),
            Self::Oasis(error) => write!(f, "the OASIS stream cannot be read: {error}"),
            Self::Lef(error) => write!(f, "{error}"),
            Self::Def(error) => write!(f, "{error}"),
            Self::LayerMapJson(error) => {
                write!(f, "the layer map is not in its JSON form: {error}")
            }
            Self::LayerMapToml(error) => {
                write!(f, "the layer map is not in its TOML form: {error}")
            }
            Self::Medium(error) => write!(f, "the dielectric slabs are not a medium: {error}"),
            Self::Extract(error) => write!(f, "{error}"),
            Self::Spef(error) => {
                write!(f, "the SPEF file cannot be written: {error}")?;
                // Only a complex solve gives either.
                if matches!(
                    error,
                    spef::Error::ResistorToGround { .. } | spef::Error::ResistorBetweenNets { .. }
                ) {
                    write!(
                        f,
                        ". The substrate conductances of --frequency have no SPEF form: the \
                         --spice and --json outputs carry this network (drop --spef), and an \
                         extraction without --frequency gives a timing SPEF. Nothing was written"
                    )?;
                }
                Ok(())
            }
            Self::Spice(error) => write!(f, "the SPICE subcircuit cannot be written: {error}"),
            Self::Json(error) => write!(f, "the JSON summary cannot be written: {error}"),
            Self::Write { path, source } => {
                write!(f, "cannot write {}: {source}", path.display())
            }
        }
    }
}

fn read(path: &Path) -> Result<String, Fault> {
    fs::read_to_string(path).map_err(|source| Fault::Read {
        path: path.to_owned(),
        source,
    })
}

/// The stackup document at `path`: JSON or TOML by its extension.
fn stackup(path: &Path) -> Result<Stackup, Fault> {
    let text = read(path)?;
    match path.extension().and_then(|extension| extension.to_str()) {
        Some("json") => Stackup::from_json(&text),
        Some("toml") => Stackup::from_toml(&text),
        _ => {
            return Err(Fault::Usage(format!(
                "the stackup {} is neither a .json nor a .toml file",
                path.display()
            )));
        }
    }
    .map_err(Fault::Stackup)
}

/// The corner `--corner` picks of the file `--corners` names, when they are
/// given.
fn corner(args: &Args) -> Result<Option<Corner>, Fault> {
    let (path, name) = match (&args.corners, &args.corner) {
        (None, None) => return Ok(None),
        (Some(path), Some(name)) => (path, name),
        (Some(_), None) => return Err(Fault::Usage("--corners needs --corner".to_owned())),
        (None, Some(_)) => return Err(Fault::Usage("--corner needs --corners".to_owned())),
    };
    let load = match path.extension().and_then(|extension| extension.to_str()) {
        Some("json") => Corners::from_json,
        Some("toml") => Corners::from_toml,
        _ => {
            return Err(Fault::Usage(format!(
                "the corner file {} is neither a .json nor a .toml file",
                path.display()
            )));
        }
    };
    let corners = load(&read(path)?).map_err(Fault::Corner)?;
    let corner = corners.get(name).map_err(Fault::Corner)?;
    if args.epsilon_r.is_some() && !args.stratified && corner.changes_dielectrics() {
        return Err(Fault::CornerDielectrics(name.clone()));
    }
    Ok(Some(corner.clone()))
}

/// The layout of `--layout`, what was left out of it, and the name of
/// the design it names: a DEF names one.
struct Input {
    layout: Layout,
    warnings: Vec<String>,
    design: Option<String>,
}

/// Open the layout once. Sniff its signature before applying filename
/// rules, then the extension: GDSII, DEF, or the JSON form.
fn layout(
    path: &Path,
    stackup: &Stackup,
    map: Option<&Path>,
    cell: Option<&str>,
    window: Option<&str>,
    lef: &[PathBuf],
) -> Result<Input, Fault> {
    let read_error = |source| Fault::Read {
        path: path.to_owned(),
        source,
    };
    let mut file = fs::File::open(path).map_err(read_error)?;
    let mut bytes = Vec::new();
    let prefix = oasis::SIGNATURE.len();
    file.by_ref()
        .take(prefix as u64)
        .read_to_end(&mut bytes)
        .map_err(read_error)?;
    let oasis = oasis::is_oasis(&bytes);
    if oasis {
        let limit = oasis::FILE_LIMIT;
        if file.metadata().map_err(read_error)?.len() > limit as u64 {
            return Err(Fault::Oasis(oasis::Error::Limit {
                offset: 0,
                what: "stream bytes",
                limit: limit as u64,
            }));
        }
        file.take((limit + 1 - prefix) as u64)
            .read_to_end(&mut bytes)
            .map_err(read_error)?;
    } else {
        file.read_to_end(&mut bytes).map_err(read_error)?;
    }
    let extension = path.extension().and_then(|extension| extension.to_str());
    if !oasis && extension != Some("gds") {
        let stray = [
            ("--layer-map", map.is_some()),
            ("--cell", cell.is_some()),
            ("--window", window.is_some()),
        ]
        .into_iter()
        .find(|(_, given)| *given);
        if let Some((flag, _)) = stray {
            return Err(Fault::Usage(format!(
                "{flag} requires a GDSII or OASIS layout, got {}",
                path.display()
            )));
        }
        if extension == Some("def") {
            if lef.is_empty() {
                return Err(Fault::Usage(format!(
                    "a DEF layout needs its LEF library: --lef <file> for {}",
                    path.display()
                )));
            }
            let text = String::from_utf8(bytes)
                .map_err(|e| read_error(io::Error::new(io::ErrorKind::InvalidData, e)))?;
            return read_def(&text, stackup, lef);
        }
        if !lef.is_empty() {
            return Err(Fault::Usage(format!(
                "--lef requires a DEF layout, got {}",
                path.display()
            )));
        }
        let text = String::from_utf8(bytes)
            .map_err(|e| read_error(io::Error::new(io::ErrorKind::InvalidData, e)))?;
        return Layout::from_json(&text)
            .map(|layout| Input {
                layout,
                warnings: Vec::new(),
                design: None,
            })
            .map_err(Fault::Layout);
    }

    if !lef.is_empty() {
        return Err(Fault::Usage(format!(
            "--lef requires a DEF layout, got {}",
            path.display()
        )));
    }
    let mut map = match map {
        Some(path) => layer_map(path)?,
        None => LayerMap::default(),
    };
    if let Some(name) = cell {
        map.cell = Some(name.to_owned());
    }
    if let Some(text) = window {
        map.window_um = Some(parse_window(text)?);
    }
    let read = if oasis {
        oasis::Library::from_bytes(&bytes)
            .map_err(Fault::Oasis)?
            .read(stackup, &map)
            .map_err(|e| Fault::Stream("OASIS", e))?
    } else {
        Library::from_bytes(&bytes)
            .and_then(|lib| lib.read(stackup, &map))
            .map_err(|e| Fault::Stream("GDSII", e))?
    };
    Ok(Input {
        layout: read.layout,
        warnings: read.warnings.iter().map(ToString::to_string).collect(),
        design: None,
    })
}

/// A DEF design with the LEF library of the `--lef` files, the first the
/// technology and the others cells, against `stackup`: the layout, what
/// is left out, and the design's name.
fn read_def(text: &str, stackup: &Stackup, lef: &[PathBuf]) -> Result<Input, Fault> {
    let (first, cells) = lef.split_first().expect("--lef names at least one file");
    let mut library = LefLibrary::parse(&read(first)?).map_err(|e| Fault::Lef(Box::new(e)))?;
    for cells_file in cells {
        library
            .load_cells(&read(cells_file)?)
            .map_err(|e| Fault::Lef(Box::new(e)))?;
    }
    let design = Design::parse(text, &library).map_err(|e| Fault::Def(Box::new(e)))?;
    let read = design.read(stackup).map_err(|e| Fault::Def(Box::new(e)))?;
    Ok(Input {
        layout: read.layout,
        warnings: read.warnings.iter().map(ToString::to_string).collect(),
        design: Some(design.name().to_owned()),
    })
}

/// The layer map at `path`: JSON or TOML by its extension.
fn layer_map(path: &Path) -> Result<LayerMap, Fault> {
    let text = read(path)?;
    match path.extension().and_then(|extension| extension.to_str()) {
        Some("json") => LayerMap::from_json(&text).map_err(Fault::LayerMapJson),
        Some("toml") => LayerMap::from_toml(&text).map_err(Fault::LayerMapToml),
        _ => Err(Fault::Usage(format!(
            "the layer map {} is neither a .json nor a .toml file",
            path.display()
        ))),
    }
}

/// The window of `--window`, four numbers in micrometres.
fn parse_window(text: &str) -> Result<[f64; 4], Fault> {
    let wrong = || {
        Fault::Usage(format!(
            "--window needs four numbers x0,y0,x1,y1 in micrometres, got {text:?}"
        ))
    };
    let values: Vec<f64> = text
        .split(',')
        .map(|value| value.trim().parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| wrong())?;
    match values.as_slice() {
        [x0, y0, x1, y1] => Ok([*x0, *y0, *x1, *y1]),
        _ => Err(wrong()),
    }
}

/// The dielectric of the solve from the command line, resolved against
/// the stackup when it is stratified.
fn dielectric(args: &Args, stackup: &Stackup) -> Result<Dielectric, Fault> {
    match (args.stratified, args.epsilon_r) {
        (true, Some(_)) => Err(Fault::Usage(
            "--epsilon-r and --stratified give two dielectrics: one of them".to_owned(),
        )),
        (false, None) => Err(Fault::Usage(
            "the dielectric is needed: --epsilon-r <f> or --stratified".to_owned(),
        )),
        (false, Some(epsilon_r)) => {
            let stray = [
                ("--top-epsilon-r", args.top_epsilon_r.is_some()),
                ("--backside", args.backside.is_some()),
                ("--open-epsilon-r", args.open_epsilon_r.is_some()),
            ]
            .into_iter()
            .find(|(_, given)| *given)
            .map(|(flag, _)| flag);
            if let Some(flag) = stray {
                return Err(Fault::Usage(format!(
                    "{flag} goes with --stratified, not with --epsilon-r"
                )));
            }
            let boundary = match args.ground_plane {
                Some(z_um) => Boundary::GroundPlane { z_um },
                None => Boundary::Open,
            };
            Ok(Dielectric::Homogeneous(Medium {
                epsilon_r,
                boundary,
            }))
        }
        (true, None) => {
            if args.ground_plane.is_some() {
                return Err(Fault::Usage(
                    "--ground-plane goes with --epsilon-r; with --stratified the backside is \
                     --backside"
                        .to_owned(),
                ));
            }
            let backside = match args.backside.as_deref() {
                None | Some("ground") => Backside::Ground,
                Some("open") => Backside::Open {
                    epsilon_r: args.open_epsilon_r.unwrap_or(1.0),
                },
                Some(other) => {
                    return Err(Fault::Usage(format!(
                        "--backside is open or ground, not {other:?}"
                    )));
                }
            };
            let medium =
                StratifiedMedium::new(stackup, args.top_epsilon_r.unwrap_or(1.0), backside)
                    .map_err(Fault::Medium)?;
            Ok(Dielectric::Stratified(medium))
        }
    }
}

/// The options of the extraction from the command line over the
/// defaults; the design is `--design`, else `design`, the name the layout
/// gives, else the default.
fn options(args: &Args, design: Option<&str>) -> Options {
    let mut options = Options::default();
    if let Some(design) = args.design.as_deref().or(design) {
        options.design = design.to_owned();
    }
    if let Some(surface) = args.surface {
        options.surface = surface;
    }
    if let Some(max_edge_um) = args.max_edge {
        options.panels.max_edge_um = max_edge_um;
    }
    if let Some(edge_grading) = args.edge_grading {
        options.panels.edge_grading = edge_grading;
    }
    if let Some(max_cell) = args.max_cell {
        options.sheets.max_cell = max_cell;
    }
    if let Some(threshold_s) = args.threshold {
        options.threshold_s = threshold_s;
    }
    options.temperature_c = args.temperature_c;
    options.corner = args.corner.clone();
    options.frequency_hz = args.frequency_hz;
    options.windowed = args.windowed;
    if let Some(halo_um) = args.halo {
        options.windows.halo_um = halo_um;
    }
    if let Some(section_um) = args.section {
        options.windows.section_um = section_um;
    }
    if let Some(threads) = args.threads {
        options.windows.threads = threads;
    }
    options.float_unnamed = args.float_unnamed;
    options
}

/// The refinement the command line asks for, when it asks for one.
fn refinement(args: &Args) -> Result<Option<Refinement>, Fault> {
    let wrong = |message: &str| Err(Fault::Usage(message.to_owned()));
    if args.max_panels.is_some() && args.refine_target.is_none() {
        return wrong("--max-panels goes with --refine-target");
    }
    let goal = match (args.refine, args.refine_target) {
        (None, None) => return Ok(None),
        (Some(_), Some(_)) => return wrong("--refine and --refine-target: one of them"),
        (Some(meshes), None) => {
            if args.json.is_none() {
                return wrong("--refine needs --json, where its changes are written");
            }
            Goal::Meshes(u32::try_from(meshes).unwrap_or(u32::MAX))
        }
        (None, Some(change)) => {
            if !(change.is_finite() && change > 0.0) {
                return wrong("--refine-target needs a finite positive fraction");
            }
            Goal::Target {
                change,
                max_panels: args.max_panels.unwrap_or(DEFAULT_MAX_PANELS),
            }
        }
    };
    Ok(Some(Refinement::new(goal)))
}

fn run(args: Vec<OsString>) -> Result<(), Fault> {
    let Some(args) = parse(args)? else {
        println!("{USAGE}");
        return Ok(());
    };
    let missing = |flag: &str| Fault::Usage(format!("{flag} is needed"));
    let layout_path = args.layout.clone().ok_or_else(|| missing("--layout"))?;
    let stackup_path = args.stackup.clone().ok_or_else(|| missing("--stackup"))?;
    if args.substrate_depth_um.is_some() && args.structure.is_none() {
        return Err(Fault::Usage(
            "--substrate-depth needs --structure".to_owned(),
        ));
    }
    let outputs = [
        ("--spef", &args.spef),
        ("--spice", &args.spice),
        ("--json", &args.json),
    ];
    if outputs.iter().all(|(_, path)| path.is_none()) {
        return Err(Fault::Usage(
            "an output is needed: --spef, --spice or --json".to_owned(),
        ));
    }
    let mut named = vec![
        ("--layout", resolved_path(&layout_path)),
        ("--stackup", resolved_path(&stackup_path)),
    ];
    if let Some(path) = &args.corners {
        named.push(("--corners", resolved_path(path)));
    }
    if let Some(path) = &args.structure {
        named.push(("--structure", resolved_path(path)));
    }
    for path in &args.lef {
        named.push(("--lef", resolved_path(path)));
    }
    let map = args.layer_map.as_deref().map(|path| ("--layer-map", path));
    let outputs = outputs
        .into_iter()
        .filter_map(|(flag, path)| path.as_deref().map(|path| (flag, path)));
    for (flag, path) in map.into_iter().chain(outputs) {
        let resolved = resolved_path(path);
        if let Some((first, _)) = named.iter().find(|(_, other)| *other == resolved) {
            return Err(Fault::Usage(format!(
                "{flag} and {first} name the same file, {}: each is to be its own",
                path.display()
            )));
        }
        named.push((flag, resolved));
    }
    let refinement = refinement(&args)?;
    let native = stackup(&stackup_path)?;
    let (mut stackup, slab_names, mut material_layers) = match &args.structure {
        Some(path) => {
            let structure =
                Stackup::from_structure_file(&read(path)?, &native, args.substrate_depth_um)
                    .map_err(Fault::Structure)?;
            (
                structure.stackup,
                structure.layer_names,
                structure.non_conducting_material_layers,
            )
        }
        None => (native, Vec::new(), Vec::new()),
    };
    if let Some(corner) = corner(&args)? {
        stackup = corner.apply(&stackup).map_err(Fault::Corner)?;
        // A slab the corner makes conduct is not one to warn of.
        material_layers.retain(|layer| {
            !slab_names
                .iter()
                .zip(&stackup.dielectrics)
                .any(|(name, slab)| name == layer && slab.conductivity_s_per_m > 0.0)
        });
    }
    let input = layout(
        &layout_path,
        &stackup,
        args.layer_map.as_deref(),
        args.cell.as_deref(),
        args.window.as_deref(),
        &args.lef,
    )?;
    let layout = input.layout;
    let dielectric = dielectric(&args, &stackup)?;
    let options = options(&args, input.design.as_deref());
    let mut extraction = match &refinement {
        Some(refinement) => pipeline::refine(&layout, &stackup, &dielectric, &options, refinement),
        None => pipeline::extract(&layout, &stackup, &dielectric, &options),
    }
    .map_err(Fault::Extract)?;
    extraction.summary.warnings.extend(
        material_layers
            .into_iter()
            .map(|layer| pipeline::Warning::NonConductingMaterial { layer }),
    );
    for warning in &input.warnings {
        eprintln!("pex: warning: {warning}");
    }
    for warning in &extraction.summary.warnings {
        eprintln!("pex: warning: {}: {warning}", warning.code());
    }
    let floating = &extraction.summary.floating;
    if !floating.cut.is_empty() {
        eprintln!(
            "pex: warning: floating_cut: {} floating conductor{} a window held only in part, \
             eliminated through the panels inside it: {}; widen the halo to take them whole",
            floating.cut.len(),
            if floating.cut.len() == 1 { "" } else { "s" },
            floating
                .cut
                .iter()
                .map(|c| format!("`{c}`"))
                .collect::<Vec<_>>()
                .join(", ")
        );
    }

    let mut files = Vec::new();
    if let Some(path) = &args.spef {
        let text = extraction.spef().map_err(Fault::Spef)?;
        files.push((path.clone(), text));
    }
    if let Some(path) = &args.spice {
        let text = extraction
            .spice(args.subckt.as_deref().unwrap_or("extracted_rc"))
            .map_err(Fault::Spice)?;
        files.push((path.clone(), text));
    }
    if let Some(path) = &args.json {
        let text = extraction.json().map_err(Fault::Json)?;
        files.push((path.clone(), text));
    }
    publish(&files)
}

/// The file's resolved path, or a new output's name in its resolved parent.
fn resolved_path(path: &Path) -> PathBuf {
    if let Ok(resolved) = path.canonicalize() {
        return resolved;
    }
    if let (Some(parent), Some(name)) = (path.parent(), path.file_name()) {
        let parent = if parent.as_os_str().is_empty() {
            Path::new(".")
        } else {
            parent
        };
        if let Ok(parent) = parent.canonicalize() {
            return parent.join(name);
        }
    }
    // A missing or inaccessible parent will be diagnosed when opening the file.
    std::path::absolute(path).unwrap_or_else(|_| path.to_owned())
}

/// Writes the `files` through a staging file beside each, renamed into
/// place once every one is staged. A file that cannot be staged or renamed
/// into place leaves every existing file as it was: the destinations
/// already replaced are put back, and no staging file stays behind.
fn publish(files: &[(PathBuf, String)]) -> Result<(), Fault> {
    let beside = |path: &Path, index: usize, suffix: &str| {
        path.parent()
            .unwrap_or_else(|| Path::new(""))
            .join(format!(".pex-{}-{index}{suffix}", std::process::id()))
    };
    let fault = |path: &Path, source| Fault::Write {
        path: path.to_owned(),
        source,
    };
    let mut staged = Vec::with_capacity(files.len());
    let discard = |staged: &[(PathBuf, &PathBuf)]| {
        for (temp, _) in staged {
            let _ = fs::remove_file(temp);
        }
    };
    for (index, (path, text)) in files.iter().enumerate() {
        // Listed before it is written, so a partial write is discarded too.
        staged.push((beside(path, index, ".tmp"), path));
        if let Err(source) = fs::write(&staged[index].0, text) {
            discard(&staged);
            return Err(fault(path, source));
        }
    }
    let mut replaced = Vec::with_capacity(staged.len());
    for (index, (temp, path)) in staged.iter().enumerate() {
        let aside = beside(path, index, ".old.tmp");
        match replace(temp, path, &aside) {
            Ok(existed) => replaced.push((*path, existed.then_some(aside))),
            Err(source) => {
                for (path, aside) in replaced.iter().rev() {
                    // Best effort: an original that cannot be put back
                    // stays under its `.old.tmp` name rather than be lost.
                    let _ = match aside {
                        Some(aside) => fs::rename(aside, path),
                        None => fs::remove_file(path),
                    };
                }
                discard(&staged);
                return Err(fault(path, source));
            }
        }
    }
    for aside in replaced.into_iter().filter_map(|(_, aside)| aside) {
        let _ = fs::remove_file(aside);
    }
    Ok(())
}

/// Renames `temp` to `path`, first moving what is at `path` to `aside`, and
/// returns whether there was anything. On an error `path` is as it was.
fn replace(temp: &Path, path: &Path, aside: &Path) -> io::Result<bool> {
    let existed = match fs::symlink_metadata(path) {
        // A directory could be moved aside, but it is not an output.
        Ok(metadata) if metadata.is_dir() => {
            return Err(io::Error::other("it is a directory"));
        }
        Ok(_) => true,
        Err(error) if error.kind() == io::ErrorKind::NotFound => false,
        Err(error) => return Err(error),
    };
    if existed {
        fs::rename(path, aside)?;
    }
    if let Err(error) = fs::rename(temp, path) {
        if existed {
            let _ = fs::rename(aside, path);
        }
        return Err(error);
    }
    Ok(existed)
}
