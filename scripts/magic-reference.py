#!/usr/bin/env python3
"""Compares one extraction of a small SKY130 layout between Magic and `pex`.

    cargo build --release -p pex
    PDK_ROOT=$HOME/.ciel python3 scripts/magic-reference.py all --work /tmp/magic-compare
    python3 scripts/magic-reference.py table

The steps, each also a command of its own:

* `layout` writes `pex/tests/fixtures/magic-layout.gds` and `magic-map.json`,
  an original layout drawn here: an isolated line (`iso`), two coupled lines
  (`cpa`, `cpb`), a crossing (`xa` on met1, `xb` on met2), a met2 line over
  an li1 plate (`over`, `plate`) and a net through li1, mcon, met1, via and
  met2 (`stk`). Every net has two pins. It needs nothing but Python.
* `magic` runs Magic on that file, as an external program, with the
  technology file of the open sky130A PDK found under `$PDK_ROOT`. Its
  `SOURCES` or `.config/nodeinfo.json` identifies the open_pdks commit.
* `pex` runs the `pex` command on the same file with
  `pex/tests/fixtures/sky130-stackup.toml`, whose header cites the public
  source of every value.
* `table` prints the comparison of the committed numbers as Markdown.
* `short` does `layout`, `magic` and `pex` for the two couplings Magic and
  `pex` disagree on, cut down to two nets 1 um long (`magic-pair.gds`,
  `magic-crossing.gds`), and solves them with `pex` on refinement series
  of thick walls, from which `reference_value` takes the reference:

      PDK_ROOT=$HOME/.ciel python3 scripts/magic-reference.py short --work /tmp/magic-short

  The finest stratified level (176 panels) takes minutes on one core; four
  solves run at a time. `short-table` prints the committed results.

`magic` and `pex` record their numbers, settings and versions in
`pex/tests/fixtures/magic-reference.json`, which `pex/tests/magic.rs` reads;
the test runs neither this script nor Magic. Magic is used only through its
commands: nothing of its source or of the technology file is read or copied
here. See `pex/tests/magic.rs` for the model differences.
"""

import argparse
import concurrent.futures
import importlib.util
import json
import os
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
FIXTURES = ROOT / "pex/tests/fixtures"
GDS = FIXTURES / "magic-layout.gds"
MAP = FIXTURES / "magic-map.json"
STACKUP = FIXTURES / "sky130-stackup.toml"
REFERENCE = FIXTURES / "magic-reference.json"
_spec = importlib.util.spec_from_file_location("gds_fixture", HERE / "gds-fixture.py")
gds = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gds)

LI1, MET1, MET2 = (67, 20, "li1"), (68, 20, "met1"), (69, 20, "met2")
MCON, VIA = (67, 44), (68, 44)


def rect(layer, x0, y0, x1, y1):
    return (layer, (x0, y0, x1, y1))


# Rectangles in nanometres.
SHAPES = [
    # iso: one line with nothing beside it.
    rect(MET1, 0, 0, 10000, 200),
    # cpa, cpb: two lines side by side, 0.2 um apart.
    rect(MET1, 0, 10000, 10000, 10200),
    rect(MET1, 0, 10400, 10000, 10600),
    # xa (met1, along x) under xb (met2, along y).
    rect(MET1, 0, 20000, 10000, 20200),
    rect(MET2, 4900, 15100, 5100, 25100),
    # over (met2) across the plate (li1).
    rect(LI1, 2000, 30000, 8000, 32000),
    rect(MET2, 0, 30900, 10000, 31100),
    # stk: li1, mcon, met1, via, met2.
    rect(LI1, 0, 40000, 4200, 40300),
    rect(MET1, 3900, 40000, 7200, 40300),
    rect(MET2, 6900, 40000, 11000, 40300),
]
CUTS = [(MCON, 4050, 40150, 170), (VIA, 7050, 40150, 150)]
# Each pin: name, layer and its patch, `END` long, across one end of the net.
END = 100


def along_x(name, layer, x, y0, y1):
    x0, x1 = (x, x + END) if name.endswith("_a") else (x - END, x)
    return (name, layer, (x0, y0, x1, y1))


def along_y(name, layer, y, x0, x1):
    y0, y1 = (y, y + END) if name.endswith("_a") else (y - END, y)
    return (name, layer, (x0, y0, x1, y1))


PINS = [
    along_x("iso_a", MET1, 0, 0, 200), along_x("iso_b", MET1, 10000, 0, 200),
    along_x("cpa_a", MET1, 0, 10000, 10200), along_x("cpa_b", MET1, 10000, 10000, 10200),
    along_x("cpb_a", MET1, 0, 10400, 10600), along_x("cpb_b", MET1, 10000, 10400, 10600),
    along_x("xa_a", MET1, 0, 20000, 20200), along_x("xa_b", MET1, 10000, 20000, 20200),
    along_y("xb_a", MET2, 15100, 4900, 5100), along_y("xb_b", MET2, 25100, 4900, 5100),
    along_x("plate_a", LI1, 2000, 30000, 32000), along_x("plate_b", LI1, 8000, 30000, 32000),
    along_x("over_a", MET2, 0, 30900, 31100), along_x("over_b", MET2, 10000, 30900, 31100),
    along_x("stk_a", LI1, 0, 40000, 40300), along_x("stk_b", MET2, 11000, 40000, 40300),
]


def box(layer, datatype, x0, y0, x1, y1):
    return gds.boundary(layer, datatype, (x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0))


def short_cases(length=1000):
    """The two disputed couplings alone, `length` nm long."""
    mid = length // 2

    def x_line(name, y0):
        return [along_x(name + "_a", MET1, 0, y0, y0 + 200),
                along_x(name + "_b", MET1, length, y0, y0 + 200)]

    return {
        "pair": {
            "coupling": "cpa-cpb",
            "shapes": [rect(MET1, 0, 0, length, 200), rect(MET1, 0, 400, length, 600)],
            "pins": x_line("cpa", 0) + x_line("cpb", 400),
        },
        "crossing": {
            "coupling": "xa-xb",
            "shapes": [rect(MET1, 0, 0, length, 200),
                       rect(MET2, mid - 100, 100 - mid, mid + 100, 100 + mid)],
            "pins": x_line("xa", 0) + [
                along_y("xb_a", MET2, 100 - mid, mid - 100, mid + 100),
                along_y("xb_b", MET2, 100 + mid, mid - 100, mid + 100)],
        },
    }


def short_files(name):
    return FIXTURES / f"magic-{name}.gds", FIXTURES / f"magic-{name}-map.json"


def stream(shapes=SHAPES, cuts=CUTS, pins=PINS):
    elements = [box(l[0], l[1], *r) for l, r in shapes]
    for (layer, datatype), x, y, w in cuts:
        elements.append(box(layer, datatype, x - w // 2, y - w // 2, x + w // 2, y + w // 2))
    # For Magic: each pin's patch on the layer's pin datatype (16) with its
    # name (datatype 5) at the centre, which it reads as a port. `pex` takes
    # the same patches from its layer map and leaves both datatypes out.
    for name, layer, patch in pins:
        x0, y0, x1, y1 = patch
        elements.append(box(layer[0], 16, *patch))
        elements.append(gds.text(layer[0], 5, name, ((x0 + x1) // 2, (y0 + y1) // 2)))
    return (
        gds.int2(gds.HEADER, 600)
        + gds.int2(gds.BGNLIB, *([0] * 12))
        + gds.string(gds.LIBNAME, "magic")
        + gds.reals(gds.UNITS, 0.001, 1e-9)
        + gds.cell("COMPARE", *elements)
        + gds.record(gds.ENDLIB, gds.NO_DATA)
    )


def layer_map(pins=PINS):
    return {
        "vias": [
            {"via": 0, "gds_layer": 67, "gds_datatype": 44},
            {"via": 1, "gds_layer": 68, "gds_datatype": 44},
        ],
        "pins": [
            {"name": name, "kind": "port", "direction": "inout", "layer": layer[2],
             "min": list(patch[:2]), "max": list(patch[2:])}
            for name, layer, patch in pins
        ],
    }


TCL = """\
gds read magic-layout.gds
load COMPARE
select top cell
port makeall
extract do resistance
extract all
extresist threshold 0
extresist minresist 0
extresist mindelay 0
extresist simplify off
extresist extout on
extresist all
ext2spice cthresh 0
ext2spice rthresh 0
ext2spice extresist on
ext2spice -o r.spice
quit -noprompt
"""

# The `pex` runs: the options after the layout, the map and the stackup.
# `primary` is the one the test repeats.
COMMON = ["--max-cell", "500"]
STRATIFIED = ["--stratified", "--thin"]
UNIFORM = ["--epsilon-r", "3.9", "--ground-plane", "0"]


def mesh_options(max_edge, grading):
    return ["--max-edge", max_edge, "--edge-grading", grading]


RUNS = {
    "primary": STRATIFIED + mesh_options("0.5", "1"),
    "refined": STRATIFIED + mesh_options("0.25", "2"),
    "uniform_thin": UNIFORM + ["--thin"] + mesh_options("0.25", "1"),
    "uniform_thick": UNIFORM + ["--thick"] + mesh_options("0.25", "1"),
    "uniform_thick_refined": UNIFORM + ["--thick"] + mesh_options("0.25", "2"),
}


# The meshes of a short case, coarse to fine: the largest panel (um) and the
# halvings at the conductor edges. All are solved in a uniform dielectric,
# which is cheap; the first `THICK_LEVELS` also in the slabs of the stack.
SERIES = [("0.5", "0"), ("0.25", "0"), ("0.25", "1"), ("0.25", "2"),
          ("0.25", "3"), ("0.25", "4"), ("0.25", "5")]
THICK_LEVELS = 3
SHORT_RUNS = {
    "primary": RUNS["primary"],
    "thin": STRATIFIED + mesh_options("0.25", "4"),
    **{f"thick_{i}": ["--stratified", "--thick"] + mesh_options(*level)
       for i, level in enumerate(SERIES[:THICK_LEVELS])},
    **{f"uniform_{i}": UNIFORM + ["--thick"] + mesh_options(*level)
       for i, level in enumerate(SERIES)},
}


def write_layout():
    GDS.write_bytes(stream())
    MAP.write_text(json.dumps(layer_map(), indent=1) + "\n")


def net_of(port):
    return port.rsplit("_", 1)[0]


def pair(a, b):
    return "-".join(sorted((a, b)))


def output(command, **kwargs):
    done = subprocess.run(command, capture_output=True, text=True, **kwargs)
    if done.returncode != 0:
        sys.exit(f"{command[0]} failed:\n{done.stdout}{done.stderr}")
    return done.stdout + done.stderr


def open_pdks_commit(pdk):
    sources = pdk / "SOURCES"
    if sources.is_file():
        for line in sources.read_text().splitlines():
            match = re.fullmatch(r"open_pdks\s+([0-9a-fA-F]{40})", line.strip())
            if match:
                return match.group(1).lower()
    nodeinfo = pdk / ".config/nodeinfo.json"
    if nodeinfo.is_file():
        commit = json.loads(nodeinfo.read_text()).get("commit", {}).get("open_pdks")
        if isinstance(commit, str) and re.fullmatch(r"[0-9a-fA-F]{40}", commit):
            return commit.lower()
    raise ValueError(f"missing open_pdks commit in {sources} or {nodeinfo}")


def magic_numbers(ext, spice, pins=PINS):
    # Capacitances from the `.ext` file of `extract all`, in attofarads: a
    # `node` line holds a net's capacitance to the substrate, a `cap` line
    # one coupling. (With `extresist` on, the SPICE file's node capacitances
    # hold the couplings a second time, so they are not used.)
    scale = re.search(r"^scale \S+ (\S+) ", ext, re.M)
    if not scale or scale.group(1) != "1":
        raise ValueError("expected a Magic capacitance scale of 1 aF")
    ground, coupling = {}, {}
    for name, value in re.findall(r'^node "([^"]+)" \S+ (\S+)', ext, re.M):
        ground[net_of(name)] = float(value)
    for a, b, value in re.findall(r'^cap "([^"]+)" "([^"]+)" (\S+)', ext, re.M):
        key = pair(net_of(a), net_of(b))
        coupling[key] = coupling.get(key, 0.0) + float(value)

    # Resistances from the SPICE file with `extresist` on. Magic 8.3.683
    # writes the resistor of a two-port net once from each port: identical
    # cards are counted once.
    cards = [line.split()[1:] for line in spice.splitlines() if line.startswith("R")]
    resistance = {}
    for a, b, value in cards:
        net = net_of(a)
        if {a, b} != {net + "_a", net + "_b"}:
            raise ValueError(f"unexpected resistor ports {a} and {b}")
        ohm = float(value)
        if net in resistance and resistance[net] != ohm:
            raise ValueError(f"conflicting resistances for {net}: {resistance[net]} and {ohm}")
        resistance[net] = ohm
    expected = {net_of(name) for name, _, _ in pins}
    for quantity, values in [("ground capacitance", ground), ("resistance", resistance)]:
        if values.keys() != expected:
            raise ValueError(f"unexpected net coverage for {quantity}: "
                             f"missing {sorted(expected - values.keys())}, "
                             f"extra {sorted(values.keys() - expected)}")

    return {
        "resistor_cards": [" ".join(card) for card in cards],
        "ground_capacitance_af": dict(sorted(ground.items())),
        "coupling_capacitance_af": dict(sorted(coupling.items())),
        "resistance_ohm": dict(sorted(resistance.items())),
    }


def run_magic(work, layout=GDS, pins=PINS):
    pdk_root = pathlib.Path(os.environ.get("PDK_ROOT", pathlib.Path.home() / ".ciel")).resolve()
    pdk = pdk_root / "sky130A"
    rcfile = pdk / "libs.tech/magic/sky130A.magicrc"
    commit = open_pdks_commit(pdk)
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        sys.exit(f"{work} is not empty")
    # `TCL` reads the layout under the name of the whole one.
    (work / GDS.name).write_bytes(layout.read_bytes())
    command = ["magic", "-dnull", "-noconsole", "-rcfile", str(rcfile)]
    env = dict(os.environ, PDK_ROOT=str(pdk_root), PDKPATH=str(pdk))
    log = output(command, input=TCL, cwd=work, env=env, timeout=600)
    (work / "magic.log").write_text(log)
    technology = re.search(r'Using technology "sky130A", version (\S+)', log).group(1)
    return {
        "magic_version": output(["magic", "--version"]).strip(),
        "technology": "sky130A.tech of open_pdks, version " + technology,
        "open_pdks_commit": commit,
        "command": "magic -dnull -noconsole -rcfile $PDK_ROOT/sky130A/libs.tech/magic/sky130A.magicrc",
        "settings_tcl": TCL.splitlines(),
        **magic_numbers((work / "COMPARE.ext").read_text(), (work / "r.spice").read_text(), pins),
    }


def relative(path):
    return str(path.relative_to(ROOT))


def measured_net(net):
    """The fixture net of a summary entry, from its one resistance measurement.

    The measurement has to join that net's own two pins, as Magic's does.
    """
    measurements = net["resistance_ohm"]
    if len(measurements) != 1:
        raise ValueError(f"expected one resistance measurement for {net['name']}, "
                         f"found {len(measurements)}")
    a, b = measurements[0]["a"], measurements[0]["b"]
    this = net_of(a)
    if {a, b} != {this + "_a", this + "_b"}:
        raise ValueError(f"unexpected resistance endpoints {a} and {b}")
    return this


def pex_numbers(summary, pins=PINS):
    nets = {net["name"]: net for net in summary["nets"]}
    names = {name: measured_net(net) for name, net in nets.items()}
    expected = {net_of(name) for name, _, _ in pins}
    if sorted(names.values()) != sorted(expected):
        raise ValueError(f"unexpected net coverage: {sorted(names.values())}")
    ground, coupling, resistance = {}, {}, {}
    for name, net in nets.items():
        this = names[name]
        ground[this] = net["ground_capacitance_f"] * 1e18
        resistance[this] = net["resistance_ohm"][0]["ohm"]
        for other, farads in net["coupling_capacitance_f"].items():
            reverse = nets[other]["coupling_capacitance_f"].get(name)
            if reverse is None or reverse != farads:
                raise ValueError(f"nonreciprocal coupling {name} / {other}: {farads} and {reverse}")
            if name <= other:
                coupling[pair(this, names[other])] = farads * 1e18
    return {
        "panels": summary["panels"],
        "ground_capacitance_af": dict(sorted(ground.items())),
        "coupling_capacitance_af": dict(sorted(coupling.items())),
        "resistance_ohm": dict(sorted(resistance.items())),
    }


def solve(binary, work, name, options, layout=GDS, layer_map_file=MAP, pins=PINS):
    summary = work / f"pex-{name}.json"
    options = options + COMMON
    output([str(binary), "--layout", str(layout), "--layer-map", str(layer_map_file),
            "--stackup", str(STACKUP), "--json", str(summary)] + options)
    return {"options": " ".join(options), **pex_numbers(json.loads(summary.read_text()), pins)}


def pex_command(layout, layer_map_file):
    return (f"pex --layout {relative(layout)} --layer-map {relative(layer_map_file)} "
            f"--stackup {relative(STACKUP)} --json <summary> <options>")


def run_pex(binary, work):
    work.mkdir(parents=True, exist_ok=True)
    return {
        "command": pex_command(GDS, MAP),
        "runs": {name: solve(binary, work, name, options) for name, options in RUNS.items()},
    }


def extrapolate(values):
    """The limit of a series from its last two changes, taken as geometric."""
    first, last = values[-2] - values[-3], values[-1] - values[-2]
    ratio = last / first
    if not 0 < ratio < 1:
        raise ValueError(f"the series does not converge geometrically: {values}")
    return values[-1] + last * ratio / (1 - ratio), ratio


def reference_value(runs, coupling):
    """Thick walls in the slabs, taken to zero panel size.

    The stratified solve is too slow to refine until it converges. Its ratio
    to the solve in the uniform dielectric on the same mesh barely depends on
    the mesh, so the reference is that ratio, on the finest mesh solved both
    ways, times the limit of the uniform series. The last mesh of the series
    is left out of the extrapolation, as its control. The error is twice the
    extrapolation beyond the last mesh used, plus the spread of the ratio.
    """
    def value(run):
        return runs[run]["coupling_capacitance_af"][coupling]

    uniform = [value(f"uniform_{i}") for i in range(len(SERIES) - 1)]
    ratios = [value(f"thick_{i}") / value(f"uniform_{i}") for i in range(THICK_LEVELS)]
    limit, change_ratio = extrapolate(uniform)
    return {
        "coupling": coupling,
        "value_af": ratios[-1] * limit,
        "error_af": 2 * ratios[-1] * abs(limit - uniform[-1]) + limit * (max(ratios) - min(ratios)),
        "uniform_limit_af": limit,
        "uniform_change_ratio": change_ratio,
        "stratified_over_uniform": ratios,
    }


def run_short(binary, work):
    cases = {}
    for name, case in short_cases().items():
        layout, layer_map_file = short_files(name)
        pins = case["pins"]
        layout.write_bytes(stream(case["shapes"], [], pins))
        layer_map_file.write_text(json.dumps(layer_map(pins), indent=1) + "\n")
        cases[name] = {"magic": run_magic(work / f"magic-{name}", layout, pins)}
    # Each solve runs on one thread; four at a time.
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for name, case in short_cases().items():
            layout, layer_map_file = short_files(name)
            directory = work / f"pex-{name}"
            directory.mkdir(parents=True, exist_ok=True)
            cases[name]["pex"] = {
                "command": pex_command(layout, layer_map_file),
                "runs": {run: pool.submit(solve, binary, directory, run, options,
                                          layout, layer_map_file, case["pins"])
                         for run, options in SHORT_RUNS.items()},
            }
        for name, case in short_cases().items():
            runs = cases[name]["pex"]["runs"]
            runs.update({run: future.result() for run, future in list(runs.items())})
            cases[name]["reference"] = reference_value(runs, case["coupling"])
    return cases


def short_table():
    cases = json.loads(REFERENCE.read_text())["short"]
    print("| case | run | panels | coupling, aF | against the reference |")
    print("|---|---|---|---|---|")
    for name, case in cases.items():
        ref = case["reference"]
        key = ref["coupling"]
        print(f"| {name} | reference | | {ref['value_af']:.4g} ± {ref['error_af']:.2g} | |")
        rows = [("Magic", "", case["magic"])] + [
            (run, values["panels"], values) for run, values in case["pex"]["runs"].items()]
        for run, panels, values in rows:
            value = values["coupling_capacitance_af"][key]
            print(f"| {name} | {run} | {panels} | {value:.4g} | "
                  f"{difference(value, ref['value_af'])} |")


def total(values, net):
    return values["ground_capacitance_af"][net] + sum(
        v for k, v in values["coupling_capacitance_af"].items() if net in k.split("-")
    )


def difference(ours, theirs):
    if theirs is None:
        return "pex only"
    if ours is None:
        return "Magic only"
    return f"{100 * (ours - theirs) / theirs:+.1f} %"


def number(value):
    return "-" if value is None else f"{value:.4g}"


def table():
    reference = json.loads(REFERENCE.read_text())
    magic, runs = reference["magic"], reference["pex"]["runs"]
    primary, thick = runs["primary"], runs["uniform_thick"]
    rows = []
    nets = sorted(magic["ground_capacitance_af"])
    for net in nets:
        rows.append(("total C, aF", net, total(magic, net), total(primary, net), total(thick, net)))
    pairs = set(magic["coupling_capacitance_af"]) | set(primary["coupling_capacitance_af"])
    for key in sorted(pairs):
        rows.append(("coupling C, aF", key) + tuple(
            run["coupling_capacitance_af"].get(key) for run in (magic, primary, thick)))
    for net in nets:
        rows.append(("R, ohm", net) + tuple(
            run["resistance_ohm"][net] for run in (magic, primary, thick)))
    print("| quantity | net or pair | Magic | pex | pex - Magic | pex uniform thick | thick - Magic |")
    print("|---|---|---|---|---|---|---|")
    for quantity, name, theirs, ours, other in rows:
        print(f"| {quantity} | {name} | {number(theirs)} | {number(ours)} | "
              f"{difference(ours, theirs)} | {number(other)} | {difference(other, theirs)} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=["layout", "magic", "pex", "table", "all", "short", "short-table"])
    parser.add_argument("--work", type=pathlib.Path, help="an empty directory for the runs")
    parser.add_argument("--pex", type=pathlib.Path, default=ROOT / "target/release/pex")
    args = parser.parse_args()
    if args.step == "table":
        return table()
    if args.step == "short-table":
        return short_table()
    if args.step in ("layout", "all"):
        write_layout()
    if args.step == "layout":
        return
    if args.work is None:
        parser.error("--work is needed")
    reference = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {}
    if args.step == "short":
        reference["short"] = run_short(args.pex.resolve(), args.work)
    if args.step in ("magic", "all"):
        reference["magic"] = run_magic(args.work / "magic")
    if args.step in ("pex", "all"):
        reference["pex"] = run_pex(args.pex.resolve(), args.work / "pex")
    REFERENCE.write_text(json.dumps(reference, indent=1) + "\n")


if __name__ == "__main__":
    main()
