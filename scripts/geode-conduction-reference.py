#!/usr/bin/env python3
"""Regenerate the `geode-fem` conduction reference of `pex`.

Solves the resistance cases of `pex/tests/geode_conduction.rs`
with `geode conduction`, the direct-current conduction solve of geode-fem,
outside the test suite, and writes the fixture the test reads,
`pex/tests/fixtures/geode-conduction.json`. The test needs neither `geode`
nor a mesher; run this only to regenerate the fixture:

    scripts/geode-conduction-reference.py --geode .../geode \
        --work /tmp/pex-geode-conduction --oracle-check \
        --output pex/tests/fixtures/geode-conduction.json

Each sheet is a slab one element thick that `geode` solves in P1
tetrahedra: every kept hex of a structured grid is written here as six
tetrahedra about its long diagonal, in the MSH 4.1 format. For a trace
with slanted edges the grid is mapped onto the trace, so that its nodes
lie on the edges and no edge is meshed as steps. The terminals
are the tagged faces of the full-thickness end contacts, every other
exterior boundary insulating. The reference values are in ohms. The script
solves a straight bar first and refuses to continue unless every mesh reads
its sheet resistance times `L / W` within `BAR_TOLERANCE`. `--oracle-check`
refuses a `geode` that is not the commit the fixture was made with;
`--cases`, `--only` and `--keep` serve a partial run and are not used for
the committed fixture.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import time

# A copper-like sheet 0.5 um thick: R_sq = 1 / (sigma t) = 0.03 ohm per square.
R_SQ = 0.03
THICKNESS_UM = 0.5
SIGMA_S = 1.0 / (R_SQ * THICKNESS_UM * 1e-6)
UNIT_M = 1e-6

# The via: a square barrel of width VIA_W and height VIA_H between the two
# sheets, of conductivity SIGMA_V, so that its resistance H / (sigma w^2)
# is VIA_R ohm, comparable to the spreading resistance of a sheet.
VIA_W = 4.0
VIA_H = 1.0
VIA_R = 0.1
SIGMA_V = VIA_H * UNIT_M / (VIA_R * (VIA_W * UNIT_M) ** 2)
VIA_CENTRE = (30.0, 5.0)
FOOTPRINT = [VIA_CENTRE[0] - VIA_W / 2, VIA_CENTRE[1] - VIA_W / 2,
             VIA_CENTRE[0] + VIA_W / 2, VIA_CENTRE[1] + VIA_W / 2]
# The four walls of the footprint, as segments `[x0, y0, x1, y1]`.
LANDING = [
    [FOOTPRINT[0], FOOTPRINT[1], FOOTPRINT[2], FOOTPRINT[1]],
    [FOOTPRINT[2], FOOTPRINT[1], FOOTPRINT[2], FOOTPRINT[3]],
    [FOOTPRINT[2], FOOTPRINT[3], FOOTPRINT[0], FOOTPRINT[3]],
    [FOOTPRINT[0], FOOTPRINT[3], FOOTPRINT[0], FOOTPRINT[1]],
]

# The via array: two rows of three square cuts of width CUT_W, each a
# barrel of height VIA_H and resistance CUT_R.
CUT_W = 2.0
CUT_R = 0.05
SIGMA_CUT = VIA_H * UNIT_M / (CUT_R * (CUT_W * UNIT_M) ** 2)
CUT_CENTRES = [(x, y) for y in (3.0, 7.0) for x in (24.0, 28.0, 32.0)]

# Relative tolerance of the straight-bar check of the reference method.
BAR_TOLERANCE = 1e-9

# The meshes of the uniform cases, coarse to fine: `n` cells per micrometre
# in the plane of the sheet, one cell through its thickness.
MESHES = [
    {"name": "coarse", "n": 1},
    {"name": "medium", "n": 2},
    {"name": "fine", "n": 4},
    {"name": "finer", "n": 8},
    {"name": "finest", "n": 16},
]

# The hexahedron about its long diagonal: bottom 0 1 2 3, top 4 5 6 7.
TETS = ([0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6],
        [0, 5, 1, 6])
EPS = 1e-9


def terminal(name, segments, plane=None):
    """A Dirichlet terminal: the faces whose nodes all lie on one of the
    in-plane `segments` and, for a barrel end face, on its `plane`."""
    return {"name": name, "segments": segments, "plane": plane}


def end(x0, y0, x1, y1):
    return [[x0, y0, x1, y1]]


def bar():
    """A 20 um by 5 um bar: 4 squares, full-width end contacts."""
    return {
        "name": "bar",
        "description": "a 20 um by 5 um bar with full-width end contacts",
        "shape": "rectangle",
        "extent": [0.0, 0.0, 20.0, 5.0],
        "holes": [],
        "terminals": [terminal("a", end(0.0, 0.0, 0.0, 5.0)),
                      terminal("b", end(20.0, 0.0, 20.0, 5.0))],
        "squares": 4.0,
    }


def bend():
    """The 90 degree bend of the resistance tests: legs 60 um long, 10 wide."""
    return {
        "name": "bend",
        "description": "a 90 degree bend of legs 60 um long and 10 um wide, outer "
                       "corner at (60, 0) and inner corner at (50, 10); terminal a "
                       "is the full-width left end and terminal b the full-width top end",
        "shape": "bend",
        "outline": [[0.0, 0.0], [60.0, 0.0], [60.0, 60.0], [50.0, 60.0],
                    [50.0, 10.0], [0.0, 10.0]],
        "extent": [0.0, 0.0, 60.0, 60.0],
        "holes": [],
        "terminals": [terminal("a", end(0.0, 0.0, 0.0, 10.0)),
                      terminal("b", end(50.0, 60.0, 60.0, 60.0))],
    }


def slotted():
    """The slotted strap of the resistance tests: 40 by 10, two 20 by 1 slots."""
    return {
        "name": "slotted",
        "description": "a 40 um by 10 um plate with two 20 um by 1 um slots from "
                       "x = 10 to x = 30, at y in [3, 4] and y in [6, 7]; full-width "
                       "end contacts a (x = 0) and b (x = 40)",
        "shape": "rectangle",
        "extent": [0.0, 0.0, 40.0, 10.0],
        "holes": [[10.0, 3.0, 30.0, 4.0], [10.0, 6.0, 30.0, 7.0]],
        "terminals": [terminal("a", end(0.0, 0.0, 0.0, 10.0)),
                      terminal("b", end(40.0, 0.0, 40.0, 10.0))],
    }


def via():
    """Two strips joined by one via, solved as the three two-terminal
    problems the equipotential-landing model is made of."""
    return {
        "name": "via",
        "description": "two 10 um wide strips, the lower from x = 0 to 40 with "
                       "terminal a at x = 0 and the upper from x = 20 to 60 with "
                       "terminal b at x = 60, joined by one via: a 4 um square "
                       "footprint at (30, 5) held at the landing potential in each "
                       "strip, and a barrel of height 1 um between the two landings",
        "footprint": FOOTPRINT,
        "cut_width_um": VIA_W,
        "cut_height_um": VIA_H,
        "sigma_via_s_m": SIGMA_V,
        "cut_resistance_ohm": VIA_R,
        "parts": [
            {
                "name": "lower",
                "description": "the lower strip from terminal a to the landing",
                "shape": "rectangle",
                "extent": [0.0, 0.0, 40.0, 10.0],
                "holes": [FOOTPRINT],
                "terminals": [terminal("a", end(0.0, 0.0, 0.0, 10.0)),
                              terminal("landing", LANDING)],
            },
            {
                "name": "barrel",
                "description": "the barrel between its two equipotential end faces",
                "shape": "rectangle",
                "extent": FOOTPRINT,
                "height": VIA_H,
                "sigma_s_m": SIGMA_V,
                "terminals": [terminal("lower_landing", LANDING, "z0"),
                              terminal("upper_landing", LANDING, "z1")],
            },
            {
                "name": "upper",
                "description": "the upper strip from the landing to terminal b",
                "shape": "rectangle",
                "extent": [20.0, 0.0, 60.0, 10.0],
                "holes": [FOOTPRINT],
                "terminals": [terminal("landing", LANDING),
                              terminal("b", end(60.0, 0.0, 60.0, 10.0))],
            },
        ],
    }


def box_of(centre, width):
    x, y = centre
    half = width / 2
    return [x - half, y - half, x + half, y + half]


def walls(box):
    x0, y0, x1, y1 = box
    return [[x0, y0, x1, y0], [x1, y0, x1, y1], [x1, y1, x0, y1], [x0, y1, x0, y0]]


def via_array():
    """A strip fed from its left end, a 2 by 3 array of cuts, and a sheet
    that leaves at right angles, so that no two cuts are images of each
    other."""
    boxes = [box_of(c, CUT_W) for c in CUT_CENTRES]
    return {
        "name": "via-array",
        "description": "a lower strip from x = 20 to 36, y = 0 to 10, with terminal a "
                       "at x = 20, and an upper sheet from x = 22 to 34, y = 0 to 16, "
                       "with terminal b at y = 16, joined by six cuts in two rows of "
                       "three: each a 2 um square footprint held at its own landing "
                       "potential in each sheet, and a barrel of height 1 um between "
                       "its two landings",
        "cut_centres": CUT_CENTRES,
        "cut_width_um": CUT_W,
        "cut_height_um": VIA_H,
        "sigma_via_s_m": SIGMA_CUT,
        "cut_resistance_ohm": CUT_R,
        "parts": [
            {
                "name": "lower",
                "description": "the lower strip: terminal a and the six landings",
                "shape": "rectangle",
                "extent": [20.0, 0.0, 36.0, 10.0],
                "holes": boxes,
                "terminals": [terminal("a", end(20.0, 0.0, 20.0, 10.0))]
                             + [terminal(f"l{i}", walls(b)) for i, b in enumerate(boxes)],
            },
            {
                "name": "barrel",
                "description": "one of the six equal barrels",
                "shape": "rectangle",
                "extent": boxes[0],
                "height": VIA_H,
                "sigma_s_m": SIGMA_CUT,
                "terminals": [terminal("lower_landing", walls(boxes[0]), "z0"),
                              terminal("upper_landing", walls(boxes[0]), "z1")],
            },
            {
                "name": "upper",
                "description": "the upper sheet: the six landings and terminal b",
                "shape": "rectangle",
                "extent": [22.0, 0.0, 34.0, 16.0],
                "holes": boxes,
                "terminals": [terminal(f"u{i}", walls(b)) for i, b in enumerate(boxes)]
                             + [terminal("b", end(22.0, 16.0, 34.0, 16.0))],
            },
        ],
    }


def band(name, description, lower, upper, across):
    """A trace between two polylines `y(x)`, with end contacts `a` and `b`
    across its ends and `across` cells per um of `across_um` between them."""
    return {
        "name": name,
        "description": description,
        "shape": "band",
        "lower": lower,
        "upper": upper,
        "across_um": across,
        "extent": [lower[0][0], min(y for _, y in lower),
                   lower[-1][0], max(y for _, y in upper)],
        "holes": [],
        "terminals": [
            terminal("a", end(lower[0][0], lower[0][1], upper[0][0], upper[0][1])),
            terminal("b", end(lower[-1][0], lower[-1][1], upper[-1][0], upper[-1][1])),
        ],
    }


def taper():
    """The tapered trace of the resistance tests: 4 um to 10 um over 24 um."""
    return band("taper",
                "a trace 24 um long, symmetric about y = 0, widening from 4 um to "
                "10 um, with full-width end contacts a (x = 0) and b (x = 24)",
                [[0.0, -2.0], [24.0, -5.0]], [[0.0, 2.0], [24.0, 5.0]], 8.0)


def oblique():
    """A jog at atan(3/4), 36.87 degrees, between two horizontal leads."""
    lower = [[0.0, 0.0], [10.0, 0.0], [30.0, 15.0], [40.0, 15.0]]
    return band("oblique",
                "a trace of two horizontal leads 10 um long and 5 um wide joined by "
                "a segment rising 15 um over 20 um, at atan(3/4) = 36.87 degrees, "
                "5 um tall and so 4 um wide, with full-width end contacts a (x = 0) "
                "and b (x = 40)",
                lower, [[x, y + 5.0] for x, y in lower], 5.0)


CASES = [bar, bend, slotted, via, via_array, taper, oblique]


def along(polyline, x):
    """The height of an x-monotone polyline at `x`."""
    for (x0, y0), (x1, y1) in zip(polyline, polyline[1:]):
        if x0 - EPS <= x <= x1 + EPS:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    raise ValueError(f"x = {x} is off the polyline {polyline}")


def inside(point, box):
    x, y = point
    return box[0] < x < box[2] and box[1] < y < box[3]


def carries_metal(part, centre):
    """Whether the cell of centre `(x, y)` carries metal: inside the extent,
    outside every hole, and inside the bend where there is one."""
    (x, y), (x0, y0, x1, y1) = centre, part["extent"]
    if not (x0 <= x <= x1 and y0 <= y <= y1):
        return False
    if any(inside(centre, hole) for hole in part.get("holes", [])):
        return False
    if part["shape"] == "bend":
        return y <= 10.0 + EPS or x >= 50.0 - EPS
    return True


def on_segment(point, segment):
    """Whether `point` lies on the axis-aligned `segment`, either way round."""
    x0, y0, x1, y1 = segment
    if x0 == x1:
        return (abs(point[0] - x0) < EPS
                and min(y0, y1) - EPS <= point[1] <= max(y0, y1) + EPS)
    return (abs(point[1] - y0) < EPS
            and min(x0, x1) - EPS <= point[0] <= max(x0, x1) + EPS)


def in_footprint(point, segments):
    xs = [s[0] for s in segments] + [s[2] for s in segments]
    ys = [s[1] for s in segments] + [s[3] for s in segments]
    return (min(xs) - EPS <= point[0] <= max(xs) + EPS
            and min(ys) - EPS <= point[1] <= max(ys) + EPS)


def terminal_face(points, term, height):
    """Whether a boundary face of the given node positions belongs to `term`:
    every node on the plane of a barrel end and within its footprint, or
    every node on one of its in-plane segments."""
    if term["plane"] is not None:
        z = 0.0 if term["plane"] == "z0" else height
        return all(abs(p[2] - z) < EPS and in_footprint(p, term["segments"])
                   for p in points)
    return any(all(on_segment(p, s) for p in points) for s in term["segments"])


def mesh(part, n):
    """The structured tetrahedral mesh of one part at `n` cells per um in
    the plane and one cell through its thickness: the nodes, the tets, and
    the boundary faces of every terminal. A band is meshed by mapping each
    column of the grid onto the span between its two edges."""
    x0, y0, x1, y1 = part["extent"]
    height = part.get("height", THICKNESS_UM)
    h = 1.0 / n
    band_part = part["shape"] == "band"
    nx = int(round((x1 - x0) * n))
    ny = int(round((part["across_um"] if band_part else y1 - y0) * n))
    xs = [x0 + i * h for i in range(nx + 1)]
    ys = [y0 + j * h for j in range(ny + 1)]
    zs = [0.0, height]
    if band_part:
        # Every vertex of an edge is a grid column, so the mesh follows it.
        for x, _ in part["lower"] + part["upper"]:
            assert any(abs(x - column) < EPS for column in xs), (part["name"], x)

    def node(i, j, k):
        return i + j * (nx + 1) + k * (nx + 1) * (ny + 1)

    used, tets = set(), []
    for j in range(ny):
        for i in range(nx):
            if not band_part and not carries_metal(
                    part, ((xs[i] + xs[i + 1]) / 2, (ys[j] + ys[j + 1]) / 2)):
                continue
            c = [node(i, j, 0), node(i + 1, j, 0), node(i + 1, j + 1, 0), node(i, j + 1, 0),
                 node(i, j, 1), node(i + 1, j, 1), node(i + 1, j + 1, 1), node(i, j + 1, 1)]
            for tet in TETS:
                tets.append([c[v] for v in tet])
            used.update(c)
    used = sorted(used)
    remap = {old: new for new, old in enumerate(used)}
    nodes = []
    for old in used:
        k, rest = divmod(old, (nx + 1) * (ny + 1))
        j, i = divmod(rest, nx + 1)
        if band_part:
            low, high = along(part["lower"], xs[i]), along(part["upper"], xs[i])
            nodes.append([xs[i], low + (high - low) * j / ny, zs[k]])
        else:
            nodes.append([xs[i], ys[j], zs[k]])
    tets = [[remap[v] for v in tet] for tet in tets]

    counts = {}
    for tet in tets:
        for face in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            key = tuple(sorted(tet[v] for v in face))
            counts[key] = counts.get(key, 0) + 1
    boundary = [face for face, count in counts.items() if count == 1]

    faces = {}
    for term in part["terminals"]:
        selected = [face for face in boundary
                    if terminal_face([nodes[v] for v in face], term, height)]
        assert selected, f"{part['name']}: terminal {term['name']} has no face"
        faces[term["name"]] = selected
    return nodes, tets, faces


def write_msh(path, part, nodes, tets, faces):
    """Write MSH 4.1 with one material volume and one surface per terminal.

    Each entity uses the same tag as its physical group.
    """
    surfaces = [(11 + i, term["name"], faces[term["name"]])
                for i, term in enumerate(part["terminals"])]
    material = 1
    lines = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames",
             str(len(surfaces) + 1)]
    lines += [f'2 {tag} "{name}"' for tag, name, _ in surfaces]
    lines.append(f'3 {material} "{part["name"]}"')
    lines += ["$EndPhysicalNames", "$Entities", f"0 0 {len(surfaces)} 1"]

    def bounds(points):
        axes = tuple(zip(*points))
        return " ".join(str(limit(axis)) for limit in (min, max) for axis in axes)

    for tag, _, triangles in surfaces:
        box = bounds(nodes[v] for tri in triangles for v in tri)
        lines.append(f"{tag} {box} 1 {tag} 0")
    boundary = " ".join(str(tag) for tag, _, _ in surfaces)
    lines.append(f"{material} {bounds(nodes)} 1 {material} {len(surfaces)} {boundary}")
    lines += ["$EndEntities", "$Nodes", f"1 {len(nodes)} 1 {len(nodes)}",
              f"3 {material} 0 {len(nodes)}"]
    lines += [str(i) for i in range(1, len(nodes) + 1)]
    lines += [" ".join(f"{v:.17e}" for v in p) for p in nodes]
    n_elements = sum(len(f) for _, _, f in surfaces) + len(tets)
    lines += ["$EndNodes", "$Elements", f"{len(surfaces) + 1} {n_elements} 1 {n_elements}"]
    element = 1
    for tag, _, tris in surfaces:
        lines.append(f"2 {tag} 2 {len(tris)}")
        for tri in tris:
            lines.append(f"{element} {tri[0] + 1} {tri[1] + 1} {tri[2] + 1}")
            element += 1
    lines.append(f"3 {material} 4 {len(tets)}")
    for cell in tets:
        lines.append(f"{element} {cell[0] + 1} {cell[1] + 1} {cell[2] + 1} {cell[3] + 1}")
        element += 1
    lines.append("$EndElements")
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


def run(command):
    started = time.time()
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        sys.stderr.write(" ".join(command) + "\n" + result.stdout + result.stderr)
        sys.exit(f"{command[0]} failed with status {result.returncode}")
    return time.time() - started


def solve_part(case_name, part, geode, work, threads, only=None, keep=False):
    """Every mesh of one part: write the mesh and the spec, solve, and keep
    the two-terminal resistance."""
    runs = []
    for size in MESHES:
        stem = f"{case_name}-{part['name']}-{size['name']}"
        if only and stem not in only:
            continue
        directory = os.path.join(work, stem)
        # Only the invocation that creates this directory may write or remove it.
        os.mkdir(directory)
        msh = os.path.join(directory, "mesh.msh")
        nodes, tets, faces = mesh(part, size["n"])
        write_msh(msh, part, nodes, tets, faces)
        spec = {
            "schema_version": 1,
            "mesh": {"path": msh, "length_unit_m": UNIT_M},
            "materials": [{"physical_group": part["name"],
                           "conductivity_s_m": part.get("sigma_s_m", SIGMA_S)}],
            "conduction": {"terminals": [term["name"] for term in part["terminals"]]},
        }
        spec_path = os.path.join(directory, "spec.json")
        with open(spec_path, "w") as handle:
            json.dump(spec, handle, indent=1)
        report_path = os.path.join(directory, "report.json")
        elapsed = run([geode, "conduction", spec_path, "-o", report_path,
                       "--threads", str(threads)])
        with open(report_path) as handle:
            report = json.load(handle)
        if report["status"] != "ok":
            sys.exit(f"{stem}: {report['status']}")
        if report["max_rel_asymmetry"] > 1e-9 or report["max_rel_row_sum"] > 1e-9:
            sys.exit(f"{stem}: asymmetry {report['max_rel_asymmetry']}, "
                     f"row sum {report['max_rel_row_sum']}")
        runs.append({
            "mesh": size["name"],
            "cells_per_um": size["n"],
            "n_nodes": report["mesh"]["n_nodes"],
            "n_tets": report["mesh"]["n_tets"],
            "n_dof": report["conduction"]["n_dof"],
            "terminals": report["terminals"],
            "g_siemens": report["g_siemens"],
            # `geode` reports a resistance for two terminals only.
            "resistance_ohm": report.get("resistance_ohm"),
            "max_rel_asymmetry": report["max_rel_asymmetry"],
            "max_rel_row_sum": report["max_rel_row_sum"],
            "max_rel_residual": report["solver"]["max_rel_residual"],
            "mesh_sha256": report["mesh"]["sha256"],
            "wall_time_s": round(elapsed, 2),
        })
        print(stem, report["conduction"]["n_dof"], report.get("resistance_ohm"), flush=True)
        if not keep:
            shutil.rmtree(directory)
    return runs


def bar_check(runs):
    """The straight-bar check of the reference method: every mesh reads
    `R_sq L / W` within `BAR_TOLERANCE`, relative."""
    expected = R_SQ * 4.0
    errors = [abs(run["resistance_ohm"] / expected - 1.0) for run in runs]
    if any(error > BAR_TOLERANCE for error in errors):
        sys.exit(f"the straight bar reads {max(errors):.3e} off R_sq L / W, "
                 f"above {BAR_TOLERANCE:.0e}")
    return {"expected_ohm": expected, "squares": 4.0, "length_um": 20.0,
            "width_um": 5.0, "relative_errors": errors, "tolerance": BAR_TOLERANCE}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geode", default=os.environ.get("GEODE", "geode"))
    parser.add_argument("--work", required=True,
                        help="parent of the mesh directories (each run directory must be new)")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--cases", nargs="*", help="cases to solve (default: all)")
    parser.add_argument("--only", nargs="*", help="run stems to solve (default: all)")
    parser.add_argument("--output", help="write the fixture here (default: print it)")
    parser.add_argument("--keep", action="store_true", help="keep every mesh and spec")
    parser.add_argument("--oracle-check", action="store_true",
                        help="fail unless `geode --version` reports the pinned oracle")
    args = parser.parse_args()

    version = subprocess.run([args.geode, "--version"], capture_output=True, text=True)
    version = version.stdout.strip()
    match = version.split("(")[-1].rstrip(")")
    if args.oracle_check and version != f"geode {ORACLE['version']} ({ORACLE['git_sha']})":
        sys.exit(f"oracle is {version!r}, the fixture was made with {ORACLE}")
    # `geode` reads the mesh path of a spec against the spec's directory.
    args.work = os.path.abspath(args.work)
    os.makedirs(args.work, exist_ok=True)

    fixture = {
        "schema_version": 1,
        "oracle": dict(ORACLE, git_sha=match, version_reported=version),
        "units": {"length": "um", "resistance": "ohm", "conductance": "S",
                  "conductivity": "S/m"},
        "method": {
            "element": "p1_tet",
            "sheet_resistance_ohm_per_sq": R_SQ,
            "sheet_thickness_um": THICKNESS_UM,
            "sigma_sheet_s_m": SIGMA_S,
            "cells_through_thickness": 1,
            "terminals": "Dirichlet over the tagged faces of a full-thickness end "
                         "contact, or of the four walls of each via footprint",
            "slanted_edges": "the structured grid is mapped onto the trace, nodes "
                             "on its edges",
            "other_boundaries": "insulating",
            "tets_per_hex": 6,
        },
        "meshes": MESHES,
        "cases": [],
    }
    for make in CASES:
        case = make()
        if args.cases and case["name"] not in args.cases:
            continue
        if "parts" in case:
            for part in case["parts"]:
                part["runs"] = solve_part(case["name"], part, args.geode, args.work,
                                          args.threads, args.only, args.keep)
        else:
            case["runs"] = solve_part(case["name"], case, args.geode, args.work,
                                      args.threads, args.only, args.keep)
        if case["name"] == "bar":
            case["check"] = bar_check(case["runs"])
        fixture["cases"].append(case)
    text = json.dumps(fixture, indent=1) + "\n"
    if args.output:
        with open(args.output, "w") as handle:
            handle.write(text)
    else:
        sys.stdout.write(text)


ORACLE = {
    "program": "geode",
    "repository": "https://github.com/2AMLogic/geode-fem",
    "version": "0.10.0",
    "git_sha": "c41377e32136",
    "commit": "c41377e32136cf2d55d6d9575d8a27e8487786dd",
    "commands": [
        "geode conduction <spec.json> --threads 2 -o <report.json>",
    ],
    "command": "scripts/geode-conduction-reference.py --geode geode --work <dir> "
               "--oracle-check --output pex/tests/fixtures/geode-conduction.json",
}

if __name__ == "__main__":
    main()
