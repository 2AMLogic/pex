#!/usr/bin/env python3
"""Regenerate the `geode-fem` admittance reference of `pex`.

Solves the cases of `pex/tests/geode_admittance.rs` with `geode eqs`, the
electro-quasi-static small-signal solve of geode-fem, outside the test
suite, and writes the fixture the test reads,
`pex/tests/fixtures/geode-admittance.json`. The test needs neither `geode`
nor a mesher; run this only to regenerate the fixture:

    scripts/geode-admittance-reference.py --geode .../geode --gmsh .../gmsh \
        --work /tmp/pex-geode-admittance --oracle-check \
        --output pex/tests/fixtures/geode-admittance.json

Every case is thick conductors in oxide above a slab of conductive silicon.
`geode mesh` meshes the box, and the starter spec it writes is turned into
an `eqs` spec: the silicon gets its conductivity, every conductor is a
terminal, and the reference is one more terminal held at zero, whose row
and column are dropped. Lengths are micrometres, conductances siemens,
capacitances farads. `--oracle-check` refuses a `geode` that is not the
commit the fixture was made with. The finest solves take up to about 23 GB
of memory and, on a loaded host, tens of minutes each, with a direct LU.
`--cases` solves a subset, and the `cases` of several such outputs may be
joined into one fixture; `--only` and `--keep` serve debugging.
Without `--output`, stdout contains the fixture alone. Progress goes to stderr.
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

OXIDE = 3.9
SILICON = 11.9
AIR = 1.0
# The silicon fills `0 <= z <= SILICON_UM`, the oxide everything above it.
SILICON_UM = 4.0
EPSILON_0 = 8.8541878128e-12

WIRE_Z = [4.5, 5.0]
TRACE = {"trace": [0.0, 0.0, 10.0, 1.0] + WIRE_Z}
PAIR = {"left": [0.0, 0.0, 10.0, 1.0] + WIRE_Z,
        "right": [0.0, 2.0, 10.0, 3.0] + WIRE_Z}

# `knee_hz` is the pole `f_p = sigma / (2 pi (eps_si + eps_ox d_si / d_ox))`
# of the plane-parallel stack of the oxide under the wires (`d_ox` 0.5 um) on
# the silicon (`d_si` 4 um). Each case is solved well below it, at it and
# well above it.
FACTORS = [0.01, 1.0, 100.0]


def knee_hz(sigma):
    capacitive = EPSILON_0 * (SILICON + OXIDE * SILICON_UM / (WIRE_Z[0] - SILICON_UM))
    return sigma / (2.0 * 3.141592653589793 * capacitive)


# The meshes, coarse to fine: `size` is the target on the conductors and
# within `NEAR` of them. Every other size of a mesh is a fixed multiple of
# it (see `grading`), so that a refinement refines the whole domain, the
# silicon away from the conductors included.
MESHES = [
    {"name": "coarse", "size": 0.4},
    {"name": "medium", "size": 0.2},
    {"name": "fine", "size": 0.1},
]
# The pair carries twice the conductor surface of the trace, so its series is
# a quarter coarser, which holds the grounded pair's finest solves under 10 GB.
PAIR_MESHES = [
    {"name": "coarse", "size": 0.5},
    {"name": "medium", "size": 0.25},
    {"name": "fine", "size": 0.125},
]
NEAR = 1.0
FAR = 3.0
# With a grounded backside the size reaches `FAR_RATIO * size` at `FAR`.
FAR_RATIO = 10.0

CASES = [
    {"name": "trace", "backside": "ground", "sigma_s_m": 100.0, "wires": TRACE,
     "meshes": MESHES,
     "description": "one thick trace in oxide over silicon on a grounded backside"},
    {"name": "pair", "backside": "ground", "sigma_s_m": 10.0, "wires": PAIR,
     "meshes": PAIR_MESHES,
     "description": "two thick parallel wires over silicon on a grounded backside"},
    {"name": "pair-open", "backside": "open", "sigma_s_m": 10.0, "wires": PAIR,
     "meshes": PAIR_MESHES,
     "description": "the same pair, air below the silicon and no backside contact"},
]

# `margin` is the distance from the wires to the side walls, to the top wall
# above the silicon and, with an open backside, to the bottom wall below it.
GROUND_BOXES = [{"name": "near", "margin": 8.0}, {"name": "far", "margin": 12.0}]
# With an open backside the conductive sheet spreads its charge over
# millimetres at the lowest frequency, so the boxes grow by decades. Their
# element size grows in proportion to the distance (see `grading`).
# `OPEN_SLOPE` is that growth per micrometre of distance and per micrometre
# of `size`.
OPEN_SLOPE = 1.25
OPEN_BOXES = [{"name": "r200um", "margin": 200.0}, {"name": "r2mm", "margin": 2000.0},
              {"name": "r20mm", "margin": 20000.0}, {"name": "r200mm", "margin": 200000.0}]

OPEN_MESH_BOX = OPEN_BOXES[2]

# The backside contact of the natural-walls box is a zero-thickness sheet at
# `z = 0` over a dead dielectric of thickness `UNDER`, ending `GAP` short of
# the side walls.
UNDER = 0.5
GAP = 0.5


def runs_of(case):
    """The (box, walls, mesh) of every solve of a case. A grounded backside
    is solved on every mesh in the far box and once, on the medium mesh, in
    the near one, with grounded and with natural side and top walls. An open
    backside refers its voltages to infinity, which natural walls do not
    have, so it is solved with grounded walls alone: every mesh in the box
    `OPEN_MESH_BOX`, and the medium mesh in every box."""
    if case["backside"] == "ground":
        return ([(GROUND_BOXES[1], walls, mesh)
                 for walls in ("grounded", "natural") for mesh in case["meshes"]]
                + [(GROUND_BOXES[0], walls, case["meshes"][1])
                   for walls in ("grounded", "natural")])
    return ([(OPEN_MESH_BOX, "grounded", mesh) for mesh in case["meshes"]]
            + [(box, "grounded", case["meshes"][1]) for box in OPEN_BOXES
               if box != OPEN_MESH_BOX])


def sha256_file(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def run(command):
    started = time.time()
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        sys.stderr.write(" ".join(command) + "\n" + result.stdout + result.stderr)
        sys.exit(f"{command[0]} failed with status {result.returncode}")
    return time.time() - started


def rectangle(x0, y0, x1, y1):
    return {"outer": [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]}


def grading(case, box, mesh):
    """The far-field size of a mesh and the distance at which it is reached.
    With an open backside the size grows in proportion to the distance, at a
    slope that follows `size`, so that the element count grows only as the
    logarithm of the box."""
    if case["backside"] == "ground":
        return {"size_max": FAR_RATIO * mesh["size"], "far_distance": FAR}
    return {"size_max": OPEN_SLOPE * mesh["size"] * box["margin"],
            "far_distance": box["margin"]}


def layout(case, box, mesh, walls):
    """The `geode mesh` layout of one run."""
    boxes = case["wires"].values()
    x0, y0 = min(w[0] for w in boxes), min(w[1] for w in boxes)
    x1, y1 = max(w[2] for w in boxes), max(w[3] for w in boxes)
    margin = box["margin"]
    top = SILICON_UM + margin
    lateral = margin
    dielectrics, conductors, ground = [], [], []
    if case["backside"] == "open":
        dielectrics.append({"name": "below", "z_bottom": -margin, "thickness": margin,
                            "eps_r": [AIR, 0.0]})
    elif walls == "natural":
        dielectrics.append({"name": "under", "z_bottom": -UNDER, "thickness": UNDER,
                            "eps_r": [SILICON, 0.0]})
        lateral = GAP
        conductors.append({
            "name": "gnd", "z_bottom": 0.0, "thickness": 0.0, "mesh_size": grading(case, box, mesh)["size_max"],
            "polygons": [rectangle(x0 - margin + GAP, y0 - margin + GAP,
                                   x1 + margin - GAP, y1 + margin - GAP)],
        })
        ground.append("gnd")
    dielectrics.append({"name": "silicon", "z_bottom": 0.0, "thickness": SILICON_UM,
                        "eps_r": [SILICON, 0.0],
                        "conductivity_s_m": case["sigma_s_m"]})
    dielectrics.append({"name": "oxide", "z_bottom": SILICON_UM,
                        "thickness": top - SILICON_UM, "eps_r": [OXIDE, 0.0]})
    for name, (a, b, c, d, z_bottom, z_top) in case["wires"].items():
        conductors.append({"name": name, "z_bottom": z_bottom,
                           "thickness": z_top - z_bottom,
                           "polygons": [rectangle(a, b, c, d)]})
    return {
        "schema_version": 1,
        "description": f"pex geode-fem admittance reference, case {case['name']}, "
                       f"{box['name']} box, {mesh['name']} mesh, {walls} walls",
        "length_unit_m": 1e-6,
        "dielectrics": dielectrics,
        "conductors": conductors,
        "ground": ground,
        "margin": lateral,
        "mesh": dict(grading(case, box, mesh), size_conductor=mesh["size"], near_distance=NEAR),
    }


def solve_case(case, args):
    """Every run of one case."""
    frequencies = [f * knee_hz(case["sigma_s_m"]) for f in FACTORS]
    wires = list(case["wires"])
    runs = []
    for box, walls, mesh in runs_of(case):
        stem = f"{case['name']}-{box['name']}-{walls}-{mesh['name']}"
        if args.only and stem not in args.only:
            continue
        directory = os.path.join(args.work, stem)
        # Only the invocation that creates this directory may write or remove it.
        os.mkdir(directory)
        path = os.path.join(directory, "layout.json")
        spec_layout = layout(case, box, mesh, walls)
        with open(path, "w") as handle:
            json.dump(spec_layout, handle, indent=1)
        msh = os.path.join(directory, "mesh.msh")
        spec_path = os.path.join(directory, "spec.json")
        meshed = run([args.geode, "mesh", path, "--analysis", "capacitance",
                      "--mesh-out", msh, "--spec-out", spec_path, "--gmsh", args.gmsh,
                      "-o", os.path.join(directory, "mesh.json")])
        with open(spec_path) as handle:
            spec = json.load(handle)
        del spec["capacitance"]
        # The mesh analysis of `capacitance` leaves conduction out.
        for material in spec["materials"]:
            material["conductivity_s_m"] = (case["sigma_s_m"]
                                            if material["physical_group"] == "silicon" else 0.0)
        reference = "gnd" if "gnd" in spec_layout["ground"] else "outer_boundary"
        spec["eqs"] = {"terminals": [{"name": n} for n in wires + [reference]],
                       "frequencies": frequencies}
        with open(spec_path, "w") as handle:
            json.dump(spec, handle, indent=1)
        report_path = os.path.join(directory, "report.json")
        solved = run([args.geode, "eqs", spec_path, "-o", report_path,
                      "--threads", str(args.threads)])
        with open(report_path) as handle:
            report = json.load(handle)
        if report["status"] != "ok":
            sys.exit(f"{stem}: {report['status']}")
        n = len(wires)

        def block(matrix):
            return [row[:n] for row in matrix[:n]]

        eqs = report["eqs"]
        runs.append({
            "box": box["name"],
            "walls": walls,
            "mesh": mesh["name"],
            "terminals": wires,
            "reference_terminal": reference,
            "n_nodes": report["mesh"]["n_nodes"],
            "n_tets": report["mesh"]["n_tets"],
            "n_dof": eqs["n_dof"],
            "layout_sha256": sha256_file(path),
            "mesh_sha256": report["mesh"]["sha256"],
            "admittance": [{"frequency_hz": a["frequency_hz"],
                            "g_siemens": block(a["g_siemens"]),
                            "c_farad": block(a["c_farad"])}
                           for a in report["admittance"]],
            "wall_time_s": round(meshed + solved, 2),
        })
        mid = runs[-1]["admittance"][1]
        print(stem, eqs["n_dof"], mid["g_siemens"][0][0], mid["c_farad"][0][0],
              runs[-1]["wall_time_s"], file=sys.stderr, flush=True)
        if not args.keep:
            shutil.rmtree(directory)
    return runs


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geode", default=os.environ.get("GEODE", "geode"))
    parser.add_argument("--gmsh", default=os.environ.get("GEODE_GMSH", "gmsh"))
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
    gmsh_version = subprocess.run([args.gmsh, "--version"], capture_output=True, text=True)
    # `geode` reads the mesh path of a spec against the spec's directory.
    args.work = os.path.abspath(args.work)
    os.makedirs(args.work, exist_ok=True)

    fixture = {
        "schema_version": 1,
        "oracle": dict(ORACLE, git_sha=match, version_reported=version,
                       mesher_version=(gmsh_version.stdout + gmsh_version.stderr).strip()),
        "units": {"length": "um", "conductance": "S", "capacitance": "F",
                  "frequency": "Hz", "conductivity": "S/m"},
        "stack": {"silicon_um": SILICON_UM, "silicon_eps_r": SILICON,
                  "oxide_eps_r": OXIDE, "air_eps_r": AIR},
        "near_distance": NEAR,
        "grading": {"ground": f"size_max = {FAR_RATIO} size, far_distance = {FAR}",
                    "open": f"size_max = {OPEN_SLOPE} size margin, far_distance = margin"},
        "ground_boxes": GROUND_BOXES,
        "open_boxes": OPEN_BOXES,
        "boundaries": {
            "grounded_walls": "all six walls at zero volts; with a grounded backside "
                              "the bottom wall z = 0 is the backside contact",
            "natural_walls": "side and top walls natural; the backside contact is a "
                             f"sheet at z = 0 ending {GAP} um short of the side walls, "
                             f"over {UNDER} um of dead dielectric",
            "open_backside": "air below the silicon down to z = -margin, all walls "
                             "grounded, extrapolated in the margin",
        },
        "frequency_factors_of_knee": FACTORS,
        "cases": [],
    }
    for case in CASES:
        if args.cases and case["name"] not in args.cases:
            continue
        record = dict(case, knee_hz=knee_hz(case["sigma_s_m"]))
        record["runs"] = solve_case(case, args)
        fixture["cases"].append(record)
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
    "git_sha": "2241f4cb7492",
    "commit": "2241f4cb74928870b27a9a9a250b68a7da042fc1",
    "commands": [
        "geode mesh <layout.json> --analysis capacitance --mesh-out <mesh.msh> --spec-out <spec.json>",
        "geode eqs <spec.json> --threads 2 -o <report.json>",
    ],
    "command": "scripts/geode-admittance-reference.py --geode geode --gmsh gmsh --work <dir> "
               "--oracle-check --output pex/tests/fixtures/geode-admittance.json",
}

if __name__ == "__main__":
    main()
