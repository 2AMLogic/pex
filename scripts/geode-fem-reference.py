#!/usr/bin/env python3
"""Regenerate the `geode-fem` capacitance reference of `pex`.

Solves the cases of `pex/tests/geode_fem.rs` with `geode`, the command-line
driver of geode-fem, outside the test suite, and writes the fixture the test
reads, `pex/tests/fixtures/geode-fem.json`. The test needs neither `geode`
nor a mesher; run this only to regenerate the fixture:

    scripts/geode-fem-reference.py --geode .../geode --gmsh .../gmsh \
        --work /tmp/pex-geode --output pex/tests/fixtures/geode-fem.json

Each case is solved on three meshes in two boxes, once with the outer walls
of the box grounded and once with them left natural.  Lengths are
micrometres, capacitances farads.  The `sky130` cases are meshed twice: by
`geode mesh`, then by `gmsh` from the script it wrote, with another 2D
algorithm (`SKY130_ALGORITHM`).  `--oracle-check` refuses a `geode` that
is not the commit the fixture was made with; `--cases`, `--only` and
`--keep` serve a partial run and are not used for the committed fixture.

The first three cases are drawn against hand-written stacks.  The `sky130`
cases are drawn against the committed stackup `pex/tests/fixtures/sky130-
stackup.toml`: their dielectrics are read from that file, and the heights
of their wires from its conductor layers, so that `pex` and `geode` solve
one stack.  The open half-space above the top slab of the file is air.
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import tomllib

OXIDE = 3.9
AIR = 1.0

# The three cases.  `wires` are boxes `[x0, y0, x1, y1, z_bottom, z_top]`,
# one terminal each, in the order the fixture reports; `dielectrics` are
# `[z_bottom, z_top, eps_r]`, the stack above the ground plane at `z = 0`,
# the slab without a top reaching the top of the box.
CASES = [
    {
        "name": "parallel",
        "description": "two thick parallel wires over a ground plane in one dielectric",
        "wires": {
            "left": [0.0, 0.0, 10.0, 1.0, 0.5, 1.0],
            "right": [0.0, 2.0, 10.0, 3.0, 0.5, 1.0],
        },
        "dielectrics": [[0.0, None, OXIDE]],
    },
    {
        "name": "parallel-dielectric",
        "description": "the same pair in oxide, air above their top face",
        "wires": {
            "left": [0.0, 0.0, 10.0, 1.0, 0.5, 1.0],
            "right": [0.0, 2.0, 10.0, 3.0, 0.5, 1.0],
        },
        "dielectrics": [[0.0, 1.0, OXIDE], [1.0, None, AIR]],
    },
    {
        "name": "crossing",
        "description": "two thick wires crossing at right angles on two layers",
        "wires": {
            "along_x": [0.0, 4.5, 10.0, 5.5, 0.5, 1.0],
            "along_y": [4.7, 0.0, 5.3, 10.0, 1.4, 1.8],
        },
        "dielectrics": [[0.0, None, OXIDE]],
    },
]

# The SKY130 stackup the `sky130` cases are drawn against, read with the
# standard library alone so that the fixture and `pex` load one file.
STACKUP = "pex/tests/fixtures/sky130-stackup.toml"


def sky130():
    """The stackup file: its conductor layers by name and its dielectrics
    as `[z_bottom, z_top, eps_r]`, closed at the top of the last slab, with
    air above it as the slab that reaches the top of the box."""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(root, STACKUP), "rb") as handle:
        stackup = tomllib.load(handle)
    layers = {layer["name"]: layer for layer in stackup["conductors"]}
    slabs = sorted(stackup["dielectrics"], key=lambda slab: slab["z_bottom_um"])
    dielectrics = [[slab["z_bottom_um"], slab["z_bottom_um"] + slab["thickness_um"],
                    slab["epsilon_r"]] for slab in slabs]
    dielectrics.append([dielectrics[-1][1], None, AIR])
    return layers, dielectrics


# The boxes and meshes of the sky130 cases: the stack reaches 11.8834 um and
# must stay below the top wall, so the near box is taller than that of
# `BOXES`.  The size is held for `near_distance` and graded to
# `size_max` only at 10 um: graded as for the other cases (1 um and 3 um),
# the two met1 wires side by side come out about 1.4 % higher at 0.1 um, and
# with the default 2D algorithm far higher (`SKY130_ALGORITHM`, issue #162).
SKY130_BOXES = [
    {"name": "near", "margin": 5.0, "top": 13.0},
    {"name": "far", "margin": 20.0, "top": 20.0},
]

# The Gmsh 2D algorithm of the sky130 cases, Delaunay (5), in place of the
# Frontal-Delaunay (6) that `geode mesh` writes into its script.  With 6 and
# the size field of the other cases, the matrices of the sky130 stack are
# erratic under refinement and a symmetric pair comes out up to 11 %
# asymmetric.  The mesher leaves most of the asked refinement out: two met1
# wires side by side at 0.1 um have 15 000 degrees of freedom with 6 and
# 41 000 with 5.  Grading to 10 um alone mends that pair, but leaves the
# coupling of the outer wires of `sky130-neighbours-met1` converging at order
# 0.89 with natural walls; with 5 as well every series is above order one
# (issue #162).
SKY130_ALGORITHM = 5


def sky130_meshes(coarse_um):
    """Halve the conductor mesh size at each Richardson refinement."""
    return [
        {"name": name, "size": coarse_um / divisor, "size_max": 4.0,
         "near_distance": 0.5, "far_distance": 10.0}
        for name, divisor in (("coarse", 1), ("medium", 2), ("fine", 4))
    ]


def sky130_cases():
    """Three cases drawn on the conductor layers of the stackup file, each
    wire taking its heights from its layer: two met1 wires side by side, a
    met2 wire crossing a met1 wire, and a met1 wire between two neighbours.
    Every wire is 1 um wide and 3 um long."""
    layers, dielectrics = sky130()

    def wire(layer, x0, y0, x1, y1):
        bottom = layers[layer]["z_bottom_um"]
        return [float(x0), float(y0), float(x1), float(y1),
                bottom, bottom + layers[layer]["thickness_um"]]

    common = {"stackup": STACKUP, "dielectrics": dielectrics,
              "boxes": SKY130_BOXES, "mesh_algorithm": SKY130_ALGORITHM}
    return [
        dict(common,
             name="sky130-parallel-met1",
             meshes=sky130_meshes(0.2),
             description="two met1 wires 1 um wide, 1 um apart and 3 um long on the SKY130 stack",
             wires={"left": wire("met1", 0, 0, 3, 1), "right": wire("met1", 0, 2, 3, 3)}),
        dict(common,
             name="sky130-crossing-met1-met2",
             meshes=sky130_meshes(0.15),
             description="a met1 wire and a met2 wire, 1 um wide and 3 um long, crossing at right angles",
             wires={"along_x": wire("met1", 0, 2, 3, 3), "along_y": wire("met2", 1, 0, 2, 3)}),
        dict(common,
             name="sky130-neighbours-met1",
             meshes=sky130_meshes(0.15),
             description="a met1 wire between two met1 neighbours, 1 um wide, 1 um apart and 3 um long",
             wires={"left": wire("met1", 0, 0, 3, 1), "middle": wire("met1", 0, 2, 3, 3),
                    "right": wire("met1", 0, 4, 3, 5)}),
    ]


# The outer box: `margin` is the lateral distance from the wires to the
# side walls, `top` the height of the top wall over the ground plane.
BOXES = [
    {"name": "near", "margin": 5.0, "top": 5.0},
    {"name": "far", "margin": 20.0, "top": 20.0},
]

# The meshes, coarse to fine: `size` is the target on the wires and within
# `near_distance` of them, `size_max` the size reached at `far_distance`
# from every conductor.
MESHES = [
    {"name": "coarse", "size": 0.4, "size_max": 4.0, "near_distance": 1.0, "far_distance": 3.0},
    {"name": "medium", "size": 0.2, "size_max": 4.0, "near_distance": 1.0, "far_distance": 3.0},
    {"name": "fine", "size": 0.1, "size_max": 4.0, "near_distance": 1.0, "far_distance": 3.0},
]

# The ground plane of the natural-walls box is a zero-thickness sheet at
# `z = 0` over a dead dielectric of thickness `UNDER`, ending `GAP` short of
# the side walls.
UNDER = 0.5
GAP = 0.5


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


def extent(case):
    xs = [w[0] for w in case["wires"].values()] + [w[2] for w in case["wires"].values()]
    ys = [w[1] for w in case["wires"].values()] + [w[3] for w in case["wires"].values()]
    return min(xs), min(ys), max(xs), max(ys)


def layout(case, box, mesh, walls):
    """The `geode mesh` layout of one run."""
    x0, y0, x1, y1 = extent(case)
    top = box["top"]
    margin = box["margin"]
    dielectrics = []
    conductors = []
    ground = []
    if walls == "natural":
        # The ground plane is a sheet of its own: the outer walls, the
        # bottom one included, are left out of `ground`.
        dielectrics.append({"name": "under", "z_bottom": -UNDER,
                            "thickness": UNDER, "eps_r": [case["dielectrics"][0][2], 0.0]})
        margin = GAP
        conductors.append({
            "name": "gnd",
            "z_bottom": 0.0,
            "thickness": 0.0,
            "mesh_size": mesh["size_max"],
            "polygons": [{"outer": [[x0 - box["margin"] + GAP, y0 - box["margin"] + GAP],
                                    [x1 + box["margin"] - GAP, y0 - box["margin"] + GAP],
                                    [x1 + box["margin"] - GAP, y1 + box["margin"] - GAP],
                                    [x0 - box["margin"] + GAP, y1 + box["margin"] - GAP]]}],
        })
        ground.append("gnd")
    previous = 0.0
    for index, (bottom, upper, eps_r) in enumerate(case["dielectrics"]):
        dielectrics.append({"name": f"layer{index}", "z_bottom": bottom,
                            "thickness": (upper if upper is not None else top) - bottom,
                            "eps_r": [eps_r, 0.0]})
        previous = upper
    assert previous is None or previous < top
    for name, (a, b, c, d, z_bottom, z_top) in case["wires"].items():
        conductors.append({
            "name": name,
            "z_bottom": z_bottom,
            "thickness": z_top - z_bottom,
            "polygons": [{"outer": [[a, b], [c, b], [c, d], [a, d]]}],
        })
    return {
        "schema_version": 1,
        "description": f"pex geode-fem reference, case {case['name']}, "
                       f"{box['name']} box, {mesh['name']} mesh, {walls} walls",
        "length_unit_m": 1e-6,
        "dielectrics": dielectrics,
        "conductors": conductors,
        "ground": ground,
        "margin": margin,
        "mesh": {"size_max": mesh["size_max"], "size_conductor": mesh["size"],
                 "near_distance": mesh["near_distance"], "far_distance": mesh["far_distance"]},
    }


def remesh(gmsh, msh, algorithm):
    """Mesh again the script `geode mesh` left next to `msh`, with another
    Gmsh 2D algorithm, over `msh`."""
    script = os.path.splitext(msh)[0] + ".geo"
    with open(script) as handle:
        text = handle.read()
    pinned = "Mesh.Algorithm = 6;\n"
    if text.count(pinned) != 1:
        sys.exit(f"{script}: expected one `{pinned.strip()}`")
    with open(script, "w") as handle:
        handle.write(text.replace(pinned, f"Mesh.Algorithm = {algorithm};\n"))
    return run([gmsh, script, "-3", "-o", msh])


def solve_case(case, geode, gmsh, work, threads, only=None, keep=False):
    """Every run of one case: box, walls and mesh."""
    runs = []
    for box in case.get("boxes", BOXES):
        for walls in ("grounded", "natural"):
            for mesh in case.get("meshes", MESHES):
                stem = f"{case['name']}-{box['name']}-{walls}-{mesh['name']}"
                if only and stem not in only:
                    continue
                directory = os.path.join(work, stem)
                os.makedirs(directory, exist_ok=True)
                path = os.path.join(directory, "layout.json")
                spec_layout = layout(case, box, mesh, walls)
                with open(path, "w") as handle:
                    json.dump(spec_layout, handle, indent=1)
                msh = os.path.join(directory, "mesh.msh")
                spec = os.path.join(directory, "spec.json")
                report = os.path.join(directory, "mesh.json")
                meshed = run([geode, "mesh", path, "--analysis", "capacitance",
                              "--mesh-out", msh, "--spec-out", spec, "--gmsh", gmsh,
                              "-o", report])
                if walls == "natural":
                    # The starter spec grounds `outer_boundary` as well:
                    # leave those walls natural, keeping the ground plane.
                    with open(spec) as handle:
                        started = json.load(handle)
                    started["capacitance"]["ground"] = spec_layout["ground"]
                    with open(spec, "w") as handle:
                        json.dump(started, handle, indent=1)
                if "mesh_algorithm" in case:
                    meshed += remesh(gmsh, msh, case["mesh_algorithm"])
                os.remove(report)
                cap = os.path.join(directory, "capacitance.json")
                solved = run([geode, "capacitance", spec, "-o", cap, "--threads", str(threads)])
                with open(cap) as handle:
                    capacitance = json.load(handle)
                if capacitance["status"] != "ok" or capacitance["max_rel_asymmetry"] != 0.0:
                    sys.exit(f"{stem}: {capacitance['status']}")
                runs.append({
                    "box": box["name"],
                    "walls": walls,
                    "mesh": mesh["name"],
                    "terminals": capacitance["terminals"],
                    "n_nodes": capacitance["mesh"]["n_nodes"],
                    "n_tets": capacitance["mesh"]["n_tets"],
                    "n_dof": capacitance["capacitance"]["n_dof"],
                    "layout_sha256": sha256_file(path),
                    "mesh_sha256": capacitance["mesh"]["sha256"],
                    "c_farad": capacitance["c_farad"],
                    "wall_time_s": round(meshed + solved, 2),
                })
                print(stem, capacitance["capacitance"]["n_dof"],
                      capacitance["c_farad"][0][0] * 1e15, flush=True)
                if not keep:
                    shutil.rmtree(directory, ignore_errors=True)
    return runs


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--geode", default=os.environ.get("GEODE", "geode"))
    parser.add_argument("--gmsh", default=os.environ.get("GEODE_GMSH", "gmsh"))
    parser.add_argument("--work", required=True, help="scratch directory of the meshes")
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
    os.makedirs(args.work, exist_ok=True)

    fixture = {
        "schema_version": 1,
        "oracle": dict(ORACLE, git_sha=match, version_reported=version,
                       mesher_version=gmsh_version.stdout.strip()),
        "units": {"length": "um", "capacitance": "F"},
        "natural_walls": {"under": UNDER, "gap": GAP},
        "cases": [],
    }
    for case in CASES + sky130_cases():
        if args.cases and case["name"] not in args.cases:
            continue
        record = {k: v for k, v in case.items()}
        record.setdefault("boxes", BOXES)
        record.setdefault("meshes", MESHES)
        record["runs"] = solve_case(case, args.geode, args.gmsh, args.work,
                                    args.threads, args.only, args.keep)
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
        "gmsh <mesh.geo> -3 -o <mesh.msh>  (cases with `mesh_algorithm`, "
        "after setting `Mesh.Algorithm` in the script to it)",
        "geode capacitance <spec.json> --threads 2 -o <report.json>",
    ],
    "command": "scripts/geode-fem-reference.py --geode geode --gmsh gmsh --work <dir> "
               "--output pex/tests/fixtures/geode-fem.json",
}

if __name__ == "__main__":
    main()
