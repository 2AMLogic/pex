# Structure file v1: `pex`'s answers and reader rules

A shared structure file has been proposed: a JSON description of a dielectric
layer stack, written once and read by several tools, none of which owns it.
Before its version 1 is fixed, [issue #89](https://github.com/2AMLogic/pex/issues/89)
puts six questions to `pex`. This note is `pex`'s answer: what the file would
mean to `pex`, the rules a reader in `pex` would follow, and what `pex` asks
of the file, which is nothing.

Every statement about current `pex` behaviour was checked on `main` at
`dc3f1ff` and names the file and line it rests on; the line numbers are
those of that commit. **No reader existed when this was written.** The
reader rules say what a reader is to do.
[#142](https://github.com/2AMLogic/pex/issues/142) built one,
`Stackup::from_structure_file`, and [the reader](#the-reader) says where it
is and how it is used. Nothing under `pex/src` or `pex-wasm/src` changed
with the note itself.

## The proposal, as far as `pex` reads it

Summarised from #89, which is the reference if the two ever drift apart.

| Key | Rule |
|---|---|
| `format_version` | `1`. Any other version is refused, and so is any key a reader has never seen |
| `length_unit_m` | Metres in one coordinate unit, finite and positive. Everything else is SI |
| `entry_face` | `top` or `bottom`: where a beam enters. `pex` has no beam |
| `layers` | At least one, bottom to top. No height is written: an interface sits where the thicknesses below it add up to |
| `layers[].name` | A string of `[A-Za-z0-9_.-]`, different on every layer |
| `layers[].material` | Optional, `{"key": …, "phase": …}`: the record of a shared material library the layer is made of |
| `layers[].thickness` | Finite and positive, on every layer but the first |
| `layers[].eps_r` | Optional, `[re, im]`: both finite, `im` not above zero |
| `layers[].conductivity_s_m` | Optional, finite and positive, in S/m |
| `lateral_extent`, `lattice_constant`, `doping` | Optional. None matters to a reader that solves the stack alone |

Four rules of the file matter here. The first layer may leave `thickness`
out: it then goes down forever and is the open bottom layer, and such a file
has `entry_face` of `top`. A layer has `material`, `eps_r` or both, never
neither, and a written value beats the library. A layer with neither
`material` nor `conductivity_s_m` does not conduct. Nothing in the file
describes what is under the bottom layer or over the top one.

## What `pex` does today

- **The loader.** `Stackup::from_toml` and `Stackup::from_json`
  (`pex/src/stackup.rs:250`, `:262`) read three arrays, `dielectrics`,
  `conductors` and `vias`, each of which must be present though it may be
  empty. No struct of the document carries `deny_unknown_fields`
  (`:435-497`), so a key the loader does not list is ignored
  (`unknown_keys_are_ignored`, `:1149-1158`), and no version is read. A
  dielectric is `DielectricLayer` (`:183-195`): `z_bottom_um`, finite;
  `thickness_um`, positive; `epsilon_r`, positive and real; and
  `conductivity_s_per_m`, zero or positive. `checked_dielectric` (`:539-572`)
  gives zero to a slab that writes neither conductivity key (`:545`), loads
  `resistivity_ohm_cm` as `100 / ρ` (`:140`, `:549-557`) and refuses a slab
  that writes both (`:558-564`).
- **The medium.** `StratifiedMedium::new(stackup, top_epsilon_r, backside)`
  (`pex/src/capacitance/stratified.rs:138-196`) sorts the slabs by
  `z_bottom_um` (`:152`), refuses an empty list with `NoDielectrics`
  (`:153`), and requires each face to meet the next within `same_height`
  (`:126-128`, `:182-189`). `Backside` (`:108-113`) is `Ground`, which puts
  the ground plane at the bottom face of the lowest slab (`:156-160`), or
  `Open { epsilon_r }`, a half-space that does not conduct (`:155`). A face
  across which neither the permittivity nor the conductivity changes is
  dropped (`interface`, `:200-206`). The half-space over the stack does not
  conduct either (`:194`).
- **The solves.** `solve_stratified` (`:300-316`) solves with the real
  permittivities and ignores conductivity (`:295-299`).
  `solve_admittance` (`pex/src/capacitance/admittance.rs:441`) builds each
  region's permittivity as `ε_r − jσ/(ωε₀)`, with `σ` in S/m (`:460-467`),
  and at zero frequency or over a lossless stack defers to `solve_stratified`
  (`:450-459`).
- **What else reads a stackup.** The mesher, `mesh_within`
  (`pex/src/capacitance.rs:1497`), reads a conductor's `name`,
  `z_bottom_um` and `thickness_um` (`:1508-1531`) and no dielectric.
  `extract_multilayer` (`pex/src/resistance/stitch.rs:57-65`) takes its cuts
  from the caller, one `ViaCut { layer: &ViaLayer, centre }` each (`:34-38`).
  `pex-wasm`'s `build_validated_stackup` (`pex-wasm/src/main.rs:1031-1049`)
  fills in a GDS layer and datatype, an etch bias of zero and a sheet
  resistance where none is given, and sends `vias: []` (`:1013-1018`).
- **No library.** Nothing in `pex` reaches a material library. A slab is four
  numbers and records no material.

## The division of the two documents

| | Structure file | `pex` process table |
|---|---|---|
| Holds | The dielectric layers, bottom to top | `conductors` and `vias`, with every key they have in `pex`'s stackup document today |
| Read by | The reader, for `Stackup::dielectrics` | The reader, for `Stackup::conductors` and `Stackup::vias` |
| Not in it | Conductors, vias, shapes, what is outside the stack | Anything about a dielectric |

`pex` says yes to a reader and no to a converter kept beside the format. The
rules R1, R2, R5 and R6 below decide what `pex` solves, and they are `pex`'s
to state and test beside the solver. A converter built anyway has to keep the
same rules.

The stackup document does not change. `Stackup::from_toml` and
`Stackup::from_json` stay as they are, because a stack with no shared file
still needs them and because `pex-wasm` builds its `Stackup` through them. A
reader is a third way to fill the same public fields (`stackup.rs:229-241`).

## Reader rules

### R1. Origin and heights

With no open bottom layer, `z = 0` is the bottom of the stack. With one,
`z = 0` is the top face of the open layer, which then lies at `z ≤ 0`,
whether or not any layer is over it.

The open layer's `z_bottom_um` is the `-d` of R2. Every other layer's is the
running sum of the written thicknesses below it, each converted to
micrometres first (R7). The top face of one layer and the
bottom face of the next are then one and the same `f64`, which is what
`StratifiedMedium::new` compares when it checks that the slabs abut.

The process table writes its conductor heights in this frame, in
micrometres.

Why there. The example of #89 puts `z = 0` at the bottom of the cut-off
layer, so every conductor height would move each time the cut-off depth
changed. With the origin at the top of the open layer the process table does
not depend on R2 at all. `pex` already takes a height below the origin:
`z_bottom_um` need only be finite on a slab (`stackup.rs:541`) and on a
conductor (`:577`), and `signed_quantities_are_kept` loads a conductor at
`-0.725` (`:1117-1128`). Where the origin sits changes nothing a solve
returns, to rounding: the ground plane goes at the lowest slab's own
`z_bottom_um` (`stratified.rs:156-160`), and the Green function is built from
distances between panel heights, interface heights and the ground (`depth`,
`:283-287`; `coefficients`, `:327-371`; `Image::distance`, `:381-383`;
`paths`, `:425-462`; `Kernel::new`, `:714-739`).

### R2. The open bottom layer

The open bottom layer becomes the lowest slab, of a depth `d` the caller
gives the reader in micrometres: `thickness_um` is `d` and `z_bottom_um` is
`-d`. The reader takes no default for `d`, just as `StratifiedMedium::new`
takes none for the backside. The reader says where it cut by the slab it
builds.

What `d` decides depends on the backside, which is given to the solve (R3)
and not to the reader:

| Open layer | Backside | What `d` decides |
|---|---|---|
| Does not conduct | Open, permittivity of the layer | Nothing. The slab and the half-space below it are one region at any `d` |
| Does not conduct | Open, another permittivity | Where the layer ends and the half-space of the other permittivity begins |
| Does not conduct | Ground | The thickness of the layer between its top face and the ground plane |
| Conducts | Open | Where the layer stops conducting. The half-space below it is lossless |
| Conducts | Ground | The thickness of the conducting layer above the ground plane |

All five rows follow from `StratifiedMedium::new` (`stratified.rs:138-196`)
and `Backside` (`:108-113`). Only the first row is the same medium at every
depth: `interface` drops the face between the slab and the open backside
(`:200-206`), which is lossless (`:155`).

### R3. Outside the stack

The permittivity over the stack and the backside stay what they are today:
arguments of `StratifiedMedium::new` (`stratified.rs:138-142`), given to the
solve and read from no document. The reader reads nothing for either.

### R4. Conductivity

`conductivity_s_m` becomes `conductivity_s_per_m` as written. A layer that
leaves the key out gets zero, the value `checked_dielectric` gives a slab of
`pex`'s own document that writes neither conductivity key (`stackup.rs:545`).
The file writes the key only where there is conduction; `pex`'s own document
may also write zero. A reader never meets `resistivity_ohm_cm`.

### R5. Permittivity

*Since [#207](https://github.com/2AMLogic/pex/issues/207) `pex` carries a
dielectric loss: `im` below zero is read as the loss `ε'' = −im`, kept as the
`loss_tangent` `−im / re` of the slab, and `im` above zero, or one whose loss
tangent is not finite, is refused. The rest of R5, R9 and answer 4 is the
record of the rule before that, and of why it could be lifted.*

`eps_r` is `[re, im]`. `re` becomes `epsilon_r` and must be finite and
positive, as it must be on a slab `pex` loads (`stackup.rs:543`) and in a
medium `pex` builds (`stratified.rs:143-149`). The file asks only that `re`
be finite, so that refusal is `pex`'s own. `im` must be zero, of either
sign: a layer whose `im` is not zero is refused. One below zero is a loss
`pex` cannot carry; one above zero the file itself forbids.

So a dielectric loss and a conductivity never meet in a `Stackup` a reader
builds. A layer with `im` not zero is refused whatever else it writes. A
layer with `im` of zero and a `conductivity_s_m` solves with conduction
alone.

Why refused and not dropped. A reader does not read past a value the file
writes. `im` is such a value, and `pex` has nowhere to put it:
`DielectricLayer.epsilon_r` is a real `f64` (`stackup.rs:189`) and
`StratifiedMedium` holds `Vec<f64>` for its permittivities
(`stratified.rs:120`). Using `re` in place of `[re, im]` would put a
different value in the stack, and `solve_admittance` would return a network
with less loss than the file describes. That is the line between this rule
and R6, where nothing is written and the reader supplies a value. A refusal
can also be relaxed later without changing a result `pex` has given.
Relaxing it needs no change to the file: the Green function is rational in
the permittivities and already runs on complex ones (`stratified.rs:3-6`),
and the passivity argument of `solve_admittance` (`admittance.rs:61-94`)
rests on the imaginary part of `qᴴ P̃ q` being `∫ (σ/ω) |E|² dV`, to which
an imaginary part of `ε_r` that is not above zero adds and from which it
never subtracts.

### R6. Material

`pex` has no material library and resolves nothing. A reader reads `material`
as the object the file defines, refuses a key in it that it has never seen,
and takes no number from it.

- `material` with no `eps_r` is refused: `pex` has no permittivity for the
  layer.
- `material` with no `conductivity_s_m` loads with zero conductivity, so the
  layer does not conduct in `pex`. Nothing is written there, so the reader
  supplies a value, and the file leaves the choice to the reader's rule.
  This is the rule.

The second rule has a cost, which is stated rather than hidden: a layer
whose conductivity its author left to the library is an insulator in `pex`.
Refusing such layers instead would refuse every insulator that carries a
`material`, since the file lets `conductivity_s_m` be positive only and an
insulator cannot write one. A reader would therefore name, in what it hands
back beside the `Stackup`, every layer that has a `material` and was read as
non-conducting.

### R7. Units

Each length in the file is multiplied by `length_unit_m / 1e-6` to give
micrometres, the unit of every `Stackup` field (`MICROMETRE`,
`pex/src/capacitance.rs:511`). With a `length_unit_m` of `1e-6` the factor is
exactly one. A converted length that is not finite is refused.

### R8. What is refused

A reader refuses every document the file says a reader refuses:

- a `format_version` other than the integer `1`;
- a key it has never seen, at the top level, on a layer or inside `material`.
  The keys it has seen are those of the table above, and `key` and `phase`
  inside `material`. It reads all of them but `lateral_extent`,
  `lattice_constant` and `doping`, which it knows by name and does not open;
- a missing `entry_face`, or one other than `top` or `bottom`. `pex` has no entry surface
  and otherwise pays the key no attention. A file with an open bottom layer
  has `top`;
- anything but JSON;
- an empty `layers`; a `thickness` missing on any layer but the first; a
  `thickness` or a `conductivity_s_m` that is not positive; a name that
  repeats or leaves `[A-Za-z0-9_.-]`; a layer with neither `material` nor
  `eps_r`.

A reader also refuses a layer of `pex`'s own: one whose `re` is not
positive (R5), which the file says nothing against. An `im` above zero is refused too, as the
file requires.

A layer's `name` serves one purpose in `pex`: naming the layer in a refusal.
`DielectricLayer` has no name.

This is stricter than `Stackup::from_json` (`stackup.rs:262`), knowingly.
That loader passes over unknown keys, carries no version and takes TOML as
well (`:250`). A reader is a separate constructor and the loaders keep their
rules: the fields of `Stackup` are public, and only `from_toml` and
`from_json` check a document (`:229-232`).

### R9. Which solve sees what

A conductivity read from the file, and since #207 a dielectric loss,
reaches one solve: `solve_admittance` at a
positive frequency, which builds `ε_r − jσ/(ωε₀)` for each region
(`admittance.rs:460-467`). `solve_stratified` solves with the real
permittivities and ignores conductivity (`stratified.rs:295-316`), and
`solve_admittance` at zero frequency or over a lossless stack is that solve
with `G` exactly zero (`admittance.rs:450-459`). A dielectric loss has no way
into either solve today, which is why R5 refuses it rather than drop it. The
mesher reads no dielectric, and neither does `extract_multilayer`.

## The answers

Each label is one of `agree`, `agree with a stated condition`, `not yet` and
`no`, as #89 asks.

**1. Dielectrics from the file; `conductors` and `vias` stay `pex`'s:
`agree`.** Only the dielectrics overlap, and they overlap exactly: a `pex`
slab is four numbers, three of which the file writes and the fourth of which
R1 computes. Nothing in `conductors` or `vias` has a counterpart in the
file. So `pex` would take its dielectric stack from the file and keep
`conductors` and `vias` as its process table, with every key they have today.
Version 1 gains no conductor or via field on `pex`'s account. #68, which
would make the mesher read a conductor's etch bias, does not touch the file.
What happens to the stackup document is nothing. The two documents share an
origin by R1, which is `pex`'s rule and asks nothing of the file.

**2. The open bottom layer, and what is outside: `agree`.** Cut-off: yes, a
reader cuts the open layer off, at a depth the caller gives it, and says
where by the slab it builds (R2). Version 1 is right to have no depth key.
A lossless open layer under an open backside of its own permittivity is the
same medium at any depth, so there the depth is a formality; in the other
four rows of R2 it is a modelling choice, and it is the caller's. Outside:
yes, `pex` goes on supplying the backside and the permittivity over the stack
to the solve (R3). They are arguments of `StratifiedMedium::new` today, not
fields of any document, so the file needs no key for either. `NoDielectrics`
is never met from a file, which has at least one layer.

**3. Conductivity in S/m: `agree`.** `solve_admittance` divides each
conductivity by `ωε₀`, with `EPSILON_0` in farads per metre
(`admittance.rs:465`; `capacitance.rs:1579`), so a conductivity in S/m is
its input as it stands (R4). `resistivity_ohm_cm` is a convenience of `pex`'s
own document for a resistivity as wafer vendors quote it, converted at load;
a reader never meets one, and the file gains no resistivity key. The key
stays as proposed: optional, SI, left out when there is no conduction. Only
`solve_admittance` at a positive frequency does anything with it (R9).

**4. `eps_r` with an imaginary part, next to a conductivity: `agree`.**
Since #207 the two losses of a layer add, `ε_r − j(ε'' + σ/(ωε₀))`, and
neither wins (R5). As first answered:
`pex`'s reader rule is R5: a layer whose `im` is not zero is refused, not
read as `re` with the loss dropped, because a reader does not read past a
value the file writes; `im` of zero is read as a real permittivity. With
that rule the two losses never meet in a `pex` stack, so there is no case of
one winning: a layer with `im` not zero is refused whatever its
`conductivity_s_m`, and a layer with `im` of zero and a conductivity solves
with conduction alone. Version 1 has no need to forbid both on one layer.
The rule is a limit of `pex`, to be lifted in `pex` if ever, not a fault in
the file.

**5. A layer looked up in the library: `agree with a stated condition`.**
`pex`'s reader works from the written values alone. The library is not
looked up before the file reaches `pex`, and `pex` would not know if it had
been. `material` with no `eps_r` is refused: `pex` has no permittivity for
the layer. The condition is the rule for the other half, R6: `material` with
no `conductivity_s_m` is not refused, and the layer does not conduct in
`pex`. It is the reader's rule the file leaves room for, and a reader would
name each layer it read that way. The condition asks version 1 for no
change: `material` stays optional and nothing is added.

**6. Units, heights, order, version and syntax: `agree`.** Units: yes, a
reader converts each length into micrometres (R7). Heights: yes, it works
out each `z_bottom_um` as the thicknesses add up, in the frame of R1. Order:
the layers come bottom to top and the heights follow that order, so the
slabs reach `StratifiedMedium::new` in increasing height and its own sort by
`z_bottom_um` (`stratified.rs:152`) moves nothing. Refusals: yes, a reader
refuses a version and a key it has never seen, and the rest of R8. Syntax:
JSON only; TOML stays with `pex`'s own document. A reader is stricter than
`Stackup::from_json` and knows it (R8). Version 1 is unchanged.

## What version 1 owes `pex`

| Question | Label | Asks version 1 to change |
|---|---|---|
| 1. Dielectrics from the file | `agree` | Nothing |
| 2. Open bottom layer and what is outside | `agree` | Nothing |
| 3. Conductivity in S/m | `agree` | Nothing |
| 4. `eps_r` with an imaginary part | `agree` | Nothing |
| 5. A layer looked up in the library | `agree with a stated condition` | Nothing. The condition is `pex`'s own rule, R6 |
| 6. Units, heights, order, version and syntax | `agree` | Nothing |

## The example of #89, read by these rules

The synthetic file of #89 is silicon of ε_r 11.9 conducting at 10 S/m, open
below, under 1 µm of oxide of ε_r 3.9. Read with a cut-off of 4 µm, a ground
backside and air above, a reader that follows these rules builds:

```json
{
  "dielectrics": [
    { "z_bottom_um": -4.0, "thickness_um": 4.0, "epsilon_r": 11.9,
      "conductivity_s_per_m": 10.0 },
    { "z_bottom_um": 0.0, "thickness_um": 1.0, "epsilon_r": 3.9 }
  ],
  "conductors": [],
  "vias": []
}
```

and solves with `top_epsilon_r` of `1.0` and `Backside::Ground`. This is the
`pex` form printed in #89 moved down by the 4 µm of the cut-off, which is all
that R1 changes: the top of the oxide is at 1 µm and stays there at any
cut-off, so a conductor laid on it is written at a `z_bottom_um` of `1.0`
whatever depth the caller gives. The depth, the ground and the air are in
the reader's arguments and the solve's, as in #89; none is in the file.

## The reader

The reader is `Stackup::from_structure_file`, in
`pex/src/stackup/structure.rs` beside the loaders, which it does not
change. Its inputs are the text of the file, the process table and the
cut-off depth of R2, in micrometres. The simplest process table is a
stackup document whose `dielectrics` is empty, loaded by `from_toml` or
`from_json` unchanged, so that the rules for conductors and vias are
checked once, in one place: the reader runs the loaders' own checks on the
table again, since a `Stackup` can also be built directly, and refuses a
table that also writes dielectrics. The stack is described in one place.

It returns a `StructureStackup`: the `Stackup`, and beside it the name of
each slab, `layer_names`, and the notes of R6,
`non_conducting_material_layers`. Every refusal is a variant of
`StructureError`, named for its rule in the tests of the module: the
document is checked for its version first, then its keys, then each layer
in turn, and a refusal about a layer names the layer. A cut-off depth is
required when the first layer leaves `thickness` out and ignored otherwise.

```rust
use pex::capacitance::{Backside, StratifiedMedium};
use pex::stackup::Stackup;

let process_table = Stackup::from_json(process_table_json)?;
let read = Stackup::from_structure_file(&structure_file, &process_table, Some(4.0))?;
for name in &read.non_conducting_material_layers {
    eprintln!("{name} has a material and no conductivity: an insulator here");
}
// Air above and ground below are the solve's, not the file's.
let medium = StratifiedMedium::new(&read.stackup, 1.0, Backside::Ground)?;
```

The tests of the module are named for the rules they cover, `r1_` to `r8_`:
each refusal of R8, the heights of R1 on the example above, a file whose
only layer is the open bottom layer (its slab runs from `-d` to `0`), the
two losses of R5, the two halves of R6, a non-unit conversion of R7, and
that `StratifiedMedium::new` finds the faces it computes abutting. The
`r9_` tests of `pex/tests/capacitance.rs` take a stack with three ports,
solve it from its shared form and from its native form with the same
panels, backside and settings, and find the Maxwell matrices equal bit for
bit, the admittances at the relaxation frequency of silicon equal bit for
bit, and `G` exactly zero at zero frequency from either.

Two rules could be relaxed later in `pex` alone: R5, which #207 did by
carrying a dielectric loss into `solve_admittance`, and R6, if `pex` consumes
a sibling's material library. Neither needs a new `format_version`.

`pex-wasm` takes its dielectrics as slabs of `pex`'s own document today
(`MediumInput::Stratified`, `pex-wasm/src/main.rs:305-318`). Whether its
request takes a structure file is a question for that crate, not settled
here.
