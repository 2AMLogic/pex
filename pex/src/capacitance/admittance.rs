//! Complex shunt admittance of conductors over conductive and lossy
//! dielectric slabs.
//!
//! A silicon substrate is neither an insulator nor a ground plane. A slab
//! of permittivity `ε` and conductivity `σ` carries the displacement
//! current `jω ε E` and the conduction current `σ E` side by side, so with
//! the time dependence `exp(jωt)` it is a dielectric of the complex
//! permittivity
//!
//! ```text
//!   ε̃(ω) = ε − j σ / ω,        ε̃ / ε₀ = ε_r − j σ / (ω ε₀),              (1)
//! ```
//!
//! (J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley 1999,
//! section 7.5, written there for `exp(−iωt)`). The polarization of a
//! dielectric may lag the field too, a loss written as the loss tangent
//! `tan δ = ε'' / ε_r` (the same section), and the two add:
//!
//! ```text
//!   ε̃(ω) / ε₀ = ε_r − j (ε'' + σ / (ω ε₀)),        ε'' = ε_r tan δ.
//! ```
//!
//! `ε''` is taken as constant over frequency, the value the stack gives, so
//! its conductance grows as `ω` while that of `σ` does not. Such a material
//! is not causal over all frequencies; give `tan δ` as measured near the
//! frequency of the solve. [`solve_admittance`]
//! takes the slabs of a [`StratifiedMedium`], each with the
//! `conductivity_s_per_m` and `loss_tangent` of its
//! [`crate::stackup::DielectricLayer`], and
//! a frequency in hertz, and returns the admittance matrix of the
//! conductors
//!
//! ```text
//!   Y(ω) = G(ω) + jω C_eff(ω),        ω = 2π f,                           (2)
//! ```
//!
//! in siemens: `Y[i][j]` is the phasor current that flows into conductor
//! `i` with conductor `j` at one volt and every other conductor, and the
//! reference, at zero. `G` is in siemens and `C_eff` in farads; rows and
//! columns follow [`PanelMesh::conductors`], the port order that
//! [`Admittance::conductors`] repeats beside [`Admittance::frequency_hz`].
//!
//! # Field model
//!
//! The fields are quasi-static: the stack is thin against the wavelength
//! and the skin depth, so `E = −∇φ` and charge is conserved as
//! `∇·(ε̃ ∇φ) = −ρ`, Poisson's equation with (1) in place of the
//! permittivity. Every step of the [`stratified`](crate::capacitance::stratified)
//! Green function is a rational function of the permittivities, so the
//! same recursion runs on complex numbers: the reflection coefficient
//! `r = (ε̃₁ − ε̃₂) / (ε̃₁ + ε̃₂)` of a face, the reflection
//! `R = (r + s) / (1 + r s)` seen through a slab with
//! `s = R_next exp(−2kd)`, and the round trips in the source layer (W. C.
//! Chew, *Waves and Fields in Inhomogeneous Media*, Van Nostrand Reinhold
//! 1990, section 2.1, the recursion for a multilayered medium, here in
//! its evanescent limit). The exponentials stay real, because the
//! vertical wavenumber of Laplace's equation is the lateral one whatever
//! the medium. The use of (1) in the layered quasi-static Green function
//! of a silicon substrate follows A. M. Niknejad and R. G. Meyer,
//! *Analysis, design, and optimization of spiral inductors and
//! transformers for Si RF ICs*, IEEE J. Solid-State Circuits 33(10) (1998)
//! 1470-1481.
//!
//! The Coulomb images keep their real panel integrals and take complex
//! weights, and the smooth remainder is the same spectral quadrature with
//! complex coefficients. The potential matrix `P̃` of the Galerkin system
//! is then complex symmetric, and with `S` the matrix that is one where a
//! panel belongs to a conductor,
//!
//! ```text
//!   C̃ = Sᵀ P̃⁻¹ S,     Y = jω C̃,     C_eff = Re C̃,     G = −ω Im C̃.        (3)
//! ```
//!
//! # Reciprocity and passivity
//!
//! `P̃` is symmetric because the Green function is, so `Y` is. For panel
//! charges `q` with potentials `φ = P̃ q`, Poisson's equation and the
//! divergence theorem give
//!
//! ```text
//!   qᴴ P̃ q = ∫ ε̃* |E|² dV = ∫ ε |E|² dV + j ∫ (ε₀ε'' + σ/ω) |E|² dV,     (4)
//! ```
//!
//! a real part in proportion to the stored electric energy and an
//! imaginary part in proportion to the dissipated power over `ω`. So
//! `Re P̃` is positive definite and `Im P̃` positive semidefinite. Write
//! `P̃ = A + jB` and `K = A^(−1/2) B A^(−1/2)`; then
//! `P̃⁻¹ = A^(−1/2) (I − jK) (I + K²)⁻¹ A^(−1/2)`, whose real part is
//! positive definite and whose imaginary part is negative semidefinite.
//! By (3) `C_eff` is therefore positive definite and `G` positive
//! semidefinite: the network stores energy for every excitation and
//! generates none. `G` is positive definite when every excitation drives
//! a field through a conductive or lossy slab, as over a grounded lossy substrate.
//! A discretisation by charges constant on panels restricts (4) to a
//! subspace and keeps both properties, as far as the integrals are exact.
//! The solve checks them on its result and refuses one that breaks them
//! as a [`SolveError::NotPassive`]: `C_eff` must factor as `L Lᵀ` with
//! every pivot above 1e-12 of its diagonal entry, and so must `G` with
//! every pivot positive, once 1e-6 of `ω` times the largest diagonal
//! entry of `C_eff` is added to its diagonal as the allowance for the
//! accuracy of the integrals.
//!
//! Unlike the real Maxwell matrix, the entries of `G` and `C_eff` off the
//! diagonal carry no sign rule here: whether one pair of ports is a
//! passive branch is for the netlist writer to decide,
//! [`write_rc_subckt`](crate::spice::write_rc_subckt), which refuses a
//! matrix with a branch below zero.
//!
//! # Zero frequency and lossless stacks
//!
//! With every conductivity and loss tangent zero, the permittivities are
//! real at any frequency. The solve
//! is then [`solve_stratified`] itself, `C_eff` is its Maxwell matrix bit
//! for bit and every entry of `G` is exactly zero.
//!
//! At `frequency_hz = 0` the result is the same electrostatic matrix of
//! the real permittivities, with `G` exactly zero, whatever the slabs
//! conduct or lose. That is the limit `ω → ∞` of `C_eff`, where displacement
//! current swamps conduction, and it is *not* the limit `ω → 0⁺` of (2).
//! A conductive solve at DC obeys `∇·(σ ∇φ) = 0` inside a conductive
//! slab, which then holds no field of its own: a grounded substrate acts
//! as the ground plane under the oxide, and a conductor that touches a
//! conductive slab has a DC conductance to it. Ask for a small positive
//! frequency to approach that limit; ask for zero to get the capacitance
//! of the insulators alone.
//!
//! # Floating conductors
//!
//! A conductor of [`PanelMesh::floating`] is connected to nothing: it
//! carries no net charge, neither in phase nor lagging, and has no row or
//! column; `Y` is over the other conductors, as the
//! [capacitance](crate::capacitance#floating-conductors) solve has them.
//! With `f` floating and `g` held, it is the Schur complement of the
//! admittance with every conductor held,
//!
//! ```text
//!   Ŷ = Y_gg − Y_gf Y_ff⁻¹ Y_fg,                                          (6)
//! ```
//!
//! formed on the complex columns as the real solve forms it on the real
//! ones: one column per floating conductor against the factorisation of
//! `P̃`, and a small `L D Lᵀ` factorisation of `Y_ff` to combine them.
//! (6) is the admittance of the held conductors with the floating metal
//! in their field, so (4) holds for it with the charges constrained to
//! sum to zero on each floating conductor: it stores energy for every
//! excitation and generates none, and the passivity checks below run on
//! it as on a matrix without floating conductors. `cargo test --test
//! floating` holds (6) to the matrix with every conductor held, at three
//! frequencies over a conductive substrate.
//!
//! # Linear solve
//!
//! `P̃` has a positive definite real part by (4), so it factors as
//! `L D Lᵀ` without pivoting, the complex symmetric counterpart of the
//! real `L Lᵀ` (N. J. Higham, *Factorizing complex symmetric matrices
//! with positive definite real and imaginary parts*, Math. Comp. 67
//! (1998) 1591-1599, bounds the growth when both parts are definite). A
//! pivot whose real part is at or below 1e-12 of its diagonal entry is a
//! [`SolveError::Singular`]. The bound is not relied on alone: after each
//! excitation the mean potential of every panel is recomputed from the
//! charges and must meet [`SolveControl::potential_tolerance`], with up
//! to [`SolveControl::max_refinements`] steps of iterative refinement,
//! exactly as in the real solve. The matrix holds two doubles per pair of
//! panels, so a mesh above 5792 panels is a [`SolveError::TooManyPanels`];
//! [`solve_windowed_admittance`](crate::capacitance::solve_windowed_admittance) takes
//! such a mesh window by window.
//!
//! # Verification
//!
//! `cargo test --test capacitance lossy -- --nocapture` reproduces the
//! figures below with the default [`SolveControl`]; `cargo test --lib
//! capacitance` checks the complex arithmetic, the factorisation and the
//! complex point kernel against image series.
//!
//! The reference is the series admittance of two slabs between plates of
//! area `A`, an oxide of thickness `d_ox` that insulates and silicon of
//! thickness `d_si` that conducts, each slab its capacitor in parallel
//! with its conductance:
//!
//! ```text
//!   Y(ω) = A / (d_ox / (jω ε_ox) + d_si / (σ_si + jω ε_si))
//!        = jω (ε_ox A / d_ox) (1 + jω/ω_z) / (1 + jω/ω_p),                 (5)
//!   ω_z = σ_si / ε_si,     ω_p = σ_si / (ε_si + ε_ox d_si / d_ox),
//! ```
//!
//! with `A` in m², thicknesses in m, permittivities in F/m, `σ` in S/m
//! and `Y` in siemens. `ω_z` is the dielectric relaxation of silicon,
//! where `σ / (ω ε)` is one. Below the lower corner `ω_p` the substrate
//! is a ground plane and `Y → jω ε_ox A / d_ox`; above `ω_z` it is a
//! dielectric and `Y → jω A / (d_ox/ε_ox + d_si/ε_si)`.
//!
//! *Fringing.* (5) has no fringing field, and a bare plate of width 64
//! heights still collects 3.4% more than its area (the table of
//! [`stratified`](crate::capacitance::stratified)). The fixture is therefore a guarded
//! electrode, the Kelvin guard ring: a square centre plate of width `w`
//! inside a coplanar ring at the same potential, both sheets on the
//! oxide. With both ports at one volt the field under the centre is
//! uniform, and the current into the centre is the row sum
//! `Y[c][c] + Y[c][g]`. The ring is as wide as four stack heights, and
//! the fringe of its outer edge decays towards the centre as
//! `exp(−π x / h)` does between plates `h` apart. A
//! sheet in the open also collects on its upper face, through the air,
//! and that share falls only as the inverse of the width of the whole
//! assembly, so the guard has a roof as well: a sheet over plate and
//! ring, one oxide thickness above them, which leaves no field on the
//! upper face of the plate. Without the roof the same fixture is 1.75%
//! off at the highest frequency below.
//!
//! *Area.* The gap `g` between plate and ring is `w / 2000`. The flux
//! that lands in it divides between its two edges, so the plate collects
//! as the area out to the middle of the gap, `(w + g)²`, the effective
//! area of a guarded electrode. The drawn area `w²` is `2g/w` = 0.1%
//! less. The table gives the error against (5) with each.
//!
//! | Geometry and reference | Mesh sequence | Measured result |
//! | --- | --- | --- |
//! | Guarded plate: `w` 20 µm, `g` 0.01 µm, ring 20 µm, roof 1 µm above, on 1 µm of oxide (ε_r 3.9) over 4 µm of 10 Ω·cm silicon (ε_r 11.9, 10 S/m), grounded backside, air above. (5) with `ω_z` = 9.4908e10 rad/s (15.105 GHz) and `ω_p` = 0.4327 `ω_z` | One panel on the plate; ring and roof in 1, 2, 4 square frames of equal width: 10, 18, 34 panels | `\|Y − Y₅\| / \|Y₅\|` with the area to mid-gap. At 0.01 `ω_p` (65.364 MHz): 1.757e-3, 1.400e-4, 5.424e-5. At `ω_z`: 1.225e-2, 1.802e-3, 1.030e-4. At 100 `ω_z` (1.5105 THz): 1.621e-2, 2.693e-3, 1.015e-4. With the drawn area, 34 panels: 9.460e-4, 9.002e-4, 8.987e-4 |
//! | The same, against the two limits of (5) | 34 panels | At 0.01 `ω_p`, `Y` within 5.673e-3 of `jω ε_ox A / d_ox` and `C_eff` within 1.110e-4 of that 13.826 fF. At 100 `ω_z`, `Y` within 5.673e-3 of the series capacitors and `C_eff` within 7.693e-5 of their 5.9830 fF. (5) itself is 5.67e-3 from each limit there, nearly all of it conductance |
//! | Epi over bulk: the same electrode on 1 µm of oxide over 2 µm of 10 Ω·cm epi over 3 µm of 0.01 Ω·cm bulk (both ε_r 11.9; 10 and 10⁴ S/m), grounded backside. Three slabs in series | 34 panels | At 0.01, 1 and 100 times the relaxation of the epi: 5.425e-5, 6.741e-5, 6.605e-5. Against one merged 5 µm slab of 10 S/m the same results are 9.819e-3, 0.5077 and 0.5857 off |
//! | Three ports: two 4 µm squares 1 µm apart on the oxide and a 5 by 2 µm strip 0.6 µm above on a nitride (ε_r 7), over 4 µm of 10 S/m silicon, grounded or open backside | 1 µm cells, 42 panels | At 1e-4, 1 and 1e4 times relaxation: reciprocal within 1e-12 of `√(\|Y[i][i]\| \|Y[j][j]\|)`, `C_eff` and `G` both positive definite |
//! | The same ports, limits without conduction | 42 panels | Silicon of 1e-9 S/m at 1 GHz: `C_eff` within 3.2e-16 of the lossless matrix on the scale `√(C[i][i] C[j][j])`, `G` below 1.8e-10 of `ω` times it. 10 S/m at 1e6 times relaxation: `C_eff` within 7.0e-14 |
//!
//! Every solve in the table also passes the passivity checks above. The
//! figures at 1.5 THz test the formulas far above relaxation; the
//! quasi-static model itself does not hold for a real wafer there.
//!
//! *Dielectric loss.* `cargo test --test capacitance dielectric_loss --
//! --nocapture` reproduces these with the default [`SolveControl`], on the
//! guarded electrode above at 34 panels over a grounded backside with air
//! above. One 1 µm slab of ε_r 3.9, `(σ in S/m, tan δ)` of `(0, 0.02)`,
//! `(0.5, 0)`, `(0.5, 0.02)` and `(0, 2)`, at 0.1, 1, 10 and 100 GHz:
//! `G` is within 4.3e-5 of `ω C₀ ε_r tan δ + σ A / d` and `C_eff` within
//! 5.6e-5 of `C₀ ε_r`, with `C₀ = ε₀ A / d` and `A` to mid-gap. Two slabs,
//! 2 µm of ε_r 7 and `tan δ` 0.3 under 1 µm of ε_r 3.9 and `tan δ` 0.01, at
//! 0.1 and 10 GHz: (5) with complex permittivities, `G` within 1.1e-4 and
//! `C_eff` within 6.1e-5. On the three ports of the table with a different
//! `tan δ` in each slab, at 0.1 and 10 GHz, the windowed solve with a halo
//! that takes everything agrees with the dense one within 1e-9 of
//! `√(M[i][i] M[j][j])` for `M` either matrix. These are checks against
//! one-dimensional closed forms and between the two solves; no field solver
//! has been run with a dielectric loss.
//!
//! # Field-solver reference
//!
//! `cargo test --test geode_admittance -- --nocapture` compares `G` and
//! `C_eff` with `geode-fem` field solutions for thick conductors, which
//! the plate fixtures above do not cover: fringing and lateral coupling
//! through the substrate. The reference is
//! `pex/tests/fixtures/geode-admittance.json`, solved with `geode eqs`
//! 0.10.0 (`2241f4cb7492`, complex block, direct LU) on Gmsh 5.0.0
//! tetrahedral meshes by `scripts/geode-admittance-reference.py`; the test
//! calls neither program.
//!
//! *Cases.* Wires 10 by 1 by 0.5 µm, their bottom faces 0.5 µm above
//! 4 µm of silicon (`ε_r` 11.9), in oxide (`ε_r` 3.9). *Trace:* one wire,
//! 100 S/m, grounded backside. *Pair:* two wires 1 µm apart, 10 S/m, over
//! a grounded backside and over an open one with air below the silicon.
//! Each at 0.01, 1 and 100 times `f_p = σ / (2π (ε_si + ε_ox d_si / d_ox))`
//! with `d_ox` 0.5 µm, the pole of (5): 41.7 GHz at 100 S/m and 4.17 GHz at
//! 10 S/m.
//!
//! *Meshes and boxes.* Element sizes on the conductors of 0.4, 0.2 and
//! 0.1 µm (trace) and 0.5, 0.25 and 0.125 µm (pair), every other size in
//! proportion. Grounded backside: side and top walls 8 and 12 µm from the
//! wires, grounded and natural, the backside contact at zero. Open
//! backside: every wall grounded, at 200 µm, 2 mm, 20 mm and 200 mm, the
//! element size growing with distance; the lowest frequency needs
//! millimetres. *Panels:* cells of at most 2 µm graded once and twice
//! towards every edge; `pex` values are those of the second.
//!
//! The reference value is a Richardson extrapolation in the mesh, the
//! mean of the two wall conditions or the 20 mm value moved to the 200 mm
//! box. Its mesh error is the last change of the series; a `*` marks a
//! series that does not converge regularly, not extrapolated, with the
//! larger of its two changes as the error. The box error is the larger of
//! the half-difference of the wall conditions and the near-to-far change,
//! or the 20 to 200 mm step. The panel error is twice the change between
//! gradings. The difference must be within the sum of the three errors.
//! Each panel error must also stay below a fixed limit from the PEX-only
//! refinement study in `pex/tests/geode_admittance.rs`, so a faulty fine
//! solve cannot raise its own allowance. One coupling of each symmetric
//! pair is listed. Errors and differences are percentages of the reference
//! value.
//!
//! | Case | `f / f_p` | Entry | `pex` | `geode-fem` | Difference | Panel error | Mesh error | Box error |
//! |------|-----------|-------|-------|-------------|------------|-------------|------------|-----------|
//! | Trace | 0.01 | `G` self, nS | 8.9859 | 9.2239 | −2.6 % | 2.4 % | 3.8 % | 2.1 % |
//! | Trace | 0.01 | `C` self, fF | 1.9577 | 1.9760 | −0.9 % | 1.5 % | 3.9 % | 0.4 % |
//! | Trace | 1 | `G` self, µS | 70.0459 | 71.7772 | −2.4 % | 2.2 % | 3.9 % | 2.4 % |
//! | Trace | 1 | `C` self, fF | 1.8159 | 1.8293 | −0.7 % | 1.4 % | 4.0 % | 0.6 % |
//! | Trace | 100 | `G` self, µS | 323.2240 | 330.0740 | −2.1 % | 1.7 % | 4.5 % | 5.2 % |
//! | Trace | 100 | `C` self, fF | 1.3099 | 1.3116 | −0.1 % | 1.2 % | 4.0 % | 2.2 % |
//! | Pair, grounded | 0.01 | `G` self, nS | 0.7787 | 0.8132 | −4.2 % | 2.2 % | 18.7 % \* | 1.4 % |
//! | Pair, grounded | 0.01 | `G` coupling, nS | 0.3614 | 0.3764 | −4.0 % | 2.5 % | 2.9 % | 3.1 % |
//! | Pair, grounded | 0.01 | `C` self, fF | 2.0274 | 2.0610 | −1.6 % | 1.6 % | 5.2 % | 0.3 % |
//! | Pair, grounded | 0.01 | `C` coupling, fF | −0.3037 | −0.3171 | +4.2 % | 2.7 % | 8.3 % | 1.4 % |
//! | Pair, grounded | 1 | `G` self, µS | 5.8955 | 6.1525 | −4.2 % | 2.0 % | 15.6 % \* | 1.5 % |
//! | Pair, grounded | 1 | `G` coupling, µS | 2.4278 | 2.5278 | −4.0 % | 2.1 % | 3.0 % | 3.5 % |
//! | Pair, grounded | 1 | `C` self, fF | 1.9011 | 1.9386 | −1.9 % | 1.5 % | 5.3 % | 0.3 % |
//! | Pair, grounded | 1 | `C` coupling, fF | −0.3702 | −0.3862 | +4.1 % | 2.7 % | 7.3 % | 1.5 % |
//! | Pair, grounded | 100 | `G` self, µS | 26.0144 | 27.1983 | −4.4 % | 1.5 % | 5.8 % \* | 2.6 % |
//! | Pair, grounded | 100 | `G` coupling, µS | 5.4540 | 5.6888 | −4.1 % | 1.2 % | 2.9 % | 9.8 % |
//! | Pair, grounded | 100 | `C` self, fF | 1.4910 | 1.5279 | −2.4 % | 1.5 % | 5.2 % | 1.0 % |
//! | Pair, grounded | 100 | `C` coupling, fF | −0.4868 | −0.5091 | +4.4 % | 2.4 % | 6.2 % | 2.5 % |
//! | Pair, open | 0.01 | `G` self, nS | 5.8025 | 5.9821 | −3.0 % | 2.6 % | 5.9 % | 0.6 % |
//! | Pair, open | 0.01 | `G` coupling, nS | 5.3420 | 5.4692 | −2.3 % | 2.7 % | 5.8 % | 0.3 % |
//! | Pair, open | 0.01 | `C` self, fF | 2.0219 | 2.0447 | −1.1 % | 1.6 % | 4.7 % | 0.0 % |
//! | Pair, open | 0.01 | `C` coupling, fF | −0.3091 | −0.3180 | +2.8 % | 2.8 % | 8.4 % | 0.0 % |
//! | Pair, open | 1 | `G` self, µS | 6.9443 | 7.0480 | −1.5 % | 1.5 % | 5.0 % | 0.1 % |
//! | Pair, open | 1 | `G` coupling, µS | 3.1926 | 3.2374 | −1.4 % | 1.0 % | 1.7 % \* | 0.2 % |
//! | Pair, open | 1 | `C` self, fF | 1.5775 | 1.5940 | −1.0 % | 1.4 % | 4.4 % | 0.0 % |
//! | Pair, open | 1 | `C` coupling, fF | −0.6856 | −0.6971 | +1.6 % | 2.4 % | 6.7 % | 0.1 % |
//! | Pair, open | 100 | `G` self, µS | 19.0830 | 19.3769 | −1.5 % | 1.3 % | 5.0 % | 0.1 % |
//! | Pair, open | 100 | `G` coupling, µS | −1.6851 | −1.8348 | +8.2 % | 5.0 % | 24.1 % | 0.2 % |
//! | Pair, open | 100 | `C` self, fF | 1.2864 | 1.2975 | −0.9 % | 1.5 % | 4.3 % | 0.0 % |
//! | Pair, open | 100 | `C` coupling, fF | −0.6728 | −0.6817 | +1.3 % | 2.2 % | 5.7 % | 0.1 % |
//!
//! As found, every entry of `G` and `C_eff` at every frequency is within
//! its bound, the largest at 0.49 of it. `pex` is 0.1 to 4.4 % under the
//! reference in magnitude on the self entries, and within 4.4 % on the
//! couplings except the open pair's negative `G` coupling at `100 f_p`,
//! 8.2 % from a reference uncertain by 24 %. The bounds are set by the
//! mesh error of the reference, so the comparison does not state agreement
//! below those percentages. A substrate conductivity three times too high,
//! and a frequency three times too high, are each refused at `f_p`.
//!
//! Each `pex` matrix is reciprocal and passive. At `f_p` the trace's
//! network, played back by [`write_rc_subckt`](crate::spice::write_rc_subckt),
//! matches `Y` in `ngspice`; the pair has a positive mutual conductance and
//! the writer refuses it as [`Error::NegativeBranch`](crate::spice::Error).

use super::stratified::{Kernel, Scalar, StratifiedMedium};
use super::{
    factor_ldl, refined, solve_stratified, substitute_ldl, validated, Eliminated, Facet, Maxwell,
    PanelMesh, Rules, SolveControl, SolveError, EPSILON_0, PI, PIVOT_FLOOR,
};
use std::ops::{Add, Div, Mul, Sub};

/// Largest mesh one complex dense solve takes. The matrix holds two
/// doubles per pair of panels, 512 MiB at this limit.
pub(crate) const MAX_COMPLEX_PANELS: usize = 5792;

/// The conductance matrix may fall short of positive semidefinite by this
/// fraction of `ω` times the largest diagonal entry of `C_eff`, the
/// accuracy of the kernel integrals, and no more.
const PASSIVITY_FLOOR: f64 = 1e-6;

/// A complex number in Cartesian form.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Complex {
    pub(crate) re: f64,
    pub(crate) im: f64,
}

impl Add for Complex {
    type Output = Self;
    #[inline]
    fn add(self, other: Self) -> Self {
        Self {
            re: self.re + other.re,
            im: self.im + other.im,
        }
    }
}

impl Sub for Complex {
    type Output = Self;
    #[inline]
    fn sub(self, other: Self) -> Self {
        Self {
            re: self.re - other.re,
            im: self.im - other.im,
        }
    }
}

impl Mul for Complex {
    type Output = Self;
    #[inline]
    fn mul(self, other: Self) -> Self {
        Self {
            re: self.re * other.re - self.im * other.im,
            im: self.re * other.im + self.im * other.re,
        }
    }
}

impl Mul<f64> for Complex {
    type Output = Self;
    #[inline]
    fn mul(self, factor: f64) -> Self {
        Self {
            re: self.re * factor,
            im: self.im * factor,
        }
    }
}

impl Div<f64> for Complex {
    type Output = Self;
    #[inline]
    fn div(self, divisor: f64) -> Self {
        Self {
            re: self.re / divisor,
            im: self.im / divisor,
        }
    }
}

impl Div for Complex {
    type Output = Self;
    /// Scaled by the larger part of the divisor, so that no square of a
    /// part is formed (R. L. Smith, *Algorithm 116: Complex division*,
    /// Commun. ACM 5(8) (1962) 435).
    #[inline]
    fn div(self, other: Self) -> Self {
        if other.re.abs() >= other.im.abs() {
            let ratio = other.im / other.re;
            let scale = other.re + other.im * ratio;
            Self {
                re: (self.re + self.im * ratio) / scale,
                im: (self.im - self.re * ratio) / scale,
            }
        } else {
            let ratio = other.re / other.im;
            let scale = other.re * ratio + other.im;
            Self {
                re: (self.re * ratio + self.im) / scale,
                im: (self.im * ratio - self.re) / scale,
            }
        }
    }
}

impl Scalar for Complex {
    const ZERO: Self = Self { re: 0.0, im: 0.0 };
    const ONE: Self = Self { re: 1.0, im: 0.0 };
    fn modulus(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn real(self) -> f64 {
        self.re
    }
}

/// Result of [`solve_admittance`]: `Y = G + jω C_eff` at one frequency.
#[derive(Debug, Clone, PartialEq)]
pub struct Admittance {
    /// The ports: conductor IDs in the order of [`PanelMesh::conductors`],
    /// which is the order of the rows and columns of both matrices,
    /// without the conductors that float: they have no row and no column.
    pub conductors: Vec<String>,
    /// The frequency of the solve in hertz.
    pub frequency_hz: f64,
    /// Conductance matrix `G = Re Y` in siemens. Exactly zero in every
    /// entry at zero frequency and when no slab conducts or has a loss.
    pub conductance: Vec<Vec<f64>>,
    /// Capacitance matrix `C_eff = Im Y / ω` in farads: `capacitance[i][j]`
    /// is the charge on conductor `i`, in phase with one volt on conductor
    /// `j`, every other conductor and the reference at zero. At zero
    /// frequency, and when no slab conducts or has a loss, the electrostatic Maxwell
    /// matrix of the real permittivities.
    pub capacitance: Vec<Vec<f64>>,
}

impl Admittance {
    /// The angular frequency `ω = 2π f` in radians per second.
    pub fn omega(&self) -> f64 {
        2.0 * PI * self.frequency_hz
    }

    /// `Y[row][column]` in siemens as its real and imaginary parts,
    /// `[G, ω C_eff]`: the current into conductor `row` per volt on
    /// conductor `column` under `exp(jωt)`.
    ///
    /// # Panics
    ///
    /// When `row` or `column` is not below the number of conductors.
    pub fn admittance(&self, row: usize, column: usize) -> [f64; 2] {
        [
            self.conductance[row][column],
            self.omega() * self.capacitance[row][column],
        ]
    }
}

/// The first pivot of the `L Lᵀ` factorisation of the symmetric part of
/// `matrix` plus `shift` on its diagonal that is not above `floor` of its
/// diagonal entry; `None` when that shifted matrix is positive definite.
fn failing_pivot(matrix: &[Vec<f64>], shift: f64, floor: f64) -> Option<f64> {
    let n = matrix.len();
    let mut lower = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let dot: f64 = (0..j).map(|k| lower[i][k] * lower[j][k]).sum();
            let entry = 0.5 * (matrix[i][j] + matrix[j][i]) - dot;
            if i == j {
                let pivot = entry + shift;
                if pivot.is_nan() || pivot <= floor * (matrix[i][i] + shift) {
                    return Some(pivot);
                }
                lower[i][i] = pivot.sqrt();
            } else {
                lower[i][j] = entry / lower[j][j];
            }
        }
    }
    None
}

/// The complex symmetric Galerkin potential matrix of `facets` in the slabs
/// of `kernel`, each pair integrated once, and factored as `L D Lᵀ`: the
/// upper triangle with `L` below it, and `D`.
pub(super) fn assembled_complex(
    facets: &[Facet],
    kernel: &mut Kernel<'_, Complex>,
    rules: &Rules,
    control: &SolveControl,
) -> Result<(Vec<Complex>, Vec<Complex>), SolveError> {
    let count = facets.len();
    let mut matrix = vec![Complex::ZERO; count * count];
    for first in 0..count {
        for second in first..count {
            let value = kernel
                .integral(&facets[first], &facets[second], rules, control)
                .ok()
                .filter(|value| value.modulus().is_finite())
                .ok_or(SolveError::IntegralNotConverged { first, second })?;
            matrix[first * count + second] = value;
        }
    }
    let diagonal =
        factor_ldl(&mut matrix, count).map_err(|panel| SolveError::Singular { panel })?;
    Ok((matrix, diagonal))
}

/// The complex permittivity of every region of `medium` at the positive
/// angular frequency `omega`, relative to vacuum; `None` when one overflows.
pub(super) fn permittivities(medium: &StratifiedMedium, omega: f64) -> Option<Vec<Complex>> {
    let eps: Vec<Complex> = medium
        .regions()
        .map(|(epsilon_r, sigma, loss)| Complex {
            re: epsilon_r,
            im: -sigma / (omega * EPSILON_0) - loss,
        })
        .collect();
    eps.iter().all(|e| e.modulus().is_finite()).then_some(eps)
}

/// The passivity checks of the [module](self#reciprocity-and-passivity): the
/// failing pivot of `C_eff` as `(false, pivot)`, or of `G` as `(true,
/// pivot)`; `None` for matrices of a passive network.
pub(super) fn not_passive(
    capacitance: &[Vec<f64>],
    conductance: &[Vec<f64>],
    omega: f64,
) -> Option<(bool, f64)> {
    if let Some(value) = failing_pivot(capacitance, 0.0, PIVOT_FLOOR) {
        return Some((false, value));
    }
    let largest = (0..capacitance.len())
        .map(|i| capacitance[i][i])
        .fold(0.0, f64::max);
    failing_pivot(conductance, PASSIVITY_FLOOR * omega * largest, 0.0).map(|value| (true, value))
}

/// Solves the admittance matrix `Y = G + jω C_eff` of the conductors of
/// `panels` in the layered `medium` at `frequency_hz` hertz, under the
/// time dependence `exp(jωt)`.
///
/// Each slab enters with the complex permittivity
/// `ε − jε₀ε'' − jσ/ω`; the module documentation gives the model, its units
/// and its checks. With every conductivity and loss tangent zero the solve is
/// [`solve_stratified`] and `G` is exactly zero. At zero frequency it is
/// the same electrostatic solve of the real permittivities, which is not
/// the limit of a conductive solve at DC.
///
/// A panel may lie on a face between slabs or end there. A panel that
/// straddles a face where the permittivity or, at a positive frequency,
/// the conductivity or loss tangent changes must be split by the caller.
///
/// # Errors
///
/// A frequency that is negative or not finite is a
/// [`SolveError::InvalidFrequency`], as is a positive one so small that
/// the complex permittivity of a conductive slab overflows. Everything
/// [`solve_stratified`] refuses is refused here, floating conductors
/// included, a mesh above 5792 panels at a positive frequency over a
/// conductive or lossy slab among it. A result that is not passive is a
/// [`SolveError::NotPassive`].
pub fn solve_admittance(
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    frequency_hz: f64,
    control: &SolveControl,
) -> Result<Admittance, SolveError> {
    solve_admittance_charges(panels, medium, frequency_hz, control).map(|solve| solve.admittance)
}

/// The result of [`solve_admittance_charges`]: the [`Admittance`] and the
/// charge of every panel behind it, which
/// [`rc::extract_multilayer_admittance`](crate::rc::extract_multilayer_admittance)
/// spreads along the nets.
#[derive(Debug, Clone, PartialEq)]
pub struct AdmittanceCharges {
    /// The conductor-level admittance, as [`solve_admittance`] gives it.
    pub admittance: Admittance,
    /// `C_eff` and `Re q`, the panel charges in phase with the excitations.
    pub(crate) capacitance: Maxwell,
    /// `G` in the place of the matrix and `−ω Im q`, the conduction current
    /// of every panel, in siemens in the place of the charges.
    pub(crate) conductance: Maxwell,
}

/// [`solve_admittance`] that keeps the charge of every panel.
///
/// # Errors
///
/// As [`solve_admittance`].
pub fn solve_admittance_charges(
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    frequency_hz: f64,
    control: &SolveControl,
) -> Result<AdmittanceCharges, SolveError> {
    if !(frequency_hz.is_finite() && frequency_hz >= 0.0) {
        return Err(SolveError::InvalidFrequency(frequency_hz));
    }
    if frequency_hz == 0.0 || medium.is_lossless() {
        let maxwell = solve_stratified(panels, medium, control)?;
        let mut conductance = maxwell.clone();
        for row in conductance
            .matrix
            .iter_mut()
            .chain(&mut conductance.charges)
        {
            row.fill(0.0);
        }
        return Ok(AdmittanceCharges {
            admittance: Admittance {
                conductors: maxwell.conductors.clone(),
                frequency_hz,
                conductance: conductance.matrix.clone(),
                capacitance: maxwell.matrix.clone(),
            },
            capacitance: maxwell,
            conductance,
        });
    }
    let omega = 2.0 * PI * frequency_hz;
    let eps = permittivities(medium, omega).ok_or(SolveError::InvalidFrequency(frequency_hz))?;
    let (facets, _) = validated(
        panels,
        control,
        medium.ground(),
        Some(medium),
        MAX_COMPLEX_PANELS,
    )?;
    let count = facets.len();
    let conductors = panels.conductors.len();

    let rules = Rules::new();
    let mut kernel = Kernel::new(medium, eps, &facets);
    let (matrix, diagonal) = assembled_complex(&facets, &mut kernel, &rules, control)?;

    // The permittivities are relative, so charge is density times 4π ε₀.
    let scale = 4.0 * PI * EPSILON_0;
    let areas: Vec<f64> = facets.iter().map(|facet| facet.area).collect();
    let mut solve = |rhs: Vec<Complex>, excited: usize| -> Result<Vec<Complex>, SolveError> {
        refined(&matrix, &facets, &rhs, control, excited, None, |rhs| {
            substitute_ldl(&matrix, &diagonal, count, rhs)
        })
    };
    // The floating conductors are eliminated from every excitation as the
    // real solve eliminates them, on the complex columns.
    let eliminated = if panels.floating.is_empty() {
        None
    } else {
        let (groups, conductors) = super::floating_groups(panels);
        Some(Eliminated::new(
            groups, conductors, &areas, scale, &mut solve,
        )?)
    };
    let rows = panels.rows();
    let held: Vec<usize> = (0..conductors).filter(|&c| rows[c].is_some()).collect();
    let mut columns = Vec::with_capacity(held.len());
    let mut charges = Vec::with_capacity(held.len());
    for &excited in &held {
        let rhs: Vec<Complex> = panels
            .panels
            .iter()
            .zip(&facets)
            .map(|(panel, facet)| Complex {
                re: if panel.conductor == excited {
                    facet.area
                } else {
                    0.0
                },
                im: 0.0,
            })
            .collect();
        let density = refined(
            &matrix,
            &facets,
            &rhs,
            control,
            excited,
            eliminated.as_ref(),
            |rhs| substitute_ldl(&matrix, &diagonal, count, rhs),
        )?;
        let mut sums = vec![Complex::ZERO; conductors];
        let charge: Vec<Complex> = density
            .iter()
            .zip(&facets)
            .map(|(&x, facet)| x * (scale * facet.area))
            .collect();
        for (panel, &q) in panels.panels.iter().zip(&charge) {
            sums[panel.conductor] = sums[panel.conductor] + q;
        }
        columns.push(sums);
        charges.push(charge);
    }
    let ports = held.len();
    // Y = jω C̃: the charge in phase is C_eff and the charge that lags by
    // a quarter period is the conduction current over ω.
    let entries = |part: fn(Complex) -> f64| -> Vec<Vec<f64>> {
        (0..ports)
            .map(|row| {
                columns
                    .iter()
                    .map(|column| part(column[held[row]]))
                    .collect()
            })
            .collect()
    };
    let capacitance = entries(|c| c.re);
    let lagging = entries(|c| -c.im);
    let conductance: Vec<Vec<f64>> = lagging
        .iter()
        .map(|row| row.iter().map(|c| omega * c).collect())
        .collect();

    if let Some((conductance, value)) = not_passive(&capacitance, &conductance, omega) {
        return Err(SolveError::NotPassive { conductance, value });
    }
    let conductors: Vec<String> = held.iter().map(|&c| panels.conductors[c].clone()).collect();
    let panel_charges = |matrix: &[Vec<f64>], part: &dyn Fn(Complex) -> f64| {
        Maxwell::of_mesh(
            panels,
            conductors.clone(),
            matrix.to_vec(),
            charges
                .iter()
                .map(|column| column.iter().map(|&q| part(q)).collect())
                .collect(),
        )
    };
    Ok(AdmittanceCharges {
        capacitance: panel_charges(&capacitance, &|q| q.re),
        conductance: panel_charges(&conductance, &|q| -omega * q.im),
        admittance: Admittance {
            conductors,
            frequency_hz,
            conductance,
            capacitance,
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::capacitance::residual;
    use crate::capacitance::{factor_ldl as factor, substitute_ldl as substitute};

    fn c(re: f64, im: f64) -> Complex {
        Complex { re, im }
    }

    fn close(a: Complex, b: Complex, rtol: f64) {
        assert!(
            (a - b).modulus() <= rtol * a.modulus().max(b.modulus()),
            "{a:?} vs {b:?}"
        );
    }

    #[test]
    fn complex_arithmetic_obeys_the_field_identities() {
        let (a, b) = (c(1.5, -2.0), c(-0.25, 3.0));
        assert_eq!(a + b, c(1.25, 1.0));
        assert_eq!(a - b, c(1.75, -5.0));
        // (1.5 − 2j)(−0.25 + 3j) = −0.375 + 4.5j + 0.5j + 6.
        assert_eq!(a * b, c(5.625, 5.0));
        assert_eq!(a * 2.0, c(3.0, -4.0));
        assert_eq!(a / 2.0, c(0.75, -1.0));
        assert_eq!(c(3.0, -4.0).modulus(), 5.0);
        assert_eq!(c(0.0, 1.0) * c(0.0, 1.0), c(-1.0, 0.0));
        // Both branches of the division, and parts whose squares overflow.
        for (x, y) in [
            (a, b),
            (b, a),
            (c(1.0, 0.0), c(0.0, 1e-3)),
            (c(1e200, -1e200), c(3e180, 1e200)),
            (c(1e-200, 1e-200), c(-2e-200, 1e-190)),
        ] {
            close((x / y) * y, x, 4.0 * f64::EPSILON);
        }
        assert_eq!(c(1.0, 0.0) / c(0.0, 1.0), c(0.0, -1.0));
        assert!(!(c(1.0, 0.0) / Complex::ZERO).modulus().is_finite());
        assert!(!c(f64::NAN, 0.0).modulus().is_finite());
        assert_eq!(Complex::default(), Complex::ZERO);
    }

    /// A complex symmetric matrix with a positive definite real part: the
    /// upper triangle, row by row.
    fn accretive(n: usize) -> Vec<Complex> {
        let mut matrix = vec![Complex::ZERO; n * n];
        for i in 0..n {
            for j in i..n {
                let gap = (j - i) as f64;
                matrix[i * n + j] = c(
                    1.0 / (1.0 + gap * gap) + if i == j { 1.0 } else { 0.0 },
                    0.3 / (1.0 + gap) * ((i + j) as f64 * 0.7).cos(),
                );
            }
        }
        matrix
    }

    #[test]
    fn the_complex_factor_solves_and_refuses_a_singular_matrix() {
        let n = 7;
        let original = accretive(n);
        let entry = |i: usize, j: usize| original[i.min(j) * n + i.max(j)];
        let expected: Vec<Complex> = (0..n).map(|i| c(1.0 - i as f64, 0.5 * i as f64)).collect();
        let rhs: Vec<Complex> = (0..n)
            .map(|i| (0..n).fold(Complex::ZERO, |sum, j| sum + entry(i, j) * expected[j]))
            .collect();
        let mut matrix = original.clone();
        let diagonal = factor(&mut matrix, n).unwrap();
        // The upper triangle is left alone and L D Lᵀ reproduces it.
        for i in 0..n {
            for j in i..n {
                assert_eq!(matrix[i * n + j], original[i * n + j]);
                let l = |row: usize, k: usize| {
                    if k == row {
                        Complex::ONE
                    } else {
                        matrix[row * n + k]
                    }
                };
                let product = (0..=i).fold(Complex::ZERO, |sum, k| {
                    sum + l(i, k) * diagonal[k] * l(j, k)
                });
                close(product, original[i * n + j], 1e-13);
            }
        }
        let x = substitute(&matrix, &diagonal, n, &rhs);
        for (got, want) in x.iter().zip(&expected) {
            close(*got, *want, 1e-12);
        }
        let left = residual(&matrix, n, &x, &rhs);
        assert!(left.iter().all(|r| r.modulus() < 1e-13));
        let left = residual(&matrix, n, &vec![Complex::ZERO; n], &rhs);
        assert_eq!(left, rhs);

        // Two equal rows: the second pivot vanishes.
        let mut singular = vec![c(2.0, 1.0), c(2.0, 1.0), Complex::ZERO, c(2.0, 1.0)];
        assert_eq!(factor(&mut singular, 2), Err(1));
        let mut not_a_number = vec![c(f64::NAN, 0.0)];
        assert_eq!(factor(&mut not_a_number, 1), Err(0));
        // A real part that is not positive is no potential matrix.
        let mut negative = vec![c(-1.0, 0.5)];
        assert_eq!(factor(&mut negative, 1), Err(0));
    }

    #[test]
    fn the_definiteness_check_reads_the_symmetric_part() {
        let definite = vec![vec![2.0, -1.0], vec![-1.0, 2.0]];
        assert_eq!(failing_pivot(&definite, 0.0, PIVOT_FLOOR), None);
        // Eigenvalues 3 and −1.
        let indefinite = vec![vec![1.0, 2.0], vec![2.0, 1.0]];
        assert_eq!(failing_pivot(&indefinite, 0.0, 0.0), Some(-3.0));
        // Semidefinite: refused bare, taken with any allowance.
        let semidefinite = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
        assert_eq!(failing_pivot(&semidefinite, 0.0, 0.0), Some(0.0));
        assert_eq!(failing_pivot(&semidefinite, 1e-9, 0.0), None);
        // Only the symmetric part counts.
        let skewed = vec![vec![2.0, 5.0], vec![-7.0, 2.0]];
        assert_eq!(failing_pivot(&skewed, 0.0, 0.0), None);
        assert!(failing_pivot(&[vec![f64::NAN]], 0.0, 0.0).is_some());
        assert_eq!(failing_pivot(&[], 0.0, 0.0), None);
    }
}
