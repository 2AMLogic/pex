//! Surface panels of multilayer conductors, and the Maxwell capacitance
//! matrix of the conductors in a homogeneous dielectric.
//!
//! # Input
//!
//! A [`Geometry`] names a [`Stackup`], the length `dbu_um` of one integer
//! coordinate unit, a [`SurfaceConvention`] and the [`Shape`]s drawn on the
//! stackup's conductor layers. A shape is one outline-with-holes region of
//! integer vertices and edges of any slope, exactly as `pex::resistance`
//! accepts, placed on a named layer that fixes its height and tagged with
//! the ID of its electrical conductor. Shapes that share an ID are one
//! equipotential whatever layer they lie on; an ID of
//! [`Geometry::floating`] is one nothing holds, which floats. [`mesh`]
//! moves every shape
//! by the etch bias of its layer, cuts it into panels and returns them in
//! a deterministic order, each with its conductor. It validates geometry
//! alone and solves no field. [`solve`] takes the panels and a [`Medium`]
//! and returns the capacitance matrix, as the sections from the field
//! solve on describe.
//!
//! # Units
//!
//! Coordinates are integers in database units and `dbu_um` is the length
//! of one unit in micrometres, 0.001 for a 1 nm database unit. Heights
//! come from the stackup, also in micrometres, and so does the height of
//! a ground plane. Panels are returned in SI:
//! a vertex is `x · dbu_um · 1e-6` metres and an area `A · dbu_um² ·
//! 1e-12` square metres, so a 10 000 by 5 000 unit rectangle at `dbu_um`
//! 0.001 covers 50 µm² = 5e-11 m² whatever unit it was drawn in.
//! Capacitances are in farads and panel charges in coulombs per volt.
//!
//! # Etch bias
//!
//! A shape is meshed as its layer etches it, not as drawn: before any
//! other check of its geometry, [`mesh`] moves its outline and holes by
//! [`ConductorLayer::etch_bias_um`](crate::stackup::ConductorLayer::etch_bias_um)
//! with [`bias::apply`], which defines the quantity and its refusals, a
//! database unit being `dbu_um`. The mesh is that of the same shapes
//! drawn at their final size on layers of zero bias, panel for panel; the
//! two give the same matrix, bit for bit. Edges of any slope are biased,
//! the corners of a 45 degree edge within the rounding of the database
//! grid. A layer of zero bias leaves its shapes as they are, and a bias
//! that cannot be applied is an [`Error::EtchBias`] naming the shape.
//!
//! # Surface convention
//!
//! [`SurfaceConvention::ThinSheet`] gives each shape one sheet of
//! [`Surface::Midplane`] panels at its mid-height `z_bottom_um +
//! thickness_um / 2`, normal `+z` by convention, for a conductor thin
//! against the distances to its neighbours.
//! [`SurfaceConvention::FiniteThickness`] gives it a [`Surface::Top`]
//! face at `z_bottom_um + thickness_um` with normal `+z`, a
//! [`Surface::Bottom`] face at `z_bottom_um` with normal `-z`, and
//! [`Surface::Sidewall`] panels along every edge of the outline and of
//! every hole, from the bottom face to the top, with the normal pointing
//! away from the metal: outward along the outline and into each hole.
//! Slots are cut out of every face; a shape inside another's slot is a
//! separate island.
//!
//! # Panels
//!
//! The footprint of a shape is cut by vertical lines through every vertex
//! into slabs, each a stack of trapezoids between an upper and a lower
//! edge, the slab decomposition of a simple polygon (de Berg, Cheong, van
//! Kreveld and Overmars, *Computational Geometry: Algorithms and
//! Applications*, 3rd ed., Springer 2008, chapter 3). Within a slab no
//! edge ends or meets another, so the trapezoids tile the footprint
//! exactly, holes included, whatever the slopes. [`MeshControl::max_edge_um`]
//! then cuts each trapezoid into columns and each column into rows, so
//! that no panel is wider than that on either axis of the drawing and no
//! wall panel is longer or taller, give or take a relative 1e-9 that keeps
//! a rounded ratio from adding a cut; the largest edge may be infinite,
//! which leaves one panel per trapezoid. A panel is a convex triangle or
//! quadrilateral whose vertices run counter-clockwise seen from outside
//! the metal, so the right-hand rule gives its normal; a fan from the
//! first vertex triangulates it. Its `area` and `centroid` are its area
//! and area centroid, and its `conductor` indexes
//! [`PanelMesh::conductors`].
//!
//! [`MeshControl::edge_grading`] then grades the cells towards the edges
//! of the conductor, where its charge crowds, as the inverse square root
//! of the distance (Jackson, section 2.11). Each level halves the
//! outermost cells of the level before, so a cell `k` levels in is `2⁻ᵏ`
//! of the even cell and the mesh of one level refines that of the level
//! before it.
//!
//! *Which cells.* The rows of every column are graded towards the lower
//! and the upper edge of its band, which are always edges of the outline
//! or of a hole. Its columns are graded towards a side of the band that a
//! vertical edge of a ring lies on, in whole or in part; a side the metal
//! runs on across, a seam between two slabs, is left even. A wall is
//! graded in height towards the rims of the two faces, and along its
//! edge towards each end where the ring turns, a corner it shares with
//! the wall there; a vertex the ring runs straight through is a seam,
//! and nothing is graded towards it. An edge of any slope is graded: the
//! rows of a slanted band narrow onto it, and its ends are corners of
//! the wall.
//!
//! *Narrow slabs and bands.* Every slab, band and wall is graded from
//! its own cells, so one narrower than `max_edge_um`, as a nearby hole
//! vertex makes, is one cell halved like any other: after `k` levels its
//! cells by the edge are `2⁻ᵏ` of its width, finer than
//! `max_edge_um / 2ᵏ`.
//!
//! *One cell against two edges.* The first level cuts a single cell in
//! the middle from both ends at once, and keeps that cut once: no panel
//! of no width appears, and the next levels cut at a quarter, and so on.
//!
//! *Deep grading.* A halving that `f64` cannot tell from the cut before
//! it adds none, so the panel count saturates, near 1 126 cells on an
//! axis. A grading past what the panel limit or the arithmetic holds is
//! an [`Error::MeshTooLarge`] or an [`Error::GeometryOverflow`], never a
//! panel of no area.
//!
//! # Contacts
//!
//! A conductor's panels are its equipotential contact with the field: the
//! solver holds every panel of one [`Panel::conductor`] at one potential,
//! unless the conductor [floats](#floating-conductors), and maps its
//! charges back through that index, whatever layers the
//! conductor's shapes lie on. Via cuts between layers are not drawn here;
//! shapes of one conductor on layers apart in height are joined by their
//! ID alone.
//!
//! # Order
//!
//! Conductors are numbered in order of first appearance among the shapes.
//! Panels follow the shapes in input order. Within a shape come the top
//! face, or the mid-plane sheet, then the bottom face, then the walls of
//! the outline's edges, then those of each hole's edges. A face runs over
//! the slabs from left to right, over the bands of a slab from bottom to
//! top, over the columns of a band from left to right and over the rows
//! of a column from bottom to top. A wall follows the edges of its ring
//! from the ring's lowest vertex, the leftmost of those, bottom to top
//! along each edge. Rings are oriented and turned to that vertex on
//! input, so a shape meshes exactly the same whatever orientation and
//! first vertex its rings were drawn with. A floating conductor is meshed
//! and numbered like any other: what sets it apart is kept apart, in
//! [`PanelMesh::floating`].
//!
//! # Overlap policy
//!
//! Two shapes whose layers overlap in height, touching included, may not
//! meet in the drawing, whether they overlap or only touch along an edge
//! or at a corner: shapes of different conductors would be shorted, an
//! [`Error::IncompatibleOverlap`]; shapes of one conductor would count
//! one surface twice, an [`Error::CoincidentConductor`], so the caller
//! merges them into one polygon first. Shapes on layers apart in height
//! overlap freely, which is the point of a capacitor. The check is exact
//! and runs before any panel is cut, so no refinement changes its answer.
//!
//! With a nonzero etch bias it runs twice, on the shapes as drawn and
//! again on them as etched. Shapes that meet as drawn are refused whatever
//! the bias would do to them: a negative bias that would pull two shapes
//! of different conductors apart does not make their drawing one the
//! engine accepts, and shapes of one conductor that touch are not merged
//! by it. Shapes that meet only as etched are refused the same way, since
//! the etched metal is what carries the charge: two conductors a positive
//! bias brings together are shorted.
//!
//! # Arithmetic
//!
//! Slab boundaries are vertex coordinates, so every edge height on one is
//! a rational number. The mesh keeps those heights and the comparisons
//! that pair edges into bands exact in 128-bit integers, the same
//! predicates as `pex::resistance`, and rounds each panel vertex once.
//! The exact area of a footprint is the sum of its panel areas up to that
//! rounding; `pex/tests/capacitance.rs` checks it within 1e-9 of the
//! analytic area at several refinements and gradings, slanted edges and
//! holes included. A panel whose positive area vanishes in `f64` is an
//! [`Error::GeometryOverflow`], never a rounded or zero-area panel.
//!
//! # Field solve
//!
//! [`solve_stratified`] resolves the dielectric layers of a [`Stackup`]
//! through [`StratifiedMedium::new`], with an open upper half-space
//! and either an open or grounded [`Backside`]. The [`stratified`]
//! module gives the Green function, quadrature and benchmark results.
//!
//! [`solve_admittance`] takes the same stack with the conductivity of
//! each slab and a frequency, and returns the complex shunt admittance
//! `Y = G + jω C_eff` of the conductors over a lossy substrate. The
//! [`admittance`] module gives the model, its conventions and units, and
//! its checks against the series admittance of an oxide on silicon.
//!
//! [`solve`] places the conductors in one uniform dielectric of relative
//! permittivity `epsilon_r` and returns their Maxwell capacitance matrix.
//! The fields are static. Each conductor is an equipotential and carries
//! its charge on its surface, with a density `σ` taken constant on each
//! panel. The potential of that charge is
//!
//! ```text
//!   φ(r) = ∫ G(r, r′) σ(r′) dS′,     G(r, r′) = 1 / (4π ε₀ ε_r |r − r′|),   (1)
//! ```
//!
//! Coulomb's law with the potential zero at infinity, which is
//! [`Boundary::Open`]. [`Boundary::GroundPlane`] puts a grounded
//! conducting plane at height `z₀` below every panel, with the dielectric
//! filling the half space above it. By the method of images (J. D.
//! Jackson, *Classical Electrodynamics*, 3rd ed., Wiley 1999, section
//! 2.1) the plane acts on that half space as the opposite charge at the
//! mirror point `r̄′` does:
//!
//! ```text
//!   G(r, r′) = (1 / |r − r′| − 1 / |r − r̄′|) / (4π ε₀ ε_r),
//!   r̄′ = (x′, y′, 2 z₀ − z′),                                             (2)
//! ```
//!
//! which is zero for `r` on the plane. The potential of a conductor is
//! imposed on each of its panels in the mean, the Galerkin form of the
//! method of moments (R. F. Harrington, *Field Computation by Moment
//! Methods*, Macmillan 1968). With `q_j` the charge of panel `j`, `A_j`
//! its area and `V_i` the potential of the conductor of panel `i`,
//!
//! ```text
//!   Σ_j P_ij q_j = V_i,     P_ij = (1 / (A_i A_j)) ∫_i ∫_j G(r, r′) dS′ dS.  (3)
//! ```
//!
//! `P` is symmetric because `G` is, and positive definite because
//! `qᵀ P q / 2` is the energy of the charges `q`. Each conductor in turn
//! is held at 1 V with every other at 0 V, (3) is solved for the panel
//! charges, and their sums over the panels of each conductor are one
//! column of the matrix (Jackson, section 1.11, for the coefficients of
//! capacitance): `C[i][j]` is the charge on conductor `i` per volt on
//! conductor `j`, rows and columns in the order of
//! [`PanelMesh::conductors`]. With `S` the matrix that is one where panel
//! `p` belongs to conductor `i`, `C = Sᵀ P⁻¹ S`, so `C` is reciprocal and
//! positive definite as `P` is. The capacitance between conductors `i`
//! and `j` is `−C[i][j]`, and the sum of row `i` is the capacitance of
//! conductor `i` to the ground plane, or to infinity when there is none.
//!
//! # Floating conductors
//!
//! [`Geometry::floating`] names the conductors nothing holds, dummy metal
//! fill before all: [`mesh`] keeps them as [`PanelMesh::floating`], and
//! every solve, dense, stratified, windowed and of the admittance, gives
//! each the constraint its isolation imposes, zero net charge, in place of
//! a potential. A floating conductor has no row and no column: the result
//! is over the conductors that remain, in their order, and is that of the
//! metal with the floating pieces left to take the potential that makes
//! their charge vanish, which passes coupling on where a piece held at
//! zero volts would screen it. With the floating set `f` and the rest
//! `g`, it is the Schur complement of the matrix with every conductor
//! held,
//!
//! ```text
//!   Ĉ = C_gg − C_gf C_ff⁻¹ C_fg,                                         (8)
//! ```
//!
//! and the panel charges are a combination of the columns of that solve:
//! the excitation of `j` in `g` with `f` floating is its excitation with
//! everything held, less `Σ_f (C_ff⁻¹ C_fg)[f][j]` times the excitation of
//! `f` with everything held. The solve forms (8) directly, and no matrix
//! over the floating conductors is filled whole: for each floating
//! conductor `f`, once per factorisation, the panel densities of its own
//! excitation `x_f = P⁻¹ D s_f` are solved as any excitation is, `D` the
//! panel areas and `s_f` the indicator of its panels; each excitation
//! `x₀` of a held conductor is then corrected to `x₀ − Σ_f φ_f x_f` with
//! `φ` the solution of `M φ = b`, where `M[f′][f]` is the charge on `f′`
//! per volt on `f` and `b[f′]` that on `f′]` per volt on the excited
//! conductor, both read off those columns. `M` is the `C_ff` of (8),
//! positive definite as a principal submatrix of a positive definite
//! matrix; a pivot of its `L D Lᵀ` factorisation at or below
//! `PIVOT_FLOOR` of its diagonal entry is a
//! [`SolveError::FloatingSingular`], a mesh too coarse to eliminate. The
//! charge on each floating conductor is zero to the roundoff of
//! `M φ = b`, so the sums of the corrected charges over the held
//! conductors are (8), and `pex::rc` joins them to a network whose net
//! capacitances are (8) too.
//!
//! The subtraction of the columns can cancel most of `x₀`, so the
//! potentials and the charges are checked after it: every panel must be within
//! [`SolveControl::potential_tolerance`] of the potential of its held
//! conductor, or of the `−φ_f` its floating conductor takes, and the net
//! charge left on each floating conductor must be within the same
//! tolerance as a fraction of the charge on the excited panels.
//! Refinement corrects the densities and `φ` together; an excitation that
//! stays outside either condition is a [`SolveError::NotConverged`].
//!
//! (8) is a Maxwell matrix, that of the held conductors with metal in
//! their field that they cannot charge, so the sign rule and the
//! [`SolveError::Underresolved`] check of the dense solve stand. As a
//! Schur complement of a positive definite matrix it is positive
//! definite, and each of its diagonal entries is at most that of the
//! matrix with every conductor held: metal set floating lowers the
//! capacitance of every conductor to the reference. A floating conductor
//! far from every other changes little: the correction `C_gf C_ff⁻¹ C_fg`
//! is of the order of the square of its coupling over its own capacitance
//! to the reference. `cargo test --test floating -- --nocapture` holds all
//! of this, the known answers and the published value of
//! [`pex::benchmarks`](crate::benchmarks) included.
//!
//! The true charge stores the least energy of all charges that put the
//! same total on each conductor (Thomson's theorem), and (3) finds the
//! least among densities constant on each panel. So, as far as the
//! integrals of the next section are exact, `vᵀ C v` is never above its
//! true value for any potentials `v`, and never falls when panels are
//! cut further: a diagonal entry, and the capacitance between two
//! conductors alike that carry opposite charges, rise to their limit
//! from below.
//!
//! The assumptions are those of (1) to (3): one dielectric constant
//! everywhere, no free charge but on the conductors, a ground plane that
//! is flat and unbounded, and conductors that are their panels. Under
//! [`SurfaceConvention::ThinSheet`] a conductor is a sheet without
//! thickness that carries the charge of both its faces.
//!
//! # Kernel integrals
//!
//! Every entry of (3) is the integral of `1 / |r − r′|` over two flat
//! convex panels; with a ground plane, less the same integral over the
//! first panel and the mirror image of the second. It is finite for a
//! panel and itself, and is taken in one of three ways, two of which
//! rest on the potential of a single panel.
//!
//! *The potential of a panel.* The integral over one panel has a closed
//! form. Let the point `r` lie at distance `d` from the plane of the
//! panel. For an edge of the panel, taken counter-clockwise, let `l⁻` and
//! `l⁺` be the signed distances along the edge from the foot of the
//! perpendicular dropped on its line from the projection of `r`, to its
//! start and to its end; let `p` be the distance of that projection from
//! the line, positive on the inner side; and let `R₀² = p² + d²` and
//! `R^± = √(R₀² + (l^±)²)`. Then, summed over the edges,
//!
//! ```text
//!   ∫ dS′ / |r − r′| = Σ [ p ln((R⁺ + l⁺) / (R⁻ + l⁻))
//!       − d (atan(p l⁺ / (R₀² + d R⁺)) − atan(p l⁻ / (R₀² + d R⁻))) ]      (4)
//! ```
//!
//! (D. R. Wilton, S. M. Rao, A. W. Glisson, D. H. Schaubert, O. M.
//! Al-Bundak and C. M. Butler, *Potential integrals for uniform and
//! linear source distributions on polygonal and polyhedral domains*,
//! IEEE Trans. Antennas Propag. 32(3) (1984) 276-281, the uniform source
//! on a planar polygon). The logarithm is evaluated in whichever of its
//! equal forms adds magnitudes, and an edge on whose line the projection
//! lies contributes nothing.
//!
//! *Panels apart.* Two panels are near when their centroids are no
//! further apart than 1.3 times the sum of their radii, the radius of a
//! panel being the largest distance of a vertex from its centroid. For
//! panels that are not near, (4) of the larger is integrated over the
//! smaller by a Gauss-Legendre rule on each axis of the bilinear map of
//! the unit square onto the panel: 4 nodes an axis up to a ratio of 2,
//! 3 up to 3.5 and 2 up to 30. Beyond 30 it is (4) at the centroid of
//! the smaller, the mean of its area, times that area, which is the same
//! whichever vertex of the panel is listed first.
//!
//! *Panels apart over a ground plane.* The integral over a pair and the
//! one over the first and the image of the second agree to more digits
//! the further apart the panels are, so their difference is not taken
//! from two rules that err apart. Up to a ratio of 30 the difference of
//! (4) of the larger and (4) of its image is integrated over the smaller
//! by the one rule that the ratio of the two panels themselves picks.
//! Beyond 30 the kernel of (2) is integrated in the form
//!
//! ```text
//!   1 / |r − r′| − 1 / |r − r̄′| = 4 h h′ / (R R̄ (R + R̄)),
//!   R = |r − r′|,   R̄² = R² + 4 h h′,                                     (7)
//! ```
//!
//! with `h` and `h′` the heights of `r` and `r′` over the plane, by the
//! two-node rule on each axis of both panels. No term of (7) cancels, so
//! the coupling of two conductors keeps its sign however far apart they
//! are.
//!
//! *Panels near, at an angle.* A face and a wall that hangs from its
//! edge, or two walls round a corner. Along an edge of its panel (4) has
//! the kink `t ln t` in the distance `t` from the edge, so the rule has
//! 8 nodes an axis, drawn towards both ends by `t = s² (3 − 2 s)`.
//!
//! *Panels near, in parallel planes.* A panel and itself, its neighbours
//! on a face, the panel across a gap and its own mirror image. For planes
//! `a` apart, `1 / √(ρ² + a²)` is the Laplacian in the plane, in the
//! distance `ρ` measured in the plane, of
//!
//! ```text
//!   f(ρ) = R − a ln((R + a) / a),   R = √(ρ² + a²);   f(ρ) = ρ for a = 0.  (5)
//! ```
//!
//! The divergence theorem, once in each plane, turns the integral over
//! the two panels into one round their outlines:
//!
//! ```text
//!   ∫_i ∫_j dS dS′ / |r − r′| = − ∮_∂i ∮_∂j (t̂ · t̂′) f(ρ) dl dl′,           (6)
//! ```
//!
//! with `t̂` and `t̂′` the unit tangents of the outlines, both taken
//! counter-clockwise about one normal. `f` is finite at every distance,
//! zero included, so nothing in (6) is singular, a panel and itself
//! included. Along an edge of one outline
//! (5) is integrated in closed form. Along an edge of the other the
//! result is integrated by a six-node Gauss-Legendre rule: the edge is cut
//! where it passes the ends of the first or crosses its line, and each
//! piece is halved until its halves agree with the whole within
//! [`SolveControl::integral_tolerance`] of the product of the two edge
//! lengths and the reach of the pair, the sum of the radii and the
//! distance of the centroids. A piece that needs more than
//! [`SolveControl::max_bisections`] halvings is a
//! [`SolveError::IntegralNotConverged`].
//!
//! # Linear solve
//!
//! (3) is solved for the charge densities, scaled so that the matrix is
//! the integral of `1 / |r − r′|` alone. It is assembled symmetric, each
//! pair of panels integrated once in an order that does not depend on
//! which comes first, and factored as `L Lᵀ`. A pivot at or below 1e-12
//! of its diagonal entry is a [`SolveError::Singular`]: the panel adds
//! nothing the panels before it do not fix, as a panel drawn twice does.
//! After the substitutions of each excitation the mean potential of
//! every panel is computed again from the charges. The largest error, in
//! volts per volt of excitation, must be within
//! [`SolveControl::potential_tolerance`]; if not, the residual is solved
//! for and added, up to [`SolveControl::max_refinements`] times, and
//! then the excitation is a [`SolveError::NotConverged`]. The matrix is
//! dense, one double for each pair of panels, and a mesh above 8192
//! panels is a [`SolveError::TooManyPanels`]. [`solve_windowed`] and
//! [`solve_windowed_stratified`] take a larger mesh window by window, at
//! the price of the coupling beyond a halo; the [`windowed`] module gives
//! the method and its measured error.
//!
//! Two checks bracket the solve. Before it, panels of two conductors
//! that come within 1e-9 of the sum of their radii of one another,
//! touching at a corner or along an edge, crossing or overlapping, are a
//! [`SolveError::ConductorsTouch`]: the conductors are shorted and no
//! excitation holds one at a volt and the other at zero. After it, the
//! Maxwell matrix must have no entry off its diagonal above zero and no
//! row sum below it, each by more than 1e-12 of its largest diagonal
//! entry. The exact matrix meets both, but constant charge on panels
//! too coarse for the field between close conductors need not, and such
//! a matrix is a [`SolveError::Underresolved`] that asks for a finer
//! mesh, not a result.
//!
//! # Accuracy of the solve
//!
//! `cargo test --lib capacitance -- --nocapture` checks the integrals
//! with the default [`SolveControl`]. (4) meets the closed forms of a
//! rectangle on its axis, at its corners, on its edges and off them to
//! 1e-12. (6) meets the closed form for two rectangles in parallel
//! planes, from a rectangle and itself to gaps of 1e-4 of its side and
//! aspect ratios of 40, within 1e-8 of `A_i A_j / (r_i + r_j)`, 5.0e-9 at
//! worst. The tensor rules are within 2.4e-5 of their own value for
//! panels apart, worst where the centroid alone takes over, and within
//! 2.3e-6 for near panels at an angle.
//!
//! `cargo test --test capacitance -- --nocapture` reproduces the solves
//! below, in a uniform dielectric with the default settings:
//!
//! | Case | Geometry | Mesh | Result |
//! |------|----------|------|--------|
//! | One panel | 3 by 2 µm sheet, open | 1 panel | `4π ε A²` over the closed form of its self term, to 1e-12 |
//! | One panel over ground | the same, 0.001 to 300 µm over the plane | 1 panel | the closed form with the image term, to 2.7e-9 at 0.001 µm and 2.8e-8 at 4 µm |
//! | Square plate | 2 µm thin sheet, open | 1, 2, 4, 8, 16 panels an edge: 1 to 256 panels | 0.33634, 0.33634, 0.34998, 0.35766, 0.36198 of `4π ε a`, under the reference 0.3667874 by 8.30, 8.30, 4.58, 2.49 and 1.31% |
//! | Square plate | the same | `mesh`, 8 even panels an edge, graded 1 to 4: 100, 144, 196, 256 panels | 0.36196, 0.36428, 0.36549, 0.36611 of `4π ε a`, under by 1.32, 0.68, 0.35 and 0.18% |
//! | Cube | 0.3 µm, open | 1, 2, 4, 6 panels an edge: 6 to 216 panels | 0.64882, 0.64882, 0.65573, 0.65767 of `4π ε a`, under the reference 0.6606785 by 1.79, 1.79, 0.75 and 0.46% |
//! | Cube | the same | `mesh`, 6 even panels an edge, graded 1 to 3: 384, 600, 864 panels | 0.65941, 0.66015, 0.66046 of `4π ε a`, under by 0.19, 0.08 and 0.03% |
//! | Coupling over ground | two thin squares of 0.01 µm, 0.1 µm over the plane and 10 000 µm apart, `ε_r` 1 | 1 panel each | the coupling of two point charges over the plane, −2.6041e-35 F, to 7.6e-13 |
//! | Coupling over ground | two thin 0.7 by 2.4 µm sheets 0.2 µm over the plane, 74.998, 74.999 and 75.001 µm apart, either side of the change of rule | 1 panel each | −2.93713e-23, −2.93701e-23 and −2.93677e-23 F, each within 1.7e-4 of the point charges |
//! | Parallel plates | thin, 12 by 30 µm, 0.25 µm apart, `ε_r` 3.9, floating | `mesh`, even cells of 6, 3, 1.5 µm: 20, 80, 320 panels | 52.1397, 52.1761, 52.2303 fF, under the reference 52.9880 fF by 1.60, 1.53 and 1.43% |
//! | Parallel plates | the same | `mesh`, 6 µm cells graded 0, 2, 4, 6: 20, 108, 260, 476 panels | 52.1397, 52.2303, 52.3979, 52.5744 fF, under by 1.60, 1.43, 1.11 and 0.78% |
//! | Coupled strips | thin, 500 µm wide, 250 µm apart, 500 µm over ground, `ε_r` 1 | `mesh`, cells of half a width graded 0 to 4: 64, 144, 240, 352, 480 panels on 8 widths and 128, 272, 432, 608, 800 on 16 | self 27.1766, 28.1478, 28.6478, 28.9097, 29.0429 pF/m, under the reference 29.1056 by 6.63, 3.29, 1.57, 0.67 and 0.22%; coupling 6.8509, 7.4832, 7.8085, 7.9773, 8.0625 pF/m, under 8.1900 by 16.35, 8.63, 4.66, 2.60 and 1.56% |
//! | Coupled strips on a dielectric | thin, 500 µm wide, 250 µm apart, on 500 µm of `ε_r` 3.9 over ground | `mesh`, one cell a strip graded 0, 2, 4, 6: 2, 32, 128, 288 panels | self 170.71, 177.75, 182.17, 183.98 pF/m, under the reference 185.02 by 7.73, 3.93, 1.54 and 0.56%; coupling 25.52, 29.15, 31.48, 32.06 pF/m, under 32.473 by 21.41, 10.22, 3.06 and 1.27% |
//!
//! The references of the square plate and of the cube are F. H. Read,
//! *Improved extrapolation technique in the boundary element method to
//! calculate the capacitances of the unit square and cube*, J. Comput.
//! Phys. 133 (1997) 1-5. Those of the plates and of the strips are the
//! `parallel-plates` and `coupled-strips` cases of `pex::benchmarks`: the
//! plates carry equal and opposite charges, the strips take the case's
//! model with its substrate set to `ε_r` 1, and the capacitances per
//! length are the difference of two solves, 8 and 16 widths long, over
//! the 8 widths between them, which removes the ends. The last mesh of
//! each graded row is inside the band of its reference: 0.78% under the
//! plate reference, 0.22% under the self and 1.56% under the coupling of
//! the strips, 0.56% and 1.27% under those of the strips on a dielectric;
//! the bands are 1% wide, 3% on the coupling.
//!
//! The charge density of a thin sheet grows without bound towards its
//! edge, as the inverse square root of the distance (Jackson, section
//! 2.11), and even cells follow that slowly: 1.43% under the plate
//! reference at 1.5 µm, outside its 1% band, and 1.31% under Read's
//! value at 256 panels on the square. Graded cells follow it faster,
//! panel for panel: the square of 256 graded panels is 0.18% under Read's
//! value, the cube of 864 is 0.03% under it where 216 even panels are
//! 0.46% under it, and `mesh` reaches the plate band at a grading of 6,
//! with 476 panels, and both strip bands at a grading of 4, with 480 on
//! the 8 widths. The tests also cut the graded plates and strips by hand,
//! on the same grid, and the mesher's panels give the same capacitance
//! within 1.2e-8 and 1e-3.
//!
//! The tests hold the matrices of these solves to reciprocity within
//! 1e-12 of `√(C[i][i] C[j][j])`, to positive definiteness, and to no
//! positive coupling and no negative row sum. The same conductors drawn
//! in another order give the same matrix within 1e-9, and turned and
//! shifted in space within 1e-5, where the tensor rules land on other
//! panels.
//!
//! # Field-solver reference
//!
//! `cargo test --test geode_fem -- --nocapture` prints the Maxwell matrices
//! for six thick-wire geometries over a ground plane at `z = 0`. The test
//! derives the reference and its error from the committed tetrahedral mesh
//! series in `pex/tests/fixtures/geode-fem.json`. To regenerate all six with
//! `geode` 0.10.0 (`2241f4cb7492`) and Gmsh 5.0.0 on the path, run
//!
//! ```sh
//! scripts/geode-fem-reference.py --oracle-check --threads 2 \
//!   --work target/geode-meshes --output pex/tests/fixtures/geode-fem.json
//! ```
//!
//! Both tables give capacitances in fF and lengths in µm. The signed
//! difference is `(pex − reference) / |reference|`. For each entry the test
//! bounds its magnitude by the sum of the panel, mesh and box errors.
//!
//! ## Synthetic stacks
//!
//! The three synthetic cases use conductor mesh sizes of 0.4, 0.2 and
//! 0.1 µm. The near and far boxes have side margins of 5 and 20 µm and
//! top walls at those heights. The dielectric at the ground plane has
//! `ε_r = 3.9`.
//!
//! | Case | Wires | Panels | Entry | `pex` | `geode-fem` | Difference | Panel error | Mesh error | Box error |
//! |------|-------|--------|-------|-------|-------------|------------|-------------|------------|-----------|
//! | Parallel | two 10 by 1 by 0.5, 1 apart, 0.5 over ground | 560, 1056, 1648 | self | 2.0367 | 2.0696 | −1.59 % | 0.41 % | 3.7 % | 0.05 % |
//! | Parallel | the same | the same | coupling | −0.3062 | −0.3059 | −0.10 % | 0.72 % | 6.7 % | 0.23 % |
//! | Parallel under air | the same in oxide to their top face, `ε_r` 1 above | 44, 84 | self | 1.6650 | 1.7053 | −2.36 % | 0.13 % | 3.6 % | 0.02 % |
//! | Parallel under air | the same | the same | coupling | −0.1872 | −0.1899 | +1.41 % | 0.11 % | 7.1 % | 0.07 % |
//! | Crossing | a 10 by 1 by 0.5 over a 0.6 by 10 by 0.4 at right angles, 0.5 and 1.4 over ground | 560, 1056, 1648 | self, along `x` | 2.1256 | 2.1537 | −1.31 % | 0.42 % | 3.9 % | 0.02 % |
//! | Crossing | the same | the same | coupling | −0.3134 | −0.3144 | +0.30 % | 0.58 % | 6.5 % | 0.29 % |
//! | Crossing | the same | the same | self, along `y` | 1.1742 | 1.1986 | −2.04 % | 0.31 % | 4.0 % | 0.13 % |
//!
//! *The box.* `pex` has an unbounded ground plane and is open above;
//! `geode` closes the dielectric in a box. Grounded walls add
//! capacitance and natural ones, which carry no charge, remove it, so a
//! self entry of the box brackets that of the open problem: a potential
//! admissible in the open problem restricts to one admissible in the
//! natural box, and one admissible in the grounded box extends by zero
//! to one admissible in the open problem. The reference is the middle of
//! the bracket of the far box and half its width the box error; at the
//! finest mesh the bracket of the near box, 2.2 % wide on the self
//! entries of the parallel pair, contains that of the far box, at most
//! 0.1 % wide.
//!
//! *The mesh error.* The three meshes give a Richardson extrapolation
//! per wall condition: the mesh halves at each step, and the series
//! converges at an observed order of 1.2 to 1.6, from above, so the fine
//! value is taken back along its last change. The mesh error is that
//! last change, 3.6 to 7.1 %, the larger of the two wall conditions: on
//! these sharp-edged wires the 0.4 µm mesh is 13 to 15 % over the fine
//! one on the self entries, and the 0.1 µm mesh, with 81 000 to 99 000
//! degrees of freedom, is not converged.
//!
//! *The panel error.* The last change of the `pex` refinement series,
//! times two: cells of 0.5 µm graded one, two and three levels towards
//! every edge for the homogeneous cases, and for the stratified case,
//! whose wall panels are integrated pair by pair and take minutes, even
//! cells of 2 and 1 µm. The stratified series barely moves, 44 to 84
//! panels, too coarse to show what the graded series shows: its panel
//! error is a floor, and the bound of that case is the mesh error of the
//! reference.
//!
//! As found, `pex` lies 1.3 to 2.4 % under the reference on the self
//! entries and 0.3 to 1.4 % from it on the couplings, within the combined
//! error of every case. On the homogeneous cases `pex` is within 0.4 %
//! of its own limit; the comparison is bounded by the mesh error of the
//! reference, and a mesh finer than 0.1 µm is needed to state the
//! agreement below 2 %.
//!
//! Two negative controls hold the comparison to refuse a wrong model:
//! the stratified pair solved as if the oxide filled all space moves a
//! self entry 4.8 times and a coupling entry 8.0 times its bound, and the
//! crossing wires with the heights of their layers exchanged 8.5 and 2.0
//! times.
//!
//! ## SKY130 metal stack
//!
//! Both solvers use the ten planar dielectric slabs of
//! `pex/tests/fixtures/sky130-stackup.toml`, with air above the polyimide.
//! The file includes li1 through met5 and documents the SkyWater sources
//! and the films merged or omitted. Every test wire is 3 µm long, 1 µm
//! wide and 0.36 µm thick. The bottom of met1 is at 1.3761 µm and met2
//! at 2.0061 µm. Parallel wires have a 1 µm edge-to-edge gap. In the
//! crossing, met1 runs along x and met2 along y.
//!
//! `pex` grades 0.5 µm panels one and two levels towards the edges, using
//! an integral tolerance of `1e-3`. The two-wire cases have 224 and 496
//! panels, and the three-wire case has 336 and 744. Gmsh uses the Delaunay
//! 2D algorithm (5), holding the conductor mesh size to a distance of 0.5 µm
//! and grading it to 4 µm at 10 µm. The near box has a 5 µm side margin and
//! a top at 13 µm. The far box has a 20 µm side margin and top at 20 µm.
//! The met1 pair uses conductor mesh sizes of 0.2, 0.1 and 0.05 µm. The
//! crossing and three-wire cases use 0.15, 0.075 and 0.0375 µm.
//!
//! The reference is the mean of the grounded and natural far-box Richardson
//! extrapolations. Its error adds the larger last mesh change to half the
//! difference between wall conditions at the finest mesh. The panel error
//! is twice the last panel change. Both errors are percentages of the
//! reference magnitude. The table shows one triangle of each matrix. The
//! test checks both triangles and requires reference error below 2 % on
//! each of the seven self entries.
//!
//! | Case | Row, column | `pex` (fF) | `geode` (fF) | Difference (%) | Panel error (%) | Reference error (%) |
//! |------|-------------|-----------:|-------------:|---------------:|----------------:|--------------------:|
//! | Pair | left, left | 0.573271 | 0.578541 | -0.911 | 0.969 | 1.933 |
//! | Pair | left, right | -0.127284 | -0.127312 | +0.022 | 1.860 | 3.733 |
//! | Pair | right, right | 0.573272 | 0.578065 | -0.829 | 0.970 | 1.938 |
//! | Crossing | met1, met1 | 0.796885 | 0.808374 | -1.421 | 1.270 | 1.641 |
//! | Crossing | met1, met2 | -0.384821 | -0.390360 | +1.419 | 1.787 | 2.275 |
//! | Crossing | met2, met2 | 0.715471 | 0.727167 | -1.608 | 1.290 | 1.659 |
//! | Neighbours | left, left | 0.573550 | 0.581227 | -1.321 | 0.966 | 1.285 |
//! | Neighbours | left, middle | -0.124454 | -0.125703 | +0.994 | 1.838 | 2.314 |
//! | Neighbours | left, right | -0.012195 | -0.012416 | +1.784 | 1.087 | 2.429 |
//! | Neighbours | middle, middle | 0.606650 | 0.613805 | -1.166 | 1.077 | 1.333 |
//! | Neighbours | middle, right | -0.124454 | -0.125913 | +1.159 | 1.835 | 2.248 |
//! | Neighbours | right, right | 0.573550 | 0.581934 | -1.441 | 0.964 | 1.188 |
//!
//! Thin sheets have not been compared with a field solver. Their checks use
//! the closed forms and published strip values above.
//!
//! ## Conductive substrates
//!
//! `cargo test --test geode_admittance --
//! --nocapture` holds `G` and `C_eff` of [`solve_admittance`] to `geode eqs`
//! solutions for thick wires over conductive silicon, at 0.01, 1 and 100
//! times the substrate's pole; each entry is within its panel, mesh and box
//! error. The full table and the derivation are in [`admittance`].
//!
//! | Case | `G`, `pex` against `geode-fem` | `C_eff` | Reference error | Largest fraction of the bound |
//! |------|-------------------------------|---------|-----------------|-------------------------------|
//! | One trace, grounded backside | −2.6 to −2.1 % | −0.9 to −0.1 % | 4.4 to 9.7 % | 0.31 |
//! | Pair, grounded backside | −4.4 to −4.0 % | −2.4 to +4.4 % | 5.4 to 20.1 % | 0.47 |
//! | Pair, open backside | −3.0 to +8.2 % | −1.1 to +2.8 % | 1.9 to 24.3 % | 0.49 |
//!
//! # Example
//!
//! ```
//! use pex::capacitance::{
//!     mesh, solve, Boundary, Geometry, Medium, MeshControl, Shape, SolveControl, Surface,
//!     SurfaceConvention,
//! };
//! use pex::resistance::Point;
//! use pex::stackup::Stackup;
//! use std::collections::BTreeSet;
//!
//! let stackup = Stackup::from_toml(r#"
//! [[dielectrics]]
//! z_bottom_um = 0.0
//! thickness_um = 0.5
//! epsilon_r = 4.0
//!
//! [[conductors]]
//! name = "M1"
//! gds_layer = 68
//! gds_datatype = 20
//! z_bottom_um = 0.5
//! thickness_um = 0.3
//! sheet_resistance_ohm_per_sq = 0.1
//! etch_bias_um = 0.0
//!
//! [[conductors]]
//! name = "M2"
//! gds_layer = 69
//! gds_datatype = 20
//! z_bottom_um = 1.1
//! thickness_um = 0.4
//! sheet_resistance_ohm_per_sq = 0.05
//! etch_bias_um = 0.0
//!
//! [[vias]]
//! lower = "M1"
//! upper = "M2"
//! resistance_per_cut_ohm = 5.0
//! cut_width_um = 0.2
//! "#).unwrap();
//!
//! // Two 10 µm squares in a 1 nm database unit, one per layer, drawn on
//! // top of each other: a parallel-plate capacitor.
//! let square = || {
//!     vec![
//!         Point::new(0, 0),
//!         Point::new(10_000, 0),
//!         Point::new(10_000, 10_000),
//!         Point::new(0, 10_000),
//!     ]
//! };
//! let geometry = Geometry {
//!     stackup: &stackup,
//!     dbu_um: 0.001,
//!     surface: SurfaceConvention::FiniteThickness,
//!     shapes: vec![
//!         Shape { layer: "M1".into(), conductor: "bottom".into(), outline: square(), holes: Vec::new() },
//!         Shape { layer: "M2".into(), conductor: "top".into(), outline: square(), holes: Vec::new() },
//!     ],
//!     floating: BTreeSet::new(),
//! };
//! let panels = mesh(&geometry, &MeshControl { max_edge_um: 5.0, edge_grading: 0 }).unwrap();
//! assert_eq!(panels.conductors, ["bottom", "top"]);
//! // Each plate: a 2 by 2 top face, the same bottom face and two walls
//! // per edge, so 16 panels. The plates face each other 0.3 µm apart.
//! assert_eq!(panels.panels.len(), 32);
//! let bottom_plate = &panels.panels[0];
//! assert_eq!(bottom_plate.surface, Surface::Top);
//! assert!((bottom_plate.vertices[0][2] - 0.8e-6).abs() < 1e-15);
//!
//! // Grading halves the cells next to every edge once: a face of four
//! // columns by four rows, the first 2.5 µm wide, and walls of four
//! // panels in two rows.
//! let graded = mesh(&geometry, &MeshControl { max_edge_um: 5.0, edge_grading: 1 }).unwrap();
//! assert_eq!(graded.panels.len(), 2 * (16 + 16 + 32));
//! assert!((graded.panels[0].vertices[2][0] - 2.5e-6).abs() < 1e-12);
//!
//! // The plates in a dielectric of 3.9 that fills all space.
//! let medium = Medium { epsilon_r: 3.9, boundary: Boundary::Open };
//! let maxwell = solve(&panels, &medium, &SolveControl::default()).unwrap();
//! assert_eq!(maxwell.conductors, ["bottom", "top"]);
//! let c = &maxwell.matrix;
//! // Farads: reciprocal, a negative coupling of more than the uniform
//! // field between the plates holds, ε A / d = 11.5 fF, and a positive
//! // capacitance left over to infinity.
//! assert!((c[0][1] - c[1][0]).abs() < 1e-12 * c[0][0]);
//! assert!(-c[0][1] > 11.5e-15 && c[0][0] + c[0][1] > 0.0);
//! ```

/// Complex shunt admittance over conductive dielectric slabs.
pub mod admittance;
/// Planar dielectric slabs and their spectral Green function.
pub mod stratified;
pub mod windowed;
pub use admittance::{solve_admittance, solve_admittance_charges, Admittance, AdmittanceCharges};
pub use stratified::{solve_stratified, Backside, StratifiedMedium};
pub use windowed::{
    solve_windowed, solve_windowed_admittance, solve_windowed_stratified, Asymmetry, WindowControl,
    WindowError, Windowed, WindowedAdmittance,
};

use std::cmp::Ordering;
use std::collections::{BTreeSet, HashMap};
use std::f64::consts::PI;
use std::fmt;

use crate::bias;
use crate::fraction::Fraction;
use crate::resistance::{
    contains, name_of, twice_area, validate_region, Extent, RegionError, Segment,
};
use crate::stackup::{ConductorLayer, Stackup};
use crate::valid_mesh_limit;

pub use crate::resistance::Point;

/// Metres per micrometre.
const MICROMETRE: f64 = 1e-6;

/// Largest mesh this build assembles.
const MAX_PANELS: usize = 4_000_000;

/// How the surfaces of a conductor are placed in height.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SurfaceConvention {
    /// One sheet per shape at its mid-height, `z_bottom_um +
    /// thickness_um / 2`, for a conductor thin against the distances to
    /// its neighbours.
    ThinSheet,
    /// A top face at `z_bottom_um + thickness_um`, a bottom face at
    /// `z_bottom_um` and a wall along every edge of the outline and of
    /// every hole.
    FiniteThickness,
}

/// The surface of a conductor a panel lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Surface {
    /// The top face of a finite-thickness shape, normal `+z`.
    Top,
    /// The bottom face of a finite-thickness shape, normal `-z`.
    Bottom,
    /// The mid-height sheet of a thin-sheet shape, normal `+z` by
    /// convention.
    Midplane,
    /// A vertical wall along an edge of the outline or of a hole, normal
    /// pointing away from the metal.
    Sidewall,
}

/// One conductor polygon with its holes, drawn on one layer.
#[derive(Debug, Clone, PartialEq)]
pub struct Shape {
    /// Name of a conductor layer of the stackup, which fixes the height.
    pub layer: String,
    /// ID of the electrical conductor the shape belongs to. Shapes that
    /// share an ID are one equipotential. IDs are compared byte for byte,
    /// surrounding whitespace included: `"a"` and `"a "` name two
    /// conductors, and an ID of whitespace only is invalid, an
    /// [`Error::BlankConductor`].
    pub conductor: String,
    /// Closed simple polygon of integer vertices and edges of any slope,
    /// either orientation, as drawn: [`mesh`] moves it by the etch bias
    /// of `layer`.
    pub outline: Vec<Point>,
    /// Simple polygons strictly inside the outline, cut out of it.
    pub holes: Vec<Vec<Point>>,
}

/// The geometry to mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct Geometry<'a> {
    /// The stackup the shapes are drawn against.
    pub stackup: &'a Stackup,
    /// Length of one integer coordinate unit, in micrometres.
    pub dbu_um: f64,
    /// How each shape's surfaces are placed in height.
    pub surface: SurfaceConvention,
    /// The shapes, in the order their panels follow.
    pub shapes: Vec<Shape>,
    /// The conductors that float, by ID: connected to nothing, they carry
    /// no net charge and a solve gives them no row or column, as
    /// [Floating conductors](#floating-conductors) says. A conductor of
    /// the shapes named here floats, whatever its shapes; an ID that no
    /// shape carries is an [`Error::UnknownFloating`].
    pub floating: BTreeSet<String>,
}

/// Panel refinement.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshControl {
    /// Largest extent of a panel on either axis of the drawing, and of a
    /// wall panel along its edge and in height, in micrometres. Infinite
    /// leaves one panel per trapezoid of the outline.
    pub max_edge_um: f64,
    /// Grading of the cells next to a conductor edge: the times each is
    /// halved, the halved cell halved again at the next level. Zero cuts
    /// even cells alone.
    pub edge_grading: u32,
}

impl Default for MeshControl {
    fn default() -> Self {
        Self {
            max_edge_um: f64::INFINITY,
            edge_grading: 0,
        }
    }
}

/// One flat convex piece of a conductor surface.
#[derive(Debug, Clone, PartialEq)]
pub struct Panel {
    /// Index of the panel's conductor in [`PanelMesh::conductors`].
    pub conductor: usize,
    /// The surface the panel lies on.
    pub surface: Surface,
    /// Vertices in metres, three or four, counter-clockwise seen from
    /// outside the metal.
    pub vertices: Vec<[f64; 3]>,
    /// Area in square metres, positive.
    pub area: f64,
    /// Unit normal, pointing out of the metal.
    pub normal: [f64; 3],
    /// Area centroid in metres.
    pub centroid: [f64; 3],
}

impl Panel {
    /// Derive the centroid from the same facet geometry used in a solve.
    pub(crate) fn centroid_from_vertices(&self) -> Option<[f64; 3]> {
        Facet::new(&self.vertices).map(|facet| facet.centroid)
    }
}

/// Result of [`mesh`].
#[derive(Debug, Clone, PartialEq)]
pub struct PanelMesh {
    /// Conductor IDs, one per equipotential, in order of first appearance
    /// among the shapes; [`Panel::conductor`] indexes this list.
    pub conductors: Vec<String>,
    /// Every panel, in the order the module documentation gives.
    pub panels: Vec<Panel>,
    /// The conductors that [float](self#floating-conductors), as indices
    /// into `conductors`, ascending: those of [`Geometry::floating`].
    pub floating: BTreeSet<usize>,
}

impl PanelMesh {
    /// Whether conductor `conductor` floats.
    ///
    /// # Panics
    ///
    /// When `conductor` is not below the number of conductors.
    pub fn is_floating(&self, conductor: usize) -> bool {
        assert!(
            conductor < self.conductors.len(),
            "no conductor {conductor}"
        );
        self.floating.contains(&conductor)
    }

    /// The row of each conductor in the [`Maxwell`](solve) matrix of a
    /// solve of this mesh: its place among the conductors that do not
    /// float, and `None` for one that does, which has no row or column.
    pub fn rows(&self) -> Vec<Option<usize>> {
        let mut next = 0;
        (0..self.conductors.len())
            .map(|conductor| {
                if self.floating.contains(&conductor) {
                    None
                } else {
                    let row = next;
                    next += 1;
                    Some(row)
                }
            })
            .collect()
    }
}

/// Why a geometry was not meshed.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `dbu_um` is not finite and strictly positive.
    InvalidDatabaseUnit(f64),
    /// `max_edge_um` is not positive, or is NaN; infinite is allowed.
    InvalidMesh,
    /// The conductor ID of shape `0` is blank.
    BlankConductor(usize),
    /// The shape names no conductor layer of the stackup.
    UnknownLayer { shape: usize, layer: String },
    /// The shape names a conductor layer whose `z_bottom_um` is not finite
    /// or whose `thickness_um` is not finite and positive, as a stackup
    /// built field by field may carry.
    InvalidLayer { shape: usize, layer: String },
    /// A coordinate exceeds `2^40` in magnitude, at vertex `index` of the
    /// shape; `hole` names the hole for a hole polygon.
    CoordinateOutOfRange {
        shape: usize,
        hole: Option<usize>,
        index: usize,
        value: i64,
    },
    /// Fewer than three vertices, a repeated vertex or a zero-length edge,
    /// at vertex `index` of the shape; `hole` names the hole.
    DegeneratePolygon {
        shape: usize,
        hole: Option<usize>,
        index: usize,
    },
    /// Two edges of the outline of the shape that are not neighbours meet;
    /// `first` and `second` are their indices.
    SelfIntersecting {
        shape: usize,
        first: usize,
        second: usize,
    },
    /// Hole `hole` of the shape touches the outline or another hole, or
    /// lies outside the outline.
    HoleTouchesBoundary { shape: usize, hole: usize },
    /// Shapes `first` and `second` carry different conductor IDs, their
    /// layers overlap in height, and their footprints overlap or touch:
    /// the conductors would be shorted.
    IncompatibleOverlap { first: usize, second: usize },
    /// Shapes `first` and `second` carry one conductor ID, their layers
    /// overlap in height, and their footprints overlap or touch: a
    /// surface would be counted twice.
    CoincidentConductor { first: usize, second: usize },
    /// The etch bias of the shape's layer could not be applied to the
    /// shape, as [`bias::Error`] says: a corner sharper than 30 degrees,
    /// a bias that is not a whole number of database units, or one that
    /// would leave the shape another shape than the one drawn.
    EtchBias { shape: usize, source: bias::Error },
    /// [`Geometry::floating`] names the conductor `conductor`, which no
    /// shape carries.
    UnknownFloating { conductor: String },
    /// The exact geometry of an edge or a panel of the shape is lost in
    /// the output arithmetic: a panel of positive area collapses to a
    /// line. The mesh is refused, not rounded.
    GeometryOverflow { shape: usize },
    /// The mesh would hold up to `0` panels, above what this build
    /// assembles. The count is the running upper bound on the refined
    /// panels of the shapes in input order, at the first shape that takes
    /// it over the limit; no panel has been cut.
    MeshTooLarge(usize),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDatabaseUnit(dbu) => {
                write!(f, "database unit must be finite and positive, got {dbu}")
            }
            Self::InvalidMesh => write!(f, "max_edge_um must be positive and not NaN"),
            Self::BlankConductor(shape) => {
                write!(f, "shape {shape} has a blank conductor ID")
            }
            Self::UnknownLayer { shape, layer } => {
                write!(f, "shape {shape} names unknown conductor layer `{layer}`")
            }
            Self::InvalidLayer { shape, layer } => write!(
                f,
                "shape {shape} names conductor layer `{layer}` whose height is not finite \
                 or whose thickness is not positive"
            ),
            Self::CoordinateOutOfRange {
                shape,
                hole,
                index,
                value,
            } => write!(
                f,
                "coordinate {value} at index {index} of {} of shape {shape} exceeds the \
                 +/-2^40 limit",
                name_of(*hole)
            ),
            Self::DegeneratePolygon { shape, hole, index } => write!(
                f,
                "{} of shape {shape} has a degenerate vertex at index {index}",
                name_of(*hole)
            ),
            Self::SelfIntersecting {
                shape,
                first,
                second,
            } => write!(
                f,
                "outline edges {first} and {second} of shape {shape} cross or touch"
            ),
            Self::HoleTouchesBoundary { shape, hole } => write!(
                f,
                "hole {hole} of shape {shape} touches the outline or another hole, or lies \
                 outside the outline"
            ),
            Self::IncompatibleOverlap { first, second } => write!(
                f,
                "shapes {first} and {second} are different conductors but meet where their \
                 layers overlap in height"
            ),
            Self::CoincidentConductor { first, second } => write!(
                f,
                "shapes {first} and {second} are one conductor but meet where their layers \
                 overlap in height"
            ),
            Self::EtchBias { shape, source } => {
                write!(f, "etch bias of shape {shape} cannot be applied: {source}")
            }
            Self::UnknownFloating { conductor } => write!(
                f,
                "conductor {conductor:?} is named floating and no shape carries it"
            ),
            Self::GeometryOverflow { shape } => write!(
                f,
                "a panel of shape {shape} is too small for the floating-point arithmetic"
            ),
            Self::MeshTooLarge(panels) => write!(
                f,
                "the refined mesh has up to {panels} panels, above the limit of {MAX_PANELS}"
            ),
        }
    }
}

impl std::error::Error for Error {}

impl Error {
    fn of_region(shape: usize, error: RegionError) -> Self {
        match error {
            RegionError::CoordinateOutOfRange { hole, index, value } => {
                Error::CoordinateOutOfRange {
                    shape,
                    hole,
                    index,
                    value,
                }
            }
            RegionError::DegeneratePolygon { hole, index } => {
                Error::DegeneratePolygon { shape, hole, index }
            }
            RegionError::SelfIntersecting { first, second } => Error::SelfIntersecting {
                shape,
                first,
                second,
            },
            RegionError::HoleTouchesBoundary { hole } => Error::HoleTouchesBoundary { shape, hole },
        }
    }
}

/// The height of a band as `f64`. Zero is an apex, where the two edges of a
/// band meet exactly. A height too small for `f64` to tell from zero is
/// lost geometry, and a negative one cannot occur.
fn height(fraction: Fraction) -> Result<f64, ()> {
    match fraction.num.cmp(&0) {
        Ordering::Equal => Ok(0.0),
        Ordering::Greater => {
            let height = fraction.to_f64();
            (height > 0.0).then_some(height).ok_or(())
        }
        Ordering::Less => Err(()),
    }
}

/// One validated shape, ready to mesh.
struct Prepared {
    /// Position of the shape in the input.
    index: usize,
    conductor: usize,
    z_bottom_um: f64,
    thickness_um: f64,
    /// Counter-clockwise.
    outline: Vec<Segment>,
    /// Each clockwise, so the metal lies left of every edge.
    holes: Vec<Vec<Segment>>,
    extent: Extent,
    /// The vertical edges of every ring, by x coordinate, each from its
    /// lower to its upper y.
    vertical: HashMap<i64, Vec<[i64; 2]>>,
}

/// A trapezoid of metal across one slab: between a lower and an upper
/// edge, from `x0` to `x1`.
struct Band {
    x0: i64,
    x1: i64,
    lower: [Fraction; 2],
    upper: [Fraction; 2],
    /// Whether a vertical edge of a ring lies on the side at `x0`, and
    /// on the side at `x1`, where the columns are graded towards it.
    edges: [bool; 2],
}

impl Band {
    /// Heights of the band at `x0` and `x1`, in database units.
    fn heights(&self) -> Result<[f64; 2], ()> {
        Ok([
            height(self.upper[0].minus(self.lower[0]))?,
            height(self.upper[1].minus(self.lower[1]))?,
        ])
    }

    /// The positions, in cells, of the cuts across the slab.
    fn columns(&self, cells: usize, grading: u32) -> Vec<f64> {
        graded(cells, grading, self.edges[0], self.edges[1])
    }

    /// Columns of no more than `edge` database units across the slab and
    /// the most rows any column is cut into.
    fn cuts(&self, edge: f64, grading: u32, split: usize) -> Result<(usize, usize), ()> {
        let [h0, h1] = self.heights()?;
        Ok((
            graded_parts(
                parts((self.x1 - self.x0) as f64, edge),
                grading,
                self.edges[0],
                self.edges[1],
            )
            .saturating_mul(split),
            graded_parts(parts(h0.max(h1), edge), grading, true, true).saturating_mul(split),
        ))
    }

    /// The number of panels [`Band::panels`] gives, without making them.
    fn panel_count(&self, edge: f64, grading: u32, split: usize) -> Result<usize, ()> {
        let [h0, h1] = self.heights()?;
        let cells = parts((self.x1 - self.x0) as f64, edge);
        let mut count = 0usize;
        for column in self.columns(cells, grading).windows(2) {
            let (ta, tb) = (column[0] / cells as f64, column[1] / cells as f64);
            let (ha, hb) = (h0 + (h1 - h0) * ta, h0 + (h1 - h0) * tb);
            let rows = graded_parts(parts(ha.max(hb), edge), grading, true, true);
            count = count.saturating_add(rows);
        }
        Ok(count.saturating_mul(split).saturating_mul(split))
    }

    /// Panels of the band in database units, columns left to right and
    /// rows bottom to top.
    fn panels(&self, edge: f64, grading: u32, split: usize) -> Result<Vec<Vec<[f64; 2]>>, ()> {
        let [h0, h1] = self.heights()?;
        let (x0, x1) = (self.x0 as f64, self.x1 as f64);
        let (l0, l1) = (self.lower[0].to_f64(), self.lower[1].to_f64());
        let cells = parts(x1 - x0, edge);
        let columns = self.columns(cells, grading);
        let mut panels = Vec::new();
        for column in columns.windows(2) {
            // The rows are those of the whole column, so that its parts
            // under `split` are equal cuts of its own panels.
            let height_at = |at: f64| h0 + (h1 - h0) * (at / cells as f64);
            let height = parts(height_at(column[0]).max(height_at(column[1])), edge);
            let rows = subdivide(&graded(height, grading, true, true), split);
            for part in subdivide(column, split).windows(2) {
                let (ta, tb) = (part[0] / cells as f64, part[1] / cells as f64);
                let (xa, xb) = (x0 + (x1 - x0) * ta, x0 + (x1 - x0) * tb);
                let (la, lb) = (l0 + (l1 - l0) * ta, l0 + (l1 - l0) * tb);
                let (ha, hb) = (h0 + (h1 - h0) * ta, h0 + (h1 - h0) * tb);
                for row in rows.windows(2) {
                    let (fa, fb) = (row[0] / height as f64, row[1] / height as f64);
                    panels.push(quad(
                        [xa, la + fa * ha],
                        [xb, lb + fa * hb],
                        [xb, lb + fb * hb],
                        [xa, la + fb * ha],
                    ));
                }
            }
        }
        Ok(panels)
    }
}

impl Prepared {
    fn new(
        outline: &[Point],
        holes: &[Vec<Point>],
        index: usize,
        conductor: usize,
        layer: &ConductorLayer,
    ) -> Result<Self, Error> {
        let (outline, holes) =
            validate_region(outline, holes).map_err(|error| Error::of_region(index, error))?;
        let outline = orient(outline, false);
        let holes: Vec<Vec<Segment>> = holes.into_iter().map(|hole| orient(hole, true)).collect();
        let extent = Extent::of(&outline);
        let mut vertical: HashMap<i64, Vec<[i64; 2]>> = HashMap::new();
        for segment in outline.iter().chain(holes.iter().flatten()) {
            if segment.a.x == segment.b.x {
                vertical
                    .entry(segment.a.x)
                    .or_default()
                    .push([segment.a.y.min(segment.b.y), segment.a.y.max(segment.b.y)]);
            }
        }
        Ok(Self {
            index,
            conductor,
            z_bottom_um: layer.z_bottom_um,
            thickness_um: layer.thickness_um,
            outline,
            holes,
            extent,
            vertical,
        })
    }

    fn overflow(&self) -> Error {
        Error::GeometryOverflow { shape: self.index }
    }

    fn rings(&self) -> impl Iterator<Item = &[Segment]> {
        std::iter::once(&self.outline[..]).chain(self.holes.iter().map(|h| &h[..]))
    }

    /// Whether the region meets `other`: an edge of one meets an edge of
    /// the other, or one contains a vertex of the other. Rings that do not
    /// meet either are apart or one is inside the other, so one vertex
    /// each way settles containment.
    fn meets(&self, other: &Prepared) -> bool {
        self.extent.overlaps(other.extent)
            && (self.rings().any(|a| {
                other
                    .rings()
                    .any(|b| a.iter().any(|s| b.iter().any(|t| s.meets(*t))))
            }) || self.contains(other.outline[0].a)
                || other.contains(self.outline[0].a))
    }

    fn contains(&self, p: Point) -> bool {
        contains(&self.outline, p) && !self.holes.iter().any(|h| contains(h, p))
    }

    /// The x coordinates of the slab boundaries, ascending.
    fn slabs(&self) -> Vec<i64> {
        let mut xs = BTreeSet::new();
        for p in self.rings().flatten().flat_map(|s| [s.a, s.b]) {
            xs.insert(p.x);
        }
        xs.into_iter().collect()
    }

    /// The bands of the slab `x0..x1`, bottom to top. Vertical edges lie
    /// on slab boundaries; every other edge spans a slab whole or misses
    /// it, as no vertex falls inside. The rings cross a vertical line
    /// inside the slab an even number of times, so the edges pair up.
    fn bands(&self, x0: i64, x1: i64) -> Vec<Band> {
        let mut edges: Vec<[Fraction; 2]> = self
            .rings()
            .flatten()
            .filter(|s| s.a.x != s.b.x)
            .filter(|s| s.a.x.min(s.b.x) <= x0 && x1 <= s.a.x.max(s.b.x))
            .map(|s| [Fraction::at(*s, x0), Fraction::at(*s, x1)])
            .collect();
        edges.sort_by(|a, b| a[0].cmp(&b[0]).then(a[1].cmp(&b[1])));
        let (pairs, unpaired) = edges.as_chunks::<2>();
        debug_assert!(
            unpaired.is_empty(),
            "edges cross a slab an even number of times"
        );
        pairs
            .iter()
            .map(|pair| Band {
                x0,
                x1,
                lower: pair[0],
                upper: pair[1],
                edges: [
                    self.on_vertical_edge(x0, &pair[0][0], &pair[1][0]),
                    self.on_vertical_edge(x1, &pair[0][1], &pair[1][1]),
                ],
            })
            .collect()
    }

    /// Whether a vertical edge of a ring lies along the side of a band
    /// that runs from `lower` to `upper` at `x`, over a length of its
    /// own: an edge of the conductor, in whole or in part, that the
    /// columns next to it are graded towards. A side the metal continues
    /// across has none, and is a seam.
    fn on_vertical_edge(&self, x: i64, lower: &Fraction, upper: &Fraction) -> bool {
        lower < upper
            && self.vertical.get(&x).is_some_and(|spans| {
                spans.iter().any(|&[low, high]| {
                    i128::from(low) * upper.den < upper.num
                        && i128::from(high) * lower.den > lower.num
                })
            })
    }

    /// An upper bound on the panels of one face of the shape.
    fn face_bound(&self, edge: f64, grading: u32, split: usize) -> Result<usize, Error> {
        let xs = self.slabs();
        let mut bound = 0usize;
        for slab in xs.windows(2) {
            for band in self.bands(slab[0], slab[1]) {
                let (columns, rows) = band
                    .cuts(edge, grading, split)
                    .map_err(|()| self.overflow())?;
                bound = bound.saturating_add(columns.saturating_mul(rows));
            }
        }
        Ok(bound)
    }

    /// The number of wall panels of the shape, for edges no longer than
    /// `edge_dbu` database units and no taller than `edge_um` micrometres.
    fn wall_count(&self, edge_dbu: f64, edge_um: f64, grading: u32, split: usize) -> usize {
        let rows = parts(self.thickness_um, edge_um);
        let up = graded_parts(rows, grading, true, true).saturating_mul(split);
        self.rings()
            .flat_map(corners)
            .map(|(segment, turns)| {
                let along = graded_parts(
                    parts(length_dbu(&segment), edge_dbu),
                    grading,
                    turns[0],
                    turns[1],
                )
                .saturating_mul(split);
                along.saturating_mul(up)
            })
            .fold(0, usize::saturating_add)
    }

    /// Footprint panels in database units: convex counter-clockwise
    /// triangles and quadrilaterals, slabs left to right, bands bottom to
    /// top, columns left to right, rows bottom to top.
    fn footprint(
        &self,
        edge: f64,
        grading: u32,
        split: usize,
    ) -> Result<Vec<Vec<[f64; 2]>>, Error> {
        let xs = self.slabs();
        let mut panels = Vec::new();
        for slab in xs.windows(2) {
            for band in self.bands(slab[0], slab[1]) {
                let band = band.panels(edge, grading, split);
                panels.extend(band.map_err(|()| self.overflow())?);
            }
        }
        Ok(panels)
    }
}

/// The segments of `ring`, each with whether the ring turns at its start
/// and at its end: a corner of the conductor, where two walls meet, as
/// against a vertex the ring runs straight through, a seam between two
/// walls that no grading is spent on.
fn corners(ring: &[Segment]) -> impl Iterator<Item = (Segment, [bool; 2])> + '_ {
    let turns = |from: usize, to: usize| {
        let (p, q) = (ring[from], ring[to]);
        let (dx, dy) = (i128::from(p.b.x - p.a.x), i128::from(p.b.y - p.a.y));
        let (ex, ey) = (i128::from(q.b.x - q.a.x), i128::from(q.b.y - q.a.y));
        !(dx * ey == dy * ex && dx * ex + dy * ey > 0)
    };
    let last = ring.len() - 1;
    (0..ring.len()).map(move |i| {
        (
            ring[i],
            [
                turns(if i == 0 { last } else { i - 1 }, i),
                turns(i, if i == last { 0 } else { i + 1 }),
            ],
        )
    })
}

/// `ring` turned round, and turned to start at its lowest vertex, the
/// leftmost of those, so that the shape meshes the same whatever
/// orientation and first vertex the ring was drawn with. The outline then
/// runs counter-clockwise and each hole clockwise, so the metal lies left
/// of every edge. A ring of zero area is collinear, and a collinear ring
/// doubles back on itself, so validation has already refused it.
pub(crate) fn orient(ring: Vec<Segment>, clockwise: bool) -> Vec<Segment> {
    let ring = if (twice_area(&ring) < 0) == clockwise {
        ring
    } else {
        ring.iter()
            .rev()
            .map(|s| Segment { a: s.b, b: s.a })
            .collect()
    };
    let start = ring
        .iter()
        .enumerate()
        .min_by_key(|&(i, s)| (s.a.y, s.a.x, i))
        .map_or(0, |(i, _)| i);
    ring[start..]
        .iter()
        .chain(ring[..start].iter())
        .copied()
        .collect()
}

fn length_dbu(segment: &Segment) -> f64 {
    let (dx, dy) = (segment.b.x - segment.a.x, segment.b.y - segment.a.y);
    ((dx as f64) * dx as f64 + (dy as f64) * dy as f64).sqrt()
}

/// Cuts `span` into equal parts no wider than `edge`; an infinite `edge`
/// leaves it whole. The count saturates at `usize::MAX`.
fn parts(span: f64, edge: f64) -> usize {
    if !edge.is_finite() || span <= 0.0 {
        return 1;
    }
    let ratio = span / edge;
    if ratio.is_infinite() {
        return usize::MAX;
    }
    (ratio - 1e-9 * ratio.max(1.0)).ceil().max(1.0) as usize
}

/// `cuts` with each interval between two neighbours cut into `split` equal
/// parts.
fn subdivide(cuts: &[f64], split: usize) -> Vec<f64> {
    let mut fine = Vec::new();
    for pair in cuts.windows(2) {
        fine.extend((0..split).map(|k| pair[0] + (pair[1] - pair[0]) * (k as f64 / split as f64)));
    }
    fine.extend(cuts.last());
    fine
}

/// The cuts that grade `cells` equal cells `levels` times, in cells from
/// the start of the span: `2⁻ʲ` when `low` grades the first cell towards
/// the edge at the start, `cells − 2⁻ʲ` when `high` grades the last cell
/// towards the edge at the end, for `j` from 1 to `levels`, ascending and
/// distinct. Level `j` halves the outermost cell of the level before it
/// on its side. A halving the cut of which `f64` cannot tell from the one
/// before ends the grading of its side, so the count saturates; a span
/// of one cell graded from both ends is cut in the middle once.
fn grade_offsets(cells: usize, levels: u32, low: bool, high: bool) -> Vec<f64> {
    let cells = cells as f64;
    let (mut below, mut above) = (Vec::new(), Vec::new());
    let (mut last_below, mut last_above) = (None, None);
    let mut near = 0.5f64;
    for _ in 0..levels {
        let mut fresh = false;
        if low {
            let at = near / cells;
            if at > 0.0 && last_below != Some(at) {
                below.push(near);
                last_below = Some(at);
                fresh = true;
            }
        }
        if high {
            let at = (cells - near) / cells;
            if at < 1.0 && last_above != Some(at) {
                above.push(cells - near);
                last_above = Some(at);
                fresh = true;
            }
        }
        if !fresh {
            break;
        }
        near *= 0.5;
    }
    below.reverse();
    below.append(&mut above);
    below.dedup();
    below
}

/// The cuts of a span of `cells` equal cells graded `levels` times
/// towards its first cell when `low` and its last when `high`, in cells
/// from its start: the whole cells, with the grading between.
fn graded(cells: usize, levels: u32, low: bool, high: bool) -> Vec<f64> {
    let mut offsets = grade_offsets(cells, levels, low, high)
        .into_iter()
        .peekable();
    let mut cuts = Vec::with_capacity(cells.saturating_add(offsets.len()).saturating_add(1));
    for cell in 0..=cells {
        while let Some(at) = offsets.next_if(|&at| at < cell as f64) {
            cuts.push(at);
        }
        cuts.push(cell as f64);
    }
    cuts
}

/// The parts [`graded`] cuts the span into.
fn graded_parts(cells: usize, levels: u32, low: bool, high: bool) -> usize {
    cells.saturating_add(grade_offsets(cells, levels, low, high).len())
}

/// A convex panel of up to four vertices, dropping a vertex that repeats
/// its neighbour, which marks the apex of a triangle.
fn quad(p0: [f64; 2], p1: [f64; 2], p2: [f64; 2], p3: [f64; 2]) -> Vec<[f64; 2]> {
    let mut vertices = Vec::with_capacity(4);
    for p in [p0, p1, p2, p3] {
        if vertices.last() != Some(&p) {
            vertices.push(p);
        }
    }
    if vertices.len() > 1 && vertices.first() == vertices.last() {
        vertices.pop();
    }
    vertices
}

/// Area, unit normal and area centroid of a convex polygon of `vertices`
/// in order: Newell's method about the first vertex for the area vector,
/// and a fan of triangles from that vertex for the centroid. `Err` when
/// the area is not positive and finite.
fn finish(vertices: &[[f64; 3]]) -> Result<(f64, [f64; 3], [f64; 3]), ()> {
    let first = vertices[0];
    let relative = |v: [f64; 3]| [v[0] - first[0], v[1] - first[1], v[2] - first[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let mut normal = [0.0; 3];
    let mut weighted = [0.0; 3];
    let mut total = 0.0;
    for i in 0..vertices.len() {
        let (a, b) = (
            relative(vertices[i]),
            relative(vertices[(i + 1) % vertices.len()]),
        );
        let c = cross(a, b);
        for axis in 0..3 {
            normal[axis] += c[axis];
        }
        if i > 0 && i + 1 < vertices.len() {
            let weight = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
            for axis in 0..3 {
                weighted[axis] +=
                    weight * (first[axis] + vertices[i][axis] + vertices[i + 1][axis]);
            }
            total += weight;
        }
    }
    let norm = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
    let area = norm / 2.0;
    if !(area > 0.0 && area.is_finite() && total > 0.0) {
        return Err(());
    }
    let mut centroid = [0.0; 3];
    for axis in 0..3 {
        centroid[axis] = weighted[axis] / total / 3.0;
    }
    Ok((area, normal.map(|n| n / norm), centroid))
}

fn panel(conductor: usize, surface: Surface, vertices: Vec<[f64; 3]>) -> Result<Panel, ()> {
    if vertices.len() < 3 {
        return Err(());
    }
    let (area, normal, centroid) = finish(&vertices)?;
    Ok(Panel {
        conductor,
        surface,
        vertices,
        area,
        normal,
        centroid,
    })
}

/// Settings shared by every shape of one mesh.
struct Meshing {
    convention: SurfaceConvention,
    /// Largest edge in database units, for the drawing.
    edge_dbu: f64,
    /// Largest edge in micrometres, for heights.
    edge_um: f64,
    /// Times the cells next to a conductor edge are halved.
    grading: u32,
    /// Parts each cell, graded or not, is cut into along each axis, as [`mesh_split`]
    /// says.
    split: usize,
    /// Metres per database unit.
    dbu_m: f64,
    /// Panels the whole mesh may hold.
    max_panels: usize,
}

impl Meshing {
    /// An upper bound on the panels of the shape under the convention:
    /// the one sheet of a thin sheet, the two faces and the walls of a
    /// finite thickness.
    fn bound(&self, shape: &Prepared) -> Result<usize, Error> {
        let faces = shape.face_bound(self.edge_dbu, self.grading, self.split)?;
        Ok(match self.convention {
            SurfaceConvention::ThinSheet => faces,
            SurfaceConvention::FiniteThickness => faces.saturating_mul(2).saturating_add(
                shape.wall_count(self.edge_dbu, self.edge_um, self.grading, self.split),
            ),
        })
    }

    /// The panels the shapes mesh into when that is above `budget`, found
    /// before any is made. Above [`MAX_PANELS`] the bound stands for the
    /// count, which is then not worth taking.
    fn over_budget(&self, shapes: &[Prepared], budget: usize) -> Result<Option<usize>, Error> {
        let mut bound = 0usize;
        for shape in shapes {
            bound = bound.saturating_add(self.bound(shape)?);
        }
        if bound <= budget {
            return Ok(None);
        }
        if bound > self.max_panels {
            return Ok(Some(bound));
        }
        let mut count = 0usize;
        for shape in shapes {
            let xs = shape.slabs();
            let mut faces = 0usize;
            for slab in xs.windows(2) {
                for band in shape.bands(slab[0], slab[1]) {
                    let panels = band.panel_count(self.edge_dbu, self.grading, self.split);
                    faces = faces.saturating_add(panels.map_err(|()| shape.overflow())?);
                }
            }
            count = count.saturating_add(match self.convention {
                SurfaceConvention::ThinSheet => faces,
                SurfaceConvention::FiniteThickness => faces.saturating_mul(2).saturating_add(
                    shape.wall_count(self.edge_dbu, self.edge_um, self.grading, self.split),
                ),
            });
        }
        Ok((count > budget).then_some(count))
    }

    /// Sums the bounds of the shapes in input order and refuses the mesh
    /// at the first shape that takes the running total above
    /// `self.max_panels`, before any panel is cut; a total equal to the
    /// limit is allowed. A shape over the limit on its own is refused the
    /// same way, as the total is at least its own bound.
    fn preflight(&self, shapes: &[Prepared]) -> Result<(), Error> {
        let mut total = 0usize;
        for shape in shapes {
            total = total.saturating_add(self.bound(shape)?);
            if total > self.max_panels {
                return Err(Error::MeshTooLarge(total));
            }
        }
        Ok(())
    }

    fn shape(&self, shape: &Prepared, panels: &mut Vec<Panel>) -> Result<(), Error> {
        let footprint = shape.footprint(self.edge_dbu, self.grading, self.split)?;
        self.faces(shape, &footprint, panels)?;
        self.walls(shape, panels)
    }

    /// The mid-plane sheet, or the top face then the bottom face with its
    /// vertices reversed, so the normal points down.
    fn faces(
        &self,
        shape: &Prepared,
        footprint: &[Vec<[f64; 2]>],
        panels: &mut Vec<Panel>,
    ) -> Result<(), Error> {
        let to_m = |um: f64| um * MICROMETRE;
        let lift = |polygon: &[[f64; 2]], z: f64| -> Vec<[f64; 3]> {
            polygon
                .iter()
                .map(|&[x, y]| [x * self.dbu_m, y * self.dbu_m, z])
                .collect()
        };
        match self.convention {
            SurfaceConvention::ThinSheet => {
                let z = to_m(shape.z_bottom_um + shape.thickness_um / 2.0);
                for polygon in footprint {
                    panels.push(
                        panel(shape.conductor, Surface::Midplane, lift(polygon, z))
                            .map_err(|()| shape.overflow())?,
                    );
                }
            }
            SurfaceConvention::FiniteThickness => {
                let top = to_m(shape.z_bottom_um + shape.thickness_um);
                let low = to_m(shape.z_bottom_um);
                for polygon in footprint {
                    panels.push(
                        panel(shape.conductor, Surface::Top, lift(polygon, top))
                            .map_err(|()| shape.overflow())?,
                    );
                }
                for polygon in footprint {
                    let mut reversed = lift(polygon, low);
                    reversed.reverse();
                    panels.push(
                        panel(shape.conductor, Surface::Bottom, reversed)
                            .map_err(|()| shape.overflow())?,
                    );
                }
            }
        }
        Ok(())
    }

    /// A wall along every edge of every ring, cut along the edge and from
    /// the bottom face up to the top face, the vertices ordered so that
    /// the normal points away from the metal. Both cuts are graded
    /// towards the ends of the wall: in height towards the rims of the
    /// two faces, always edges; along the edge towards a corner of the
    /// ring, where the wall meets its neighbour, and not towards a vertex
    /// the ring runs straight through.
    fn walls(&self, shape: &Prepared, panels: &mut Vec<Panel>) -> Result<(), Error> {
        if self.convention == SurfaceConvention::ThinSheet {
            return Ok(());
        }
        let to_m = |um: f64| um * MICROMETRE;
        let low = to_m(shape.z_bottom_um);
        let top = to_m(shape.z_bottom_um + shape.thickness_um);
        let rows = parts(shape.thickness_um, self.edge_um);
        let up = subdivide(&graded(rows, self.grading, true, true), self.split);
        for (segment, turns) in shape.rings().flat_map(corners) {
            let length = parts(length_dbu(&segment), self.edge_dbu);
            let along = graded(length, self.grading, turns[0], turns[1]);
            let along = subdivide(&along, self.split);
            let at = |t: f64| {
                [
                    (segment.a.x as f64 + (segment.b.x - segment.a.x) as f64 * t) * self.dbu_m,
                    (segment.a.y as f64 + (segment.b.y - segment.a.y) as f64 * t) * self.dbu_m,
                ]
            };
            for cut in along.windows(2) {
                let (p, q) = (at(cut[0] / length as f64), at(cut[1] / length as f64));
                for row in up.windows(2) {
                    // The bottom row starts exactly on the bottom face and
                    // the top row ends exactly on the top face.
                    let z0 = if row[0] == 0.0 {
                        low
                    } else {
                        low + (top - low) * row[0] / rows as f64
                    };
                    let z1 = if row[1] == rows as f64 {
                        top
                    } else {
                        low + (top - low) * row[1] / rows as f64
                    };
                    let lifted = vec![
                        [p[0], p[1], z0],
                        [q[0], q[1], z0],
                        [q[0], q[1], z1],
                        [p[0], p[1], z1],
                    ];
                    panels.push(
                        panel(shape.conductor, Surface::Sidewall, lifted)
                            .map_err(|()| shape.overflow())?,
                    );
                }
            }
        }
        Ok(())
    }
}

/// Refuses two shapes that meet where their layers overlap in height:
/// different conductors would be shorted, and one conductor would count
/// one surface twice.
fn check_contacts(shapes: &[Prepared]) -> Result<(), Error> {
    for first in 0..shapes.len() {
        for second in first + 1..shapes.len() {
            let (a, b) = (&shapes[first], &shapes[second]);
            let (a_top, b_top) = (
                a.z_bottom_um + a.thickness_um,
                b.z_bottom_um + b.thickness_um,
            );
            if a.z_bottom_um <= b_top && b.z_bottom_um <= a_top && a.meets(b) {
                return Err(if a.conductor == b.conductor {
                    Error::CoincidentConductor { first, second }
                } else {
                    Error::IncompatibleOverlap { first, second }
                });
            }
        }
    }
    Ok(())
}

#[derive(Default)]
struct Conductors {
    names: Vec<String>,
    by_name: HashMap<String, usize>,
}

impl Conductors {
    /// Index of `name`, appended on its first appearance.
    fn index_of(&mut self, name: &str) -> usize {
        if let Some(&index) = self.by_name.get(name) {
            return index;
        }
        let index = self.names.len();
        self.names.push(name.to_owned());
        self.by_name.insert(name.to_owned(), index);
        index
    }
}

/// Cuts `geometry` into panels.
///
/// # Errors
///
/// Every setting, layer, geometry and overlap fault is an [`Error`], and
/// so is a mesh whose shapes together bound more panels than this build
/// assembles, a bound summed over the shapes before any panel is cut, or
/// a panel too small for the output arithmetic; nothing is returned for
/// a refused geometry.
pub fn mesh(geometry: &Geometry<'_>, control: &MeshControl) -> Result<PanelMesh, Error> {
    mesh_within(geometry, control, MAX_PANELS)
}

/// [`mesh`] with every cell, graded or not, cut into `split` equal cells
/// along each of its two axes: each `split` above one is a strictly finer
/// mesh, whatever `max_edge_um` is, and one is [`mesh`] itself. A mesh of
/// more than `budget` panels is not made: the inner `Err` is its panels.
pub(crate) fn mesh_split(
    geometry: &Geometry<'_>,
    control: &MeshControl,
    split: usize,
    budget: Option<usize>,
) -> Result<Result<PanelMesh, usize>, Error> {
    mesh_split_within(geometry, control, split, MAX_PANELS, budget)
}

/// [`mesh`] under a panel limit of `max_panels` in place of [`MAX_PANELS`].
fn mesh_within(
    geometry: &Geometry<'_>,
    control: &MeshControl,
    max_panels: usize,
) -> Result<PanelMesh, Error> {
    let mesh = mesh_split_within(geometry, control, 1, max_panels, None)?;
    Ok(mesh.unwrap_or_else(|_| unreachable!("there is no budget")))
}

fn mesh_split_within(
    geometry: &Geometry<'_>,
    control: &MeshControl,
    split: usize,
    max_panels: usize,
    budget: Option<usize>,
) -> Result<Result<PanelMesh, usize>, Error> {
    if !(geometry.dbu_um.is_finite() && geometry.dbu_um > 0.0) {
        return Err(Error::InvalidDatabaseUnit(geometry.dbu_um));
    }
    if !valid_mesh_limit(control.max_edge_um) {
        return Err(Error::InvalidMesh);
    }
    let layers: HashMap<&str, &ConductorLayer> = geometry
        .stackup
        .conductors
        .iter()
        .map(|layer| (layer.name.as_str(), layer))
        .collect();
    let mut conductors = Conductors::default();
    let mut shapes = Vec::with_capacity(geometry.shapes.len());
    let mut etch_biases = Vec::with_capacity(geometry.shapes.len());
    for (index, shape) in geometry.shapes.iter().enumerate() {
        if shape.conductor.trim().is_empty() {
            return Err(Error::BlankConductor(index));
        }
        let layer =
            layers
                .get(shape.layer.as_str())
                .copied()
                .ok_or_else(|| Error::UnknownLayer {
                    shape: index,
                    layer: shape.layer.clone(),
                })?;
        if !(layer.z_bottom_um.is_finite()
            && layer.thickness_um.is_finite()
            && layer.thickness_um > 0.0)
        {
            return Err(Error::InvalidLayer {
                shape: index,
                layer: shape.layer.clone(),
            });
        }
        let conductor = conductors.index_of(&shape.conductor);
        shapes.push(Prepared::new(
            &shape.outline,
            &shape.holes,
            index,
            conductor,
            layer,
        )?);
        etch_biases.push(layer.etch_bias_um);
    }

    // Shapes that meet as drawn are refused whatever the bias does to
    // them; the check on the drawn shapes is that on the biased ones when
    // no bias is nonzero.
    if etch_biases.iter().any(|&bias| bias != 0.0) {
        check_contacts(&shapes)?;
        for ((shape, &etch_bias_um), prepared) in
            geometry.shapes.iter().zip(&etch_biases).zip(&mut shapes)
        {
            if etch_bias_um == 0.0 {
                continue;
            }
            let region = bias::apply(&shape.outline, &shape.holes, etch_bias_um, geometry.dbu_um)
                .map_err(|source| Error::EtchBias {
                shape: prepared.index,
                source,
            })?;
            *prepared = Prepared::new(
                &region.outline,
                &region.holes,
                prepared.index,
                prepared.conductor,
                layers[shape.layer.as_str()],
            )?;
        }
    }
    check_contacts(&shapes)?;

    let meshing = Meshing {
        convention: geometry.surface,
        edge_dbu: control.max_edge_um / geometry.dbu_um,
        edge_um: control.max_edge_um,
        grading: control.edge_grading,
        split,
        dbu_m: geometry.dbu_um * MICROMETRE,
        max_panels,
    };
    if let Some(budget) = budget {
        if let Some(panels) = meshing.over_budget(&shapes, budget)? {
            return Ok(Err(panels));
        }
    }
    meshing.preflight(&shapes)?;
    let mut panels = Vec::new();
    for shape in &shapes {
        meshing.shape(shape, &mut panels)?;
    }
    let floating = geometry
        .floating
        .iter()
        .map(|conductor| {
            conductors
                .by_name
                .get(conductor)
                .copied()
                .ok_or_else(|| Error::UnknownFloating {
                    conductor: conductor.clone(),
                })
        })
        .collect::<Result<BTreeSet<usize>, Error>>()?;
    Ok(Ok(PanelMesh {
        conductors: conductors.names,
        panels,
        floating,
    }))
}

/// Vacuum permittivity in farads per metre, the CODATA 2018 value that
/// `pex::benchmarks` holds in femtofarads per micrometre.
pub const EPSILON_0: f64 = 8.854_187_812_8e-12;

/// Largest mesh one dense solve takes. The matrix holds one double per
/// pair of panels, 512 MiB at this limit. [`solve_windowed`] takes each
/// window to it, and `pex::pipeline` solves a mesh above it window by
/// window.
pub const MAX_SOLVE_PANELS: usize = 8192;

/// Two panels are near when their centroids are no further apart than this
/// many times the sum of their radii.
const NEAR: f64 = 1.3;

/// Two unit normals are parallel when the magnitude of their dot product
/// is within this of one.
const PARALLEL: f64 = 1e-12;

/// A panel is flat when no vertex leaves its plane by more than this
/// fraction of its radius, and convex when no corner turns back by more
/// than this sine.
const FLATNESS: f64 = 1e-9;

/// A Cholesky pivot at or below this fraction of its diagonal entry marks
/// the potential matrix singular.
const PIVOT_FLOOR: f64 = 1e-12;

/// Panels of two conductors touch when they come within this fraction of
/// the sum of their radii.
const CONTACT: f64 = 1e-9;

/// A branch of the solved network, a coupling or a capacitance to the
/// reference, may be negative by this fraction of the largest diagonal
/// entry of the matrix, the rounding of the substitutions, and no more.
const BRANCH_FLOOR: f64 = 1e-12;

/// What bounds the dielectric around the conductors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Boundary {
    /// The dielectric fills all space and potentials are referred to
    /// infinity.
    Open,
    /// A grounded conducting plane at height `z_um` micrometres in the
    /// frame of the stackup, with the dielectric filling the half space
    /// above it. Every panel must lie strictly above the plane.
    GroundPlane { z_um: f64 },
}

/// The homogeneous dielectric of a field solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Medium {
    /// Relative permittivity, finite and positive.
    pub epsilon_r: f64,
    /// What bounds the dielectric.
    pub boundary: Boundary,
}

/// Numerical settings of [`solve`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolveControl {
    /// Absolute tolerance of each adaptive edge integral, as a fraction
    /// of the product of the two edge lengths and the reach of the pair
    /// of panels. Finite and positive.
    pub integral_tolerance: f64,
    /// Most times an interval of an edge integral is halved before the
    /// integral is given up as not converged.
    pub max_bisections: u32,
    /// Largest potential error left on any panel, in volts per volt of
    /// excitation. Finite and positive.
    pub potential_tolerance: f64,
    /// Most steps of iterative refinement spent on one excitation.
    pub max_refinements: u32,
}

impl Default for SolveControl {
    fn default() -> Self {
        Self {
            integral_tolerance: 1e-9,
            max_bisections: 16,
            potential_tolerance: 1e-9,
            max_refinements: 3,
        }
    }
}

/// Result of [`solve`].
#[derive(Debug, Clone, PartialEq)]
pub struct Maxwell {
    /// Conductor IDs in the order of [`PanelMesh::conductors`], which is
    /// the order of the rows and columns of `matrix`, without the
    /// conductors that float: they have no row, no column and no column
    /// of `charges`. [`PanelMesh::rows`] gives the row of each conductor.
    pub conductors: Vec<String>,
    /// Maxwell capacitance matrix in farads: `matrix[i][j]` is the charge
    /// on conductor `i` in coulombs with conductor `j` at one volt and
    /// every other conductor, and the reference, at zero, the floating
    /// conductors left to float.
    pub matrix: Vec<Vec<f64>>,
    /// Panel charges in coulombs: `charges[j][p]` is the charge on panel
    /// `p` of the mesh with conductor `j` at one volt and every other
    /// conductor at zero, the floating conductors left to float. Row `i`
    /// of column `j` of `matrix` is their sum over the panels of
    /// conductor `i`; summed over the panels of a floating conductor they
    /// are zero. One column per conductor that does not float, in their
    /// order.
    pub charges: Vec<Vec<f64>>,
    /// The ordered solve inputs that index the charge columns.
    charge_mesh: Option<ChargeMesh>,
}

/// Only the mesh data read by the solve. Panel areas, normals and
/// centroids are derived from the vertices.
#[derive(Debug, Clone, PartialEq)]
struct ChargeMesh {
    conductors: Vec<String>,
    floating: BTreeSet<usize>,
    panels: Vec<(usize, Vec<[f64; 3]>)>,
}

impl Maxwell {
    /// Construct a port matrix without panel charges, for example for
    /// [SPICE output](crate::spice::write_rc_subckt). Distributed RC
    /// extraction requires the panel charges returned by a mesh solve.
    pub fn from_matrix(conductors: Vec<String>, matrix: Vec<Vec<f64>>) -> Self {
        Self {
            conductors,
            matrix,
            charges: Vec::new(),
            charge_mesh: None,
        }
    }

    /// A result over the panels of `mesh`, which index its charge columns.
    pub(crate) fn of_mesh(
        mesh: &PanelMesh,
        conductors: Vec<String>,
        matrix: Vec<Vec<f64>>,
        charges: Vec<Vec<f64>>,
    ) -> Self {
        Self {
            conductors,
            matrix,
            charges,
            charge_mesh: Some(ChargeMesh {
                conductors: mesh.conductors.clone(),
                floating: mesh.floating.clone(),
                panels: mesh
                    .panels
                    .iter()
                    .map(|panel| (panel.conductor, panel.vertices.clone()))
                    .collect(),
            }),
        }
    }

    pub(crate) fn charges_match_mesh(&self, mesh: &PanelMesh) -> bool {
        self.charge_mesh.as_ref().is_some_and(|source| {
            source.conductors == mesh.conductors
                && source.floating == mesh.floating
                && source.panels.len() == mesh.panels.len()
                && source
                    .panels
                    .iter()
                    .zip(&mesh.panels)
                    .all(|((owner, vertices), panel)| {
                        *owner == panel.conductor && *vertices == panel.vertices
                    })
        })
    }
}

/// Why a mesh was not solved.
#[derive(Debug, Clone, PartialEq)]
pub enum SolveError {
    /// `epsilon_r` is not finite and strictly positive.
    InvalidPermittivity(f64),
    /// A slab's `conductivity_s_per_m` is not finite or is negative.
    InvalidConductivity(f64),
    /// A slab's loss tangent is negative or not finite, or `epsilon_r` times
    /// it overflows.
    InvalidLossTangent(f64),
    /// The frequency in hertz is not finite or is negative, or is positive
    /// but so small that `σ / (ω ε₀)` of a conductive slab overflows.
    InvalidFrequency(f64),
    /// A stratified solve needs at least one dielectric slab.
    NoDielectrics,
    /// A slab has invalid or unrepresentable faces.
    InvalidSlab { slab: usize },
    /// Adjacent dielectric faces leave a gap or overlap (heights in µm).
    SlabDiscontinuity { top_um: f64, bottom_um: f64 },
    /// A single panel spans two dielectric regions.
    CrossesInterface { panel: usize, z_um: f64 },
    /// The height of the ground plane is not finite.
    InvalidGroundPlane(f64),
    /// `integral_tolerance` or `potential_tolerance` is not finite and
    /// strictly positive.
    InvalidControl,
    /// The mesh holds `panels` panels, above the `limit` of one dense
    /// solve.
    TooManyPanels { panels: usize, limit: usize },
    /// Panel `panel` has fewer than three or more than four vertices, a
    /// coordinate that is not finite, an edge of no length or no area, or
    /// is not flat and convex.
    InvalidPanel { panel: usize },
    /// Panel `panel` names conductor `conductor`, beyond the list of
    /// conductors.
    UnknownConductor { panel: usize, conductor: usize },
    /// Conductor `conductor` has no panel, so it carries no charge.
    EmptyConductor { conductor: usize },
    /// [`PanelMesh::floating`] names conductor `conductor`, beyond the
    /// list of conductors.
    UnknownFloating { conductor: usize },
    /// The capacitance matrix of the floating conductors, each held at one
    /// volt in turn as it is eliminated, is singular or not positive
    /// definite at floating conductor `conductor`, its index in
    /// [`PanelMesh::conductors`]: the mesh is too coarse for the metal to
    /// be eliminated, or two floating conductors are all but touching.
    FloatingSingular { conductor: usize },
    /// Panel `panel` touches the ground plane or lies below it.
    PanelNotAboveGround { panel: usize },
    /// Panels `first` and `second` belong to different conductors and
    /// touch, cross or overlap, which shorts the two conductors.
    ConductorsTouch { first: usize, second: usize },
    /// Kernel quadrature over panels `first` and `second` exceeded a numerical
    /// limit, or the adaptive rule failed to reach its tolerance.
    IntegralNotConverged { first: usize, second: usize },
    /// The potential matrix is singular, or not positive definite, to
    /// working precision: the potential of panel `panel` is fixed by the
    /// panels before it. Coincident panels do this.
    Singular { panel: usize },
    /// The excitation of conductor `conductor` left an error of
    /// `residual`, above `potential_tolerance`, after `max_refinements`
    /// refinements: a potential error in volts per volt on some panel or,
    /// with floating conductors, a net charge left on one of them as a
    /// fraction of the charge on the excited panels.
    NotConverged { conductor: usize, residual: f64 },
    /// The mesh is too coarse for the solved network to be physical, and
    /// needs refining. For `row` other than `column`, `value` is the
    /// entry of the matrix between those two conductors, in farads,
    /// which came out positive: a negative coupling capacitance. For
    /// `row` equal to `column` it is the sum of that row, which came out
    /// negative: a negative capacitance to the reference.
    Underresolved {
        row: usize,
        column: usize,
        value: f64,
    },
    /// The admittance solved at a positive frequency is not that of a
    /// passive network, and the mesh needs refining. With `conductance`
    /// set, the conductance matrix `G` is not positive semidefinite
    /// within the accuracy of the integrals, and `value` is the failing
    /// pivot in siemens of `G` with that allowance on its diagonal.
    /// Otherwise the capacitance matrix `C_eff` is not positive definite
    /// and `value` is its failing pivot in farads.
    NotPassive { conductance: bool, value: f64 },
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPermittivity(epsilon_r) => write!(
                f,
                "relative permittivity must be finite and positive, got {epsilon_r}"
            ),
            Self::InvalidLossTangent(tangent) => write!(
                f,
                "loss tangent must be finite and not negative, got {tangent}"
            ),
            Self::InvalidConductivity(sigma) => write!(
                f,
                "conductivity must be finite and not negative, got {sigma} S/m"
            ),
            Self::InvalidFrequency(hertz) => write!(
                f,
                "frequency must be finite, not negative and large enough for the complex \
                 permittivity to be finite, got {hertz} Hz"
            ),
            Self::NoDielectrics => write!(f, "the stackup has no dielectric slabs"),
            Self::InvalidSlab { slab } => write!(f, "dielectric slab {slab} has invalid faces"),
            Self::SlabDiscontinuity { top_um, bottom_um } => write!(
                f,
                "adjacent slab faces at {top_um} and {bottom_um} µm leave a gap or overlap"
            ),
            Self::CrossesInterface { panel, z_um } => write!(
                f,
                "panel {panel} crosses the dielectric interface at {z_um} µm"
            ),
            Self::InvalidGroundPlane(z_um) => {
                write!(f, "ground plane height must be finite, got {z_um}")
            }
            Self::InvalidControl => write!(
                f,
                "integral_tolerance and potential_tolerance must be finite and positive"
            ),
            Self::TooManyPanels { panels, limit } => write!(
                f,
                "the mesh has {panels} panels, above the limit of {limit} of a dense solve"
            ),
            Self::InvalidPanel { panel } => write!(
                f,
                "panel {panel} is not a flat convex triangle or quadrilateral of finite \
                 vertices and positive area"
            ),
            Self::UnknownConductor { panel, conductor } => write!(
                f,
                "panel {panel} names conductor {conductor}, beyond the list of conductors"
            ),
            Self::EmptyConductor { conductor } => {
                write!(f, "conductor {conductor} has no panel")
            }
            Self::UnknownFloating { conductor } => write!(
                f,
                "conductor {conductor} is named floating, beyond the list of conductors"
            ),
            Self::FloatingSingular { conductor } => write!(
                f,
                "the capacitance matrix of the floating conductors is singular or not \
                 positive definite at floating conductor {conductor}; refine the mesh"
            ),
            Self::PanelNotAboveGround { panel } => {
                write!(f, "panel {panel} touches or lies below the ground plane")
            }
            Self::ConductorsTouch { first, second } => write!(
                f,
                "panels {first} and {second} of different conductors touch or overlap"
            ),
            Self::Underresolved { row, column, value } if row == column => write!(
                f,
                "the mesh is too coarse: the capacitance of conductor {row} to the reference \
                 came out at {value} F; refine the mesh"
            ),
            Self::Underresolved { row, column, value } => write!(
                f,
                "the mesh is too coarse: the matrix entry of conductors {row} and {column} \
                 came out at {value} F, a negative coupling; refine the mesh"
            ),
            Self::NotPassive {
                conductance: true,
                value,
            } => write!(
                f,
                "the mesh is too coarse: the conductance matrix is not positive semidefinite \
                 (pivot {value} S); refine the mesh"
            ),
            Self::NotPassive {
                conductance: false,
                value,
            } => write!(
                f,
                "the mesh is too coarse: the effective capacitance matrix is not positive \
                 definite (pivot {value} F); refine the mesh"
            ),
            Self::IntegralNotConverged { first, second } => write!(
                f,
                "the kernel integral over panels {first} and {second} did not converge"
            ),
            Self::Singular { panel } => write!(
                f,
                "the potential matrix is singular or not positive definite at panel {panel}"
            ),
            Self::NotConverged {
                conductor,
                residual,
            } => write!(
                f,
                "the excitation of conductor {conductor} left a relative error of {residual} \
                 in potential or floating charge"
            ),
        }
    }
}

impl std::error::Error for SolveError {}

fn minus(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Gauss-Legendre nodes and weights of `order` points on `[0, 1]`: the
/// roots of the Legendre polynomial `P_n` by Newton's method from the
/// asymptotic estimate `cos(π (i + 3/4) / (n + 1/2))`, with `P_n` from
/// its three-term recurrence and the weights `2 / ((1 − x²) P_n′(x)²)`
/// on `[-1, 1]` (Abramowitz and Stegun, *Handbook of Mathematical
/// Functions*, 1964, 25.4.29).
fn gauss_legendre(order: usize) -> Vec<(f64, f64)> {
    let n = order as f64;
    (0..order)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..64 {
                let (mut value, mut previous) = (1.0, 0.0);
                for k in 0..order {
                    let k = k as f64;
                    let next = ((2.0 * k + 1.0) * x * value - k * previous) / (k + 1.0);
                    previous = value;
                    value = next;
                }
                slope = n * (x * value - previous) / (x * x - 1.0);
                let step = value / slope;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (0.5 * (1.0 - x), 1.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

/// The quadrature rules of one solve, each on `[0, 1]`.
struct Rules {
    /// Gauss-Legendre rules of two to four nodes, for the two axes of a
    /// panel away from the source.
    far: [Vec<(f64, f64)>; 3],
    /// Eight Gauss-Legendre nodes drawn towards both ends by the
    /// substitution `t = s² (3 − 2 s)`, for the two axes of a panel near
    /// the source.
    near: Vec<(f64, f64)>,
    /// Six Gauss-Legendre nodes, for the adaptive edge integrals.
    line: Vec<(f64, f64)>,
}

impl Rules {
    fn new() -> Self {
        Self {
            far: [2, 3, 4].map(gauss_legendre),
            near: gauss_legendre(8)
                .into_iter()
                .map(|(s, w)| (s * s * (3.0 - 2.0 * s), w * 6.0 * s * (1.0 - s)))
                .collect(),
            line: gauss_legendre(6),
        }
    }
}

/// A validated panel with a frame in its own plane.
#[derive(Clone)]
struct Facet {
    /// Three or four.
    count: usize,
    /// The vertices; a triangle repeats its last one.
    corners: [[f64; 3]; 4],
    centroid: [f64; 3],
    normal: [f64; 3],
    /// Two unit vectors in the plane, with `axes[0] × axes[1]` the normal.
    axes: [[f64; 3]; 2],
    /// The vertices on `axes` about the centroid, counter-clockwise.
    flat: [[f64; 2]; 4],
    /// The unit vector along the edge that leaves each vertex, on `axes`.
    tangent: [[f64; 2]; 4],
    /// The length of the edge that leaves each vertex.
    length: [f64; 4],
    area: f64,
    /// Largest distance of a vertex from the centroid.
    radius: f64,
}

impl Facet {
    /// `None` for anything but a flat convex triangle or quadrilateral of
    /// finite vertices, edges of positive length and positive area.
    fn new(vertices: &[[f64; 3]]) -> Option<Self> {
        let count = vertices.len();
        if !(3..=4).contains(&count) || vertices.iter().flatten().any(|c| !c.is_finite()) {
            return None;
        }
        let (area, normal, centroid) = finish(vertices).ok()?;
        let first = minus(vertices[1], vertices[0]);
        let span = norm(first);
        if !(span > 0.0 && span.is_finite()) {
            return None;
        }
        let along = first.map(|c| c / span);
        let axes = [along, cross(normal, along)];
        let mut facet = Self {
            count,
            corners: [vertices[count - 1]; 4],
            centroid,
            normal,
            axes,
            flat: [[0.0; 2]; 4],
            tangent: [[0.0; 2]; 4],
            length: [0.0; 4],
            area,
            radius: 0.0,
        };
        for (k, &vertex) in vertices.iter().enumerate() {
            let offset = minus(vertex, centroid);
            facet.corners[k] = vertex;
            facet.flat[k] = [dot(offset, axes[0]), dot(offset, axes[1])];
            facet.radius = facet.radius.max(norm(offset));
        }
        for (k, &vertex) in vertices.iter().enumerate() {
            if dot(minus(vertex, centroid), normal).abs() > FLATNESS * facet.radius {
                return None;
            }
            let (a, b) = (facet.flat[k], facet.flat[(k + 1) % count]);
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let length = dx.hypot(dy);
            if !(length > 0.0 && length.is_finite()) {
                return None;
            }
            facet.tangent[k] = [dx / length, dy / length];
            facet.length[k] = length;
        }
        for k in 0..count {
            let (s, t) = (facet.tangent[k], facet.tangent[(k + 1) % count]);
            if s[0] * t[1] - s[1] * t[0] < -FLATNESS {
                return None;
            }
        }
        Some(facet)
    }

    /// `∫ dS′ / |r − r′|` over the facet, in metres: the potential at `r`
    /// of a uniform unit charge density on it, times `4π ε`. The module
    /// documentation gives the closed form.
    fn potential(&self, r: [f64; 3]) -> f64 {
        let offset = minus(r, self.centroid);
        let (x, y) = (dot(offset, self.axes[0]), dot(offset, self.axes[1]));
        let d = dot(offset, self.normal).abs();
        let mut sum = 0.0;
        for k in 0..self.count {
            let (a, b) = (self.flat[k], self.flat[(k + 1) % self.count]);
            let [tx, ty] = self.tangent[k];
            // Signed distances along the edge to its ends, and the
            // distance from its line, positive on the inner side.
            let lower = (a[0] - x) * tx + (a[1] - y) * ty;
            let upper = (b[0] - x) * tx + (b[1] - y) * ty;
            let inward = (a[0] - x) * ty - (a[1] - y) * tx;
            let reach = inward * inward + d * d;
            if inward == 0.0 || reach == 0.0 {
                // On the line of the edge both terms vanish in the limit.
                continue;
            }
            let (to_lower, to_upper) = (
                (reach + lower * lower).sqrt(),
                (reach + upper * upper).sqrt(),
            );
            // ln((R⁺ + l⁺) / (R⁻ + l⁻)) in the form that adds magnitudes.
            let log = if lower >= 0.0 {
                ((to_upper + upper) / (to_lower + lower)).ln()
            } else if upper <= 0.0 {
                ((to_lower - lower) / (to_upper - upper)).ln()
            } else {
                ((to_upper + upper) * (to_lower - lower) / reach).ln()
            };
            sum += inward * log;
            if d > 0.0 {
                sum -= d
                    * ((inward * upper / (reach + d * to_upper)).atan()
                        - (inward * lower / (reach + d * to_lower)).atan());
            }
        }
        sum
    }

    /// The height of `r` over the plane of the facet, when the foot of the
    /// perpendicular dropped from `r` lies on the facet or its outline.
    fn over(&self, r: [f64; 3]) -> Option<f64> {
        let offset = minus(r, self.centroid);
        let (x, y) = (dot(offset, self.axes[0]), dot(offset, self.axes[1]));
        (0..self.count)
            .all(|k| {
                let (a, [tx, ty]) = (self.flat[k], self.tangent[k]);
                (a[0] - x) * ty - (a[1] - y) * tx >= 0.0
            })
            .then(|| dot(offset, self.normal))
    }

    /// `∫ f dS` over the facet by `rule` on each axis of the bilinear map
    /// of the unit square onto its corners; a triangle is the
    /// quadrilateral whose last two corners coincide.
    fn integrate<T>(&self, rule: &[(f64, f64)], f: impl Fn([f64; 3]) -> T) -> T
    where
        T: Copy + Default + std::ops::Add<Output = T> + std::ops::Mul<f64, Output = T>,
    {
        let [a, b, c, d] = self.corners;
        let mut sum = T::default();
        for &(u, wu) in rule {
            for &(v, wv) in rule {
                let point: [f64; 3] = std::array::from_fn(|i| {
                    (1.0 - u) * (1.0 - v) * a[i]
                        + u * (1.0 - v) * b[i]
                        + u * v * c[i]
                        + (1.0 - u) * v * d[i]
                });
                let du: [f64; 3] =
                    std::array::from_fn(|i| (1.0 - v) * (b[i] - a[i]) + v * (c[i] - d[i]));
                let dv: [f64; 3] =
                    std::array::from_fn(|i| (1.0 - u) * (d[i] - a[i]) + u * (c[i] - b[i]));
                sum = sum + f(point) * (wu * wv * norm(cross(du, dv)));
            }
        }
        sum
    }
}

/// The least distance between the segments from `p0` to `p1` and from
/// `q0` to `q1`, both of positive length: the minimum of
/// `|p0 + s u − q0 − t v|` over the unit square of `(s, t)`, with `u` and
/// `v` the two segments, from the stationary point on the two lines and,
/// where that leaves a segment, the nearest point to the end it left by.
fn segment_gap(p0: [f64; 3], p1: [f64; 3], q0: [f64; 3], q1: [f64; 3]) -> f64 {
    let (u, v, w) = (minus(p1, p0), minus(q1, q0), minus(p0, q0));
    let (a, b, e) = (dot(u, u), dot(u, v), dot(v, v));
    let (c, f) = (dot(u, w), dot(v, w));
    let denominator = a * e - b * b;
    let mut s = if denominator > 0.0 {
        ((b * f - c * e) / denominator).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let mut t = (b * s + f) / e;
    if t < 0.0 {
        t = 0.0;
        s = (-c / a).clamp(0.0, 1.0);
    } else if t > 1.0 {
        t = 1.0;
        s = ((b - c) / a).clamp(0.0, 1.0);
    }
    norm(std::array::from_fn(|k| w[k] + s * u[k] - t * v[k]))
}

/// The least distance between two facets, zero where an edge of one
/// passes through the other: otherwise the least of the distances
/// between their edges and of the heights of the vertices of each that
/// stand over the other.
fn gap(first: &Facet, second: &Facet) -> f64 {
    let mut least = f64::INFINITY;
    for (a, b) in [(first, second), (second, first)] {
        for i in 0..a.count {
            let (p, q) = (a.corners[i], a.corners[(i + 1) % a.count]);
            if let Some(height) = b.over(p) {
                least = least.min(height.abs());
            }
            let (start, end) = (
                dot(minus(p, b.centroid), b.normal),
                dot(minus(q, b.centroid), b.normal),
            );
            if start * end < 0.0 {
                let t = start / (start - end);
                let crossing: [f64; 3] = std::array::from_fn(|k| p[k] + t * (q[k] - p[k]));
                if b.over(crossing).is_some() {
                    return 0.0;
                }
            }
            for j in 0..b.count {
                let (from, to) = (b.corners[j], b.corners[(j + 1) % b.count]);
                least = least.min(segment_gap(p, q, from, to));
            }
        }
    }
    least
}

/// `∫₀ᵘ f(√(t² + p²)) dt` for `f(ρ) = R − a ln((R + a) / a)` with
/// `R = √(ρ² + a²)`, where `p` is `across` and `a` is `offset`, both
/// non-negative: the integral along a source edge of the function whose
/// Laplacian in the plane is `1 / R`. For `a = 0` it is `f(ρ) = ρ`.
fn line_primitive(u: f64, across: f64, offset: f64) -> f64 {
    let (p2, a2) = (across * across, offset * offset);
    let r = (u * u + p2 + a2).sqrt();
    let mut value = 0.5 * u * r;
    if p2 + a2 > 0.0 {
        // asinh(u / √(p² + a²)), safe for a large argument.
        let asinh = ((u.abs() + r) / (p2 + a2).sqrt()).ln().copysign(u);
        value += 0.5 * (p2 - a2) * asinh;
    }
    if offset > 0.0 {
        value += offset * u * (1.0 - ((r + offset) / offset).ln());
        if across > 0.0 {
            // atan(u / p) − atan(a u / (p R)) as one arctangent.
            let angle =
                (u * across * (u * u + p2) / ((r + offset) * (p2 * r + offset * u * u))).atan();
            value -= offset * across * angle;
        }
    }
    value
}

/// `∫ f` over `[x0, x1]` by `rule`.
fn gauss(f: &impl Fn(f64) -> f64, x0: f64, x1: f64, rule: &[(f64, f64)]) -> f64 {
    let width = x1 - x0;
    width
        * rule
            .iter()
            .map(|&(node, weight)| weight * f(x0 + width * node))
            .sum::<f64>()
}

/// `∫ f` over `[x0, x1]`, halving the interval until the two halves agree
/// with the whole, which is `whole`, within `tolerance`; `Err` when
/// `depth` halvings do not get there.
fn adaptive(
    f: &impl Fn(f64) -> f64,
    (x0, x1): (f64, f64),
    whole: f64,
    tolerance: f64,
    depth: u32,
    rule: &[(f64, f64)],
) -> Result<f64, ()> {
    let middle = 0.5 * (x0 + x1);
    let (left, right) = (gauss(f, x0, middle, rule), gauss(f, middle, x1, rule));
    if (left + right - whole).abs() <= tolerance {
        return Ok(left + right);
    }
    if depth == 0 {
        return Err(());
    }
    Ok(
        adaptive(f, (x0, middle), left, 0.5 * tolerance, depth - 1, rule)?
            + adaptive(f, (middle, x1), right, 0.5 * tolerance, depth - 1, rule)?,
    )
}

/// `∫∫ dS dS′ / |r − r′|` over two facets in parallel planes, in m³, as
/// the double integral of `f` round their outlines that the module
/// documentation derives: exact along each edge of `source`, adaptive
/// along each edge of `test`.
fn contour(
    test: &Facet,
    source: &Facet,
    distance: f64,
    rules: &Rules,
    control: &SolveControl,
) -> Result<f64, ()> {
    // The outline of `test` in the frame of `source`, and its height.
    let mut flat = [[0.0; 2]; 4];
    let mut height = 0.0;
    for (k, corner) in test.corners[..test.count].iter().enumerate() {
        let offset = minus(*corner, source.centroid);
        flat[k] = [dot(offset, source.axes[0]), dot(offset, source.axes[1])];
        height += dot(offset, source.normal);
    }
    let offset = (height / test.count as f64).abs();
    // Seen from the normal of `source`, `test` runs clockwise when the
    // normals oppose, which turns every one of its tangents round.
    let turn = dot(test.normal, source.normal).signum();
    let reach = test.radius + source.radius + distance;
    let mut total = 0.0;
    for i in 0..test.count {
        let (start, end) = (flat[i], flat[(i + 1) % test.count]);
        let (dx, dy) = (end[0] - start[0], end[1] - start[1]);
        let length = dx.hypot(dy);
        let (ex, ey) = (dx / length, dy / length);
        for j in 0..source.count {
            let (from, to) = (source.flat[j], source.flat[(j + 1) % source.count]);
            let [tx, ty] = source.tangent[j];
            let weight = ex * tx + ey * ty;
            if weight.abs() < 1e-14 {
                continue;
            }
            let integrand = |s: f64| {
                let (wx, wy) = (start[0] + s * ex - from[0], start[1] + s * ey - from[1]);
                let along = wx * tx + wy * ty;
                let across = (wx * ty - wy * tx).abs();
                line_primitive(source.length[j] - along, across, offset)
                    - line_primitive(-along, across, offset)
            };
            // The integrand is smooth but where the test edge passes the
            // ends of the source edge or crosses its line: cut there.
            let turning = ex * ty - ey * tx;
            let mut cuts = [
                0.0,
                length,
                (from[0] - start[0]) * ex + (from[1] - start[1]) * ey,
                (to[0] - start[0]) * ex + (to[1] - start[1]) * ey,
                if turning.abs() > 1e-12 {
                    ((from[0] - start[0]) * ty - (from[1] - start[1]) * tx) / turning
                } else {
                    0.0
                },
            ];
            for cut in &mut cuts {
                *cut = cut.clamp(0.0, length);
            }
            cuts.sort_by(f64::total_cmp);
            let tolerance = control.integral_tolerance * source.length[j] * reach;
            let mut edge = 0.0;
            for pair in cuts.windows(2) {
                let (x0, x1) = (pair[0], pair[1]);
                if x1 - x0 <= 1e-12 * length {
                    continue;
                }
                edge += adaptive(
                    &integrand,
                    (x0, x1),
                    gauss(&integrand, x0, x1, &rules.line),
                    tolerance * (x1 - x0),
                    control.max_bisections,
                    &rules.line,
                )?;
            }
            total -= turn * weight * edge;
        }
    }
    Ok(total)
}

/// Whether [`pair_integral`] integrates over `first` of two facets: the
/// smaller in area, and of two equal ones the first by centroid.
fn leads(first: &Facet, second: &Facet) -> bool {
    first
        .area
        .total_cmp(&second.area)
        .then_with(|| {
            (0..3)
                .map(|axis| first.centroid[axis].total_cmp(&second.centroid[axis]))
                .find(|order| order.is_ne())
                .unwrap_or(Ordering::Equal)
        })
        .is_le()
}

/// The Gauss-Legendre rule for the axes of a facet whose centroid lies
/// `separation` sums of radii from that of the source, beyond [`NEAR`];
/// `None` where the pair is far enough apart for the centroid alone.
fn rule_apart(separation: f64, rules: &Rules) -> Option<&[(f64, f64)]> {
    if separation <= 2.0 {
        Some(&rules.far[2])
    } else if separation <= 3.5 {
        Some(&rules.far[1])
    } else if separation <= 30.0 {
        Some(&rules.far[0])
    } else {
        None
    }
}

/// The Galerkin integral `∫∫ dS dS′ / |r − r′|` over two facets, in m³.
/// Near facets in parallel planes, a facet and itself among them, go
/// through [`contour`]. Every other pair integrates the closed-form
/// potential of one facet over the other, by a tensor rule whose order
/// the separation picks, and furthest apart as that potential at the
/// centroid times the area, which no order of the vertices changes. The
/// facet integrated over is the one that [`leads`], so the value does
/// not depend on the order of the arguments. `Err` when an adaptive edge
/// integral does not converge.
fn pair_integral(
    first: &Facet,
    second: &Facet,
    rules: &Rules,
    control: &SolveControl,
) -> Result<f64, ()> {
    let (test, source) = if leads(first, second) {
        (first, second)
    } else {
        (second, first)
    };
    let distance = norm(minus(test.centroid, source.centroid));
    let separation = distance / (test.radius + source.radius);
    if separation <= NEAR {
        if dot(test.normal, source.normal).abs() >= 1.0 - PARALLEL {
            return contour(test, source, distance, rules, control);
        }
        return Ok(test.integrate(&rules.near, |r| source.potential(r)));
    }
    Ok(match rule_apart(separation, rules) {
        Some(rule) => test.integrate(rule, |r| source.potential(r)),
        None => test.area * source.potential(test.centroid),
    })
}

/// [`pair_integral`] of two facets less that of the first and the mirror
/// image of the second in the plane at height `ground`, in m³: the entry
/// of the potential matrix over a grounded plane. `first` and `second`
/// are each a facet and its image.
///
/// The two integrals of a pair apart can agree to many digits, so their
/// difference is not left to two rules that err apart. Near pairs take
/// both integrals at full accuracy. Pairs apart integrate the difference
/// of the two closed-form potentials by one rule at one set of nodes,
/// which the separation of the facets themselves picks. Pairs furthest
/// apart, where the closed forms round away what is left, integrate
/// `1/R − 1/R′ = 4 h h′ / (R R′ (R + R′))` over both facets by the
/// two-node rule, with `h` and `h′` the heights of the two points over
/// the plane and `R′² = R² + 4 h h′`: no term of it cancels.
fn grounded_integral(
    first: (&Facet, &Facet),
    second: (&Facet, &Facet),
    ground: f64,
    rules: &Rules,
    control: &SolveControl,
) -> Result<f64, ()> {
    let (test, source, image) = if leads(first.0, second.0) {
        (first.0, second.0, second.1)
    } else {
        (second.0, first.0, first.1)
    };
    let distance = norm(minus(test.centroid, source.centroid));
    let separation = distance / (test.radius + source.radius);
    if separation <= NEAR {
        return Ok(pair_integral(first.0, second.0, rules, control)?
            - pair_integral(first.0, second.1, rules, control)?);
    }
    Ok(match rule_apart(separation, rules) {
        Some(rule) => test.integrate(rule, |r| source.potential(r) - image.potential(r)),
        None => {
            let rule = &rules.far[0];
            test.integrate(rule, |r| {
                source.integrate(rule, |q| {
                    let heights = 4.0 * (r[2] - ground) * (q[2] - ground);
                    let direct = norm(minus(r, q));
                    let mirrored = (direct * direct + heights).sqrt();
                    heights / (direct * mirrored * (direct + mirrored))
                })
            })
        }
    })
}

/// Factors the symmetric matrix whose upper triangle `matrix` holds, row
/// by row with `n` entries a row, as `L Lᵀ`. `L` is written below the
/// diagonal and its diagonal is returned; the upper triangle, diagonal
/// included, is left as it was. `Err` names the first row whose pivot is
/// not above [`PIVOT_FLOOR`] of its diagonal entry.
fn factor(matrix: &mut [f64], n: usize) -> Result<Vec<f64>, usize> {
    let mut diagonal = vec![0.0; n];
    for i in 0..n {
        let (above, rest) = matrix.split_at_mut(i * n);
        let row = &mut rest[..n];
        for j in 0..i {
            let other = &above[j * n..j * n + j];
            let sum: f64 = row[..j].iter().zip(other).map(|(a, b)| a * b).sum();
            row[j] = (above[j * n + i] - sum) / diagonal[j];
        }
        let sum: f64 = row[..i].iter().map(|a| a * a).sum();
        let pivot = row[i] - sum;
        if pivot.is_nan() || pivot <= PIVOT_FLOOR * row[i] {
            return Err(i);
        }
        diagonal[i] = pivot.sqrt();
    }
    Ok(diagonal)
}

/// Solves `L Lᵀ x = rhs` with the factor [`factor`] left in `matrix`.
fn substitute(matrix: &[f64], diagonal: &[f64], n: usize, rhs: &[f64]) -> Vec<f64> {
    let mut x = rhs.to_vec();
    for i in 0..n {
        let sum: f64 = matrix[i * n..i * n + i]
            .iter()
            .zip(&x[..i])
            .map(|(l, y)| l * y)
            .sum();
        x[i] = (x[i] - sum) / diagonal[i];
    }
    for i in (0..n).rev() {
        x[i] /= diagonal[i];
        let value = x[i];
        for (y, l) in x[..i].iter_mut().zip(&matrix[i * n..i * n + i]) {
            *y -= l * value;
        }
    }
    x
}

/// Factors the symmetric matrix of either scalar a potential matrix
/// takes, whose upper triangle `matrix` holds, row by row with `n`
/// entries a row, as `L D Lᵀ` with `L` unit lower triangular and no
/// conjugation anywhere. `L` is written below the diagonal and `D` is
/// returned; the upper triangle, diagonal included, is left as it was.
/// `Err` names the first row whose pivot is not a finite number or has a
/// real part at or below [`PIVOT_FLOOR`] of that of its diagonal entry.
fn factor_ldl<T: stratified::Scalar>(matrix: &mut [T], n: usize) -> Result<Vec<T>, usize> {
    let mut diagonal = vec![T::ZERO; n];
    for i in 0..n {
        let (above, rest) = matrix.split_at_mut(i * n);
        let row = &mut rest[..n];
        // First `l_ij d_j`, which the rows above need no division for.
        for j in 0..i {
            let other = &above[j * n..j * n + j];
            let sum = row[..j]
                .iter()
                .zip(other)
                .fold(T::ZERO, |sum, (&a, &b)| sum + a * b);
            row[j] = above[j * n + i] - sum;
        }
        let mut pivot = row[i];
        for j in 0..i {
            let scaled = row[j] / diagonal[j];
            pivot = pivot - row[j] * scaled;
            row[j] = scaled;
        }
        if !pivot.modulus().is_finite() || pivot.real() <= PIVOT_FLOOR * row[i].real() {
            return Err(i);
        }
        diagonal[i] = pivot;
    }
    Ok(diagonal)
}

/// Solves `L D Lᵀ x = rhs` with the factor [`factor_ldl`] left in `matrix`.
fn substitute_ldl<T: stratified::Scalar>(
    matrix: &[T],
    diagonal: &[T],
    n: usize,
    rhs: &[T],
) -> Vec<T> {
    let mut x = rhs.to_vec();
    for i in 0..n {
        let sum = matrix[i * n..i * n + i]
            .iter()
            .zip(&x[..i])
            .fold(T::ZERO, |sum, (&l, &y)| sum + l * y);
        x[i] = x[i] - sum;
    }
    for (value, &pivot) in x.iter_mut().zip(diagonal) {
        *value = *value / pivot;
    }
    for i in (0..n).rev() {
        let value = x[i];
        for (y, &l) in x[..i].iter_mut().zip(&matrix[i * n..i * n + i]) {
            *y = *y - l * value;
        }
    }
    x
}

/// One excitation solved for its densities, as the floating conductors'
/// columns are.
type Densities<T> = Result<Vec<T>, SolveError>;

/// The floating conductors of a mesh as a solve eliminates them: the
/// panels of each, in order of conductor, and the conductors.
fn floating_groups(panels: &PanelMesh) -> (Vec<Vec<usize>>, Vec<usize>) {
    let conductors: Vec<usize> = panels.floating.iter().copied().collect();
    let mut groups = vec![Vec::new(); conductors.len()];
    for (p, panel) in panels.panels.iter().enumerate() {
        if let Ok(k) = conductors.binary_search(&panel.conductor) {
            groups[k].push(p);
        }
    }
    (groups, conductors)
}

/// The floating conductors of a solve over one factorisation of the
/// potential matrix, [eliminated](self#floating-conductors) from each
/// excitation by [`Self::constrain`].
struct Eliminated<T> {
    /// The panels of each floating conductor, as positions in the solve.
    groups: Vec<Vec<usize>>,
    /// The densities `x_f` of each floating conductor alone at one volt.
    columns: Vec<Vec<T>>,
    /// The upper triangle of `M` with the `L` of its `L D Lᵀ` factor
    /// below it, and `D`.
    factor: (Vec<T>, Vec<T>),
    /// The charge of a unit density on a unit area.
    scale: f64,
}

impl<T: stratified::Scalar> Eliminated<T> {
    /// Solves the column of each floating conductor with `solve`, which
    /// takes the right-hand side of an excitation and the conductor an
    /// error of it names, and factors their matrix `M`. `areas` are the
    /// panel areas of the solve and `scale` the charge of a unit density
    /// on a unit area.
    fn new(
        groups: Vec<Vec<usize>>,
        conductors: Vec<usize>,
        areas: &[f64],
        scale: f64,
        solve: &mut impl FnMut(Vec<T>, usize) -> Densities<T>,
    ) -> Result<Self, SolveError> {
        let count = groups.len();
        let mut columns = Vec::with_capacity(count);
        for (panels, &conductor) in groups.iter().zip(&conductors) {
            let mut rhs = vec![T::ZERO; areas.len()];
            for &p in panels {
                rhs[p] = T::ONE * areas[p];
            }
            columns.push(solve(rhs, conductor)?);
        }
        // Entry (i, j) is the charge on floating conductor `i` per volt
        // on `j`, the sum over the panels of `i` of the column of `j`.
        let mut matrix = vec![T::ZERO; count * count];
        for (i, panels) in groups.iter().enumerate() {
            for j in i..count {
                let sum = panels
                    .iter()
                    .map(|&p| columns[j][p] * areas[p])
                    .fold(T::ZERO, |sum, value| sum + value);
                matrix[i * count + j] = sum * scale;
            }
        }
        let singular = |conductor| SolveError::FloatingSingular { conductor };
        let factor = factor_ldl(&mut matrix, count).map_err(|row| singular(conductors[row]))?;
        Ok(Self {
            groups,
            columns,
            factor: (matrix, factor),
            scale,
        })
    }

    /// The charge of the densities `x` on the panels of `panels`.
    fn charge(&self, panels: &[usize], x: &[T], facets: &[Facet]) -> T {
        panels
            .iter()
            .map(|&p| x[p] * facets[p].area)
            .fold(T::ZERO, |sum, value| sum + value)
            * self.scale
    }

    /// The largest net charge `x` leaves on a floating conductor, as a
    /// fraction of its charge on the excited panels, those `rhs` holds off
    /// zero volts. A charge that is not a number is the largest.
    fn imbalance(&self, x: &[T], rhs: &[T], facets: &[Facet]) -> f64 {
        let excited: Vec<usize> = (0..rhs.len())
            .filter(|&p| rhs[p].modulus() != 0.0)
            .collect();
        let own = self.charge(&excited, x, facets).modulus();
        let mut worst = 0.0_f64;
        for panels in &self.groups {
            let left = self.charge(panels, x, facets).modulus();
            if left == 0.0 {
                continue;
            }
            let fraction = left / own;
            if fraction.is_nan() {
                return fraction;
            }
            worst = worst.max(fraction);
        }
        worst
    }

    /// Takes the net charge off each floating conductor of the densities
    /// `x`, by the potentials `φ = M⁻¹ q` times their columns, and adds
    /// those potentials to `rhs` on the panels of each, so that `rhs`
    /// stays the right-hand side `x` answers to.
    fn constrain(&self, x: &mut [T], rhs: &mut [T], facets: &[Facet]) {
        let count = self.groups.len();
        let charges: Vec<T> = self
            .groups
            .iter()
            .map(|panels| self.charge(panels, x, facets))
            .collect();
        let phi = substitute_ldl(&self.factor.0, &self.factor.1, count, &charges);
        for ((&phi, column), panels) in phi.iter().zip(&self.columns).zip(&self.groups) {
            for (x, &value) in x.iter_mut().zip(column) {
                *x = *x - phi * value;
            }
            for &p in panels {
                rhs[p] = rhs[p] - phi * facets[p].area;
            }
        }
    }
}

/// `rhs − A x` for the symmetric `A` in the upper triangle of `matrix`,
/// on either scalar a potential matrix takes.
fn residual<T: stratified::Scalar>(matrix: &[T], n: usize, x: &[T], rhs: &[T]) -> Vec<T> {
    let mut r = rhs.to_vec();
    for i in 0..n {
        let row = &matrix[i * n + i..(i + 1) * n];
        let mut sum = row[0] * x[i];
        for (offset, &a) in row.iter().enumerate().skip(1) {
            sum = sum + a * x[i + offset];
            r[i + offset] = r[i + offset] - a * x[i];
        }
        r[i] = r[i] - sum;
    }
    r
}

/// Solves one excitation `A x = rhs` of the symmetric matrix in the upper
/// triangle of `matrix`, of `rhs.len()` rows, by the triangular
/// substitution `substitute` of its factor, then refines the result:
/// the largest residual among `facets` per unit of panel area must be
/// within [`SolveControl::potential_tolerance`] of zero, a residual that
/// is not a number being the largest whatever the others are. While it
/// is not, the residual is solved for and added, up to
/// [`SolveControl::max_refinements`] times; then the excitation of
/// conductor `excited` is a [`SolveError::NotConverged`] that carries the
/// error left.
///
/// With `eliminated` conductors the result is that of the constrained
/// system: the charge is taken off them from every iterate, and the
/// residual is taken against `rhs` with the potential each has taken. The
/// subtraction that eliminates can lose the digits either condition asks
/// for, so both are checked on its result: the potentials as above, and
/// the net charge left on each floating conductor, which must be within
/// the same tolerance as a fraction of the charge on the excited panels.
fn refined<T: stratified::Scalar>(
    matrix: &[T],
    facets: &[Facet],
    rhs: &[T],
    control: &SolveControl,
    excited: usize,
    eliminated: Option<&Eliminated<T>>,
    substitute: impl Fn(&[T]) -> Vec<T>,
) -> Result<Vec<T>, SolveError> {
    let n = rhs.len();
    let mut x = substitute(rhs);
    let mut target = rhs.to_vec();
    let mut refinements = 0;
    loop {
        if let Some(eliminated) = eliminated {
            eliminated.constrain(&mut x, &mut target, facets);
        }
        let left = residual(matrix, n, &x, &target);
        let mut worst = 0.0_f64;
        for (error, facet) in left.iter().zip(facets) {
            let error = error.modulus() / facet.area;
            if error.is_nan() {
                worst = error;
                break;
            }
            worst = worst.max(error);
        }
        if let Some(eliminated) = eliminated {
            let imbalance = eliminated.imbalance(&x, rhs, facets);
            if imbalance.is_nan() || imbalance > worst {
                worst = imbalance;
            }
        }
        if worst <= control.potential_tolerance {
            return Ok(x);
        }
        if refinements == control.max_refinements {
            return Err(SolveError::NotConverged {
                conductor: excited,
                residual: worst,
            });
        }
        refinements += 1;
        let correction = substitute(&left);
        for (x, &dx) in x.iter_mut().zip(&correction) {
            *x = *x + dx;
        }
    }
}

/// Solves the Maxwell capacitance matrix of the conductors of `panels` in
/// the homogeneous `medium`.
///
/// Each conductor in turn is held at one volt with every other at zero,
/// the panel charges that do so are solved, and the charges are summed
/// conductor by conductor into one column of the matrix, in the order of
/// [`PanelMesh::conductors`]. A conductor of [`PanelMesh::floating`] is
/// not held: it carries no net charge and has no row or column, and the
/// result is over the other conductors, as
/// [Floating conductors](self#floating-conductors) says. The solve reads
/// the vertices and the conductor of each panel; it derives area, normal
/// and centroid from the vertices. A mesh of no conductor, or of floating
/// conductors alone, solves to an empty matrix.
///
/// # Errors
///
/// A medium, a setting or a panel that is not valid, a conductor without
/// a panel, a floating conductor beyond the list of conductors, a panel
/// on or below the ground plane, panels of two conductors that touch, a
/// mesh above the size of a dense solve, an edge integral or an
/// excitation that does not converge, a singular potential matrix, a
/// matrix of floating conductors that does not factor, and a mesh too
/// coarse for every coupling and every capacitance to the reference to
/// come out non-negative are each a [`SolveError`]; nothing is returned
/// for a mesh that was not solved.
pub fn solve(
    panels: &PanelMesh,
    medium: &Medium,
    control: &SolveControl,
) -> Result<Maxwell, SolveError> {
    if !(medium.epsilon_r.is_finite() && medium.epsilon_r > 0.0) {
        return Err(SolveError::InvalidPermittivity(medium.epsilon_r));
    }
    let ground = match medium.boundary {
        Boundary::Open => None,
        Boundary::GroundPlane { z_um } if z_um.is_finite() => Some(z_um * MICROMETRE),
        Boundary::GroundPlane { z_um } => return Err(SolveError::InvalidGroundPlane(z_um)),
    };
    solve_with(panels, control, ground, medium.epsilon_r, None)
}

/// The checks every solve makes before it integrates: the settings, the
/// size of the mesh against `limit`, each panel, each conductor, the
/// reference and contact between conductors. Returns the facets of the
/// panels and, over the ground plane of a homogeneous dielectric, their
/// mirror images.
fn validated(
    panels: &PanelMesh,
    control: &SolveControl,
    ground: Option<f64>,
    layered: Option<&StratifiedMedium>,
    limit: usize,
) -> Result<(Vec<Facet>, Vec<Facet>), SolveError> {
    let positive = |x: f64| x.is_finite() && x > 0.0;
    if !(positive(control.integral_tolerance) && positive(control.potential_tolerance)) {
        return Err(SolveError::InvalidControl);
    }
    let count = panels.panels.len();
    if count > limit {
        return Err(SolveError::TooManyPanels {
            panels: count,
            limit,
        });
    }
    let conductors = panels.conductors.len();
    if let Some(&conductor) = panels.floating.range(conductors..).next() {
        return Err(SolveError::UnknownFloating { conductor });
    }
    let mut facets = Vec::with_capacity(count);
    let mut images = Vec::new();
    let mut occupied = vec![false; conductors];
    for (index, panel) in panels.panels.iter().enumerate() {
        if panel.conductor >= conductors {
            return Err(SolveError::UnknownConductor {
                panel: index,
                conductor: panel.conductor,
            });
        }
        occupied[panel.conductor] = true;
        let invalid = SolveError::InvalidPanel { panel: index };
        facets.push(Facet::new(&panel.vertices).ok_or(invalid.clone())?);
        if let Some(medium) = layered {
            medium.validate_panel(index, &panel.vertices)?;
        }
        if let Some(z) = ground {
            if panel.vertices.iter().any(|vertex| vertex[2] <= z) {
                return Err(SolveError::PanelNotAboveGround { panel: index });
            }
            if layered.is_some() {
                continue;
            }
            let mirrored: Vec<[f64; 3]> = panel
                .vertices
                .iter()
                .map(|&[x, y, height]| [x, y, 2.0 * z - height])
                .collect();
            images.push(Facet::new(&mirrored).ok_or(invalid)?);
        }
    }
    if let Some(conductor) = occupied.iter().position(|&has_panel| !has_panel) {
        return Err(SolveError::EmptyConductor { conductor });
    }
    // Panels of two conductors that touch short them: no excitation
    // holds one at a volt and the other at zero.
    for first in 0..count {
        for second in first + 1..count {
            if panels.panels[first].conductor == panels.panels[second].conductor {
                continue;
            }
            let (a, b) = (&facets[first], &facets[second]);
            let reach = a.radius + b.radius;
            if norm(minus(a.centroid, b.centroid)) <= reach * (1.0 + CONTACT)
                && gap(a, b) <= CONTACT * reach
            {
                return Err(SolveError::ConductorsTouch { first, second });
            }
        }
    }
    Ok((facets, images))
}

/// The potential matrix of `facets`, factored: the upper triangle and the
/// diagonal of the matrix, its `L` below and the diagonal of `L`, as
/// [`factor`] leaves them. The entries are the symmetric Galerkin integrals
/// for the chosen dielectric and reference: `kernel` over dielectric slabs,
/// and otherwise the homogeneous kernel, less that of the `images` over a
/// ground plane at `ground`.
fn assembled(
    facets: &[Facet],
    images: &[Facet],
    ground: Option<f64>,
    kernel: &mut Option<stratified::Kernel<'_, f64>>,
    rules: &Rules,
    control: &SolveControl,
) -> Result<(Vec<f64>, Vec<f64>), SolveError> {
    let count = facets.len();
    let mut matrix = vec![0.0; count * count];
    for first in 0..count {
        for second in first..count {
            let not_converged = |()| SolveError::IntegralNotConverged { first, second };
            let value = match (&mut *kernel, ground) {
                (Some(kernel), _) => {
                    kernel.integral(&facets[first], &facets[second], rules, control)
                }
                (None, None) => pair_integral(&facets[first], &facets[second], rules, control),
                (None, Some(z)) => grounded_integral(
                    (&facets[first], &images[first]),
                    (&facets[second], &images[second]),
                    z,
                    rules,
                    control,
                ),
            };
            let value = value.map_err(not_converged)?;
            if kernel.is_some() && !(value.is_finite() && value > 0.0) {
                return Err(not_converged(()));
            }
            matrix[first * count + second] = value;
        }
    }
    let diagonal = factor(&mut matrix, count).map_err(|panel| SolveError::Singular { panel })?;
    Ok((matrix, diagonal))
}

fn solve_with(
    panels: &PanelMesh,
    control: &SolveControl,
    ground: Option<f64>,
    epsilon_scale: f64,
    layered: Option<&StratifiedMedium>,
) -> Result<Maxwell, SolveError> {
    let (facets, images) = validated(panels, control, ground, layered, MAX_SOLVE_PANELS)?;
    let count = panels.panels.len();
    let conductors = panels.conductors.len();

    let rules = Rules::new();
    let mut kernel = layered.map(|medium| stratified::Kernel::lossless(medium, &facets));
    let (matrix, diagonal) = assembled(&facets, &images, ground, &mut kernel, &rules, control)?;

    let scale = 4.0 * PI * EPSILON_0 * epsilon_scale;
    let areas: Vec<f64> = facets.iter().map(|facet| facet.area).collect();
    let mut solve = |rhs: Vec<f64>, excited: usize| -> Result<Vec<f64>, SolveError> {
        refined(&matrix, &facets, &rhs, control, excited, None, |rhs| {
            substitute(&matrix, &diagonal, count, rhs)
        })
    };
    // The floating conductors are eliminated from every excitation, their
    // columns solved once against this factorisation.
    let eliminated = if panels.floating.is_empty() {
        None
    } else {
        let (groups, conductors) = floating_groups(panels);
        Some(Eliminated::new(
            groups, conductors, &areas, scale, &mut solve,
        )?)
    };
    let rows = panels.rows();
    let held: Vec<usize> = (0..conductors).filter(|&c| rows[c].is_some()).collect();
    let mut columns = Vec::with_capacity(held.len());
    let mut charges = Vec::with_capacity(held.len());
    for &excited in &held {
        // Row `i` of the system is the potential of panel `i` times its
        // area; the unknown is the charge density over `4π ε`.
        let rhs: Vec<f64> = panels
            .panels
            .iter()
            .zip(&facets)
            .map(|(panel, facet)| {
                if panel.conductor == excited {
                    facet.area
                } else {
                    0.0
                }
            })
            .collect();
        let density = refined(
            &matrix,
            &facets,
            &rhs,
            control,
            excited,
            eliminated.as_ref(),
            |rhs| substitute(&matrix, &diagonal, count, rhs),
        )?;
        let column: Vec<f64> = density
            .iter()
            .zip(&facets)
            .map(|(x, facet)| scale * x * facet.area)
            .collect();
        let mut sums = vec![0.0; conductors];
        for (panel, charge) in panels.panels.iter().zip(&column) {
            sums[panel.conductor] += charge;
        }
        columns.push(sums);
        charges.push(column);
    }
    let ports = held.len();
    let matrix: Vec<Vec<f64>> = (0..ports)
        .map(|i| columns.iter().map(|column| column[held[i]]).collect())
        .collect();
    // The exact matrix has no positive entry off its diagonal and no
    // negative row sum. Constant charge on panels too coarse for the
    // field between close conductors can break either.
    let floor = BRANCH_FLOOR * (0..ports).map(|i| matrix[i][i]).fold(0.0, f64::max);
    for (row, row_entries) in matrix.iter().enumerate() {
        let value: f64 = row_entries.iter().sum();
        if value < -floor {
            return Err(SolveError::Underresolved {
                row,
                column: row,
                value,
            });
        }
        for (column, other_row) in matrix.iter().enumerate().skip(row + 1) {
            let value = 0.5 * (row_entries[column] + other_row[row]);
            if value > floor {
                return Err(SolveError::Underresolved { row, column, value });
            }
        }
    }
    let conductors = held.iter().map(|&c| panels.conductors[c].clone()).collect();
    Ok(Maxwell::of_mesh(panels, conductors, matrix, charges))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    const STACKUP: &str = r#"
dielectrics = []
vias = []

[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 0.5
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0
"#;

    /// A `w` by `h` µm rectangle with its lower left corner at `x`, `y`
    /// µm, cut on 1 µm cells: `w · h` panels per face and `2(w + h)` walls
    /// of one row, the 0.3 µm thickness of M1.
    fn plate(x: i64, y: i64, w: i64, h: i64, conductor: &str) -> Shape {
        let (x0, y0) = (x * 1000, y * 1000);
        let (x1, y1) = ((x + w) * 1000, (y + h) * 1000);
        Shape {
            layer: "M1".to_owned(),
            conductor: conductor.to_owned(),
            outline: vec![
                Point::new(x0, y0),
                Point::new(x1, y0),
                Point::new(x1, y1),
                Point::new(x0, y1),
            ],
            holes: Vec::new(),
        }
    }

    /// The mesh of the shapes on 1 µm cells under a limit of `max_panels`.
    fn within(
        shapes: Vec<Shape>,
        surface: SurfaceConvention,
        max_panels: usize,
    ) -> Result<PanelMesh, Error> {
        within_graded(shapes, surface, 0, max_panels)
    }

    /// [`within`] with the cells next to every edge graded `grading`
    /// times.
    fn within_graded(
        shapes: Vec<Shape>,
        surface: SurfaceConvention,
        grading: u32,
        max_panels: usize,
    ) -> Result<PanelMesh, Error> {
        let stackup = Stackup::from_toml(STACKUP).unwrap();
        let geometry = Geometry {
            stackup: &stackup,
            dbu_um: 0.001,
            surface,
            floating: BTreeSet::new(),
            shapes,
        };
        mesh_within(
            &geometry,
            &MeshControl {
                max_edge_um: 1.0,
                edge_grading: grading,
            },
            max_panels,
        )
    }

    fn count(mesh: &PanelMesh, surface: Surface) -> usize {
        mesh.panels.iter().filter(|p| p.surface == surface).count()
    }

    #[test]
    fn the_limit_applies_to_the_whole_mesh() {
        // The 4 by 2 and the 2 by 1 µm sheets bound 8 and 2 panels: each
        // fits a limit of 9, together they cross it with 10.
        let (a, b) = (plate(0, 0, 4, 2, "a"), plate(10, 0, 2, 1, "b"));
        assert_eq!(
            within(vec![a.clone(), b.clone()], SurfaceConvention::ThinSheet, 9),
            Err(Error::MeshTooLarge(10))
        );

        // A bound equal to the limit is allowed, and the shapes keep their
        // order: 8 sheets of `a`, then 2 of `b`.
        let mesh = within(vec![a.clone(), b.clone()], SurfaceConvention::ThinSheet, 10).unwrap();
        assert_eq!(mesh.conductors, ["a", "b"]);
        let conductors: Vec<usize> = mesh.panels.iter().map(|p| p.conductor).collect();
        assert_eq!(conductors, [0, 0, 0, 0, 0, 0, 0, 0, 1, 1]);

        // A third sheet of one panel crosses the limit of 10.
        let c = plate(20, 0, 1, 1, "c");
        assert_eq!(
            within(vec![a, b, c], SurfaceConvention::ThinSheet, 10),
            Err(Error::MeshTooLarge(11))
        );
    }

    #[test]
    fn a_shape_over_the_limit_on_its_own_is_refused() {
        // 8 sheets over a limit of 7, and 28 panels of a finite thickness
        // over 27.
        for (surface, bound, limit) in [
            (SurfaceConvention::ThinSheet, 8, 7),
            (SurfaceConvention::FiniteThickness, 28, 27),
        ] {
            assert_eq!(
                within(vec![plate(0, 0, 4, 2, "a")], surface, limit),
                Err(Error::MeshTooLarge(bound))
            );
        }
        // Refused before any panel is cut: a 1 µm sheet the limit admits
        // in front of it changes the reported bound, not the refusal.
        let (a, b) = (plate(0, 0, 1, 1, "a"), plate(10, 0, 4, 2, "b"));
        assert_eq!(
            within(vec![a, b], SurfaceConvention::ThinSheet, 7),
            Err(Error::MeshTooLarge(9))
        );
    }

    #[test]
    fn a_thin_sheet_counts_one_face() {
        // The 8 sheets fit a limit of 8; with the 12 walls a finite
        // thickness would add they would not.
        let mesh = within(
            vec![plate(0, 0, 4, 2, "a")],
            SurfaceConvention::ThinSheet,
            8,
        )
        .unwrap();
        assert_eq!(count(&mesh, Surface::Midplane), 8);
        assert_eq!(count(&mesh, Surface::Sidewall), 0);
        assert_eq!(count(&mesh, Surface::Top), 0);
        assert_eq!(count(&mesh, Surface::Bottom), 0);
    }

    #[test]
    fn a_finite_thickness_counts_two_faces_and_the_walls() {
        // Two faces of 8 fit a limit of 16; the 12 walls cross it.
        let a = || plate(0, 0, 4, 2, "a");
        assert_eq!(
            within(vec![a()], SurfaceConvention::FiniteThickness, 16),
            Err(Error::MeshTooLarge(28))
        );
        // One face with the walls would be 20; two are 28.
        assert_eq!(
            within(vec![a()], SurfaceConvention::FiniteThickness, 27),
            Err(Error::MeshTooLarge(28))
        );
        let mesh = within(vec![a()], SurfaceConvention::FiniteThickness, 28).unwrap();
        assert_eq!(count(&mesh, Surface::Top), 8);
        assert_eq!(count(&mesh, Surface::Bottom), 8);
        assert_eq!(count(&mesh, Surface::Sidewall), 12);

        // The 2 by 1 µm plate adds 10: 2 by 2 on each face and 6 walls.
        let b = plate(10, 0, 2, 1, "b");
        let mesh = within(vec![a(), b.clone()], SurfaceConvention::FiniteThickness, 38).unwrap();
        assert_eq!(mesh.conductors, ["a", "b"]);
        assert_eq!(mesh.panels.len(), 38);
        assert_eq!(
            within(vec![a(), b], SurfaceConvention::FiniteThickness, 37),
            Err(Error::MeshTooLarge(38))
        );
    }

    #[test]
    fn the_limit_counts_the_graded_cells() {
        // The 4 by 2 µm sheet on 1 µm cells graded once: four columns and
        // two rows gain a halved cell at each end, 6 by 4 = 24 sheets
        // where the even mesh has 8.
        let sheet = || vec![plate(0, 0, 4, 2, "a")];
        assert_eq!(
            within_graded(sheet(), SurfaceConvention::ThinSheet, 1, 23),
            Err(Error::MeshTooLarge(24))
        );
        let mesh = within_graded(sheet(), SurfaceConvention::ThinSheet, 1, 24).unwrap();
        assert_eq!(count(&mesh, Surface::Midplane), 24);

        // Finite thickness: two such faces, and walls graded along their
        // edges and in height: the 4 µm edges into 6 panels, the 2 µm
        // edges into 4, each in two rows, so 40 walls.
        assert_eq!(
            within_graded(sheet(), SurfaceConvention::FiniteThickness, 1, 87),
            Err(Error::MeshTooLarge(88))
        );
        let mesh = within_graded(sheet(), SurfaceConvention::FiniteThickness, 1, 88).unwrap();
        assert_eq!(count(&mesh, Surface::Sidewall), 40);
        assert_eq!(mesh.panels.len(), 88);

        // A 1 µm sheet graded as deep as `u32` allows: a halving `f64`
        // cannot tell from the cut before it adds nothing, so the count
        // saturates. From the low end 1074 cuts survive, down to the
        // smallest subnormal, from the high end 53, before `1 − 2⁻ʲ`
        // rounds to 1, and the one in the middle is made once: 1127 cells
        // on an axis, and the bound is their product, not an overflow.
        let one = || vec![plate(0, 0, 1, 1, "a")];
        assert_eq!(
            within_graded(one(), SurfaceConvention::ThinSheet, u32::MAX, 100),
            Err(Error::MeshTooLarge(1127 * 1127))
        );
        // Within the limit, the same grading is cut, and the first row
        // off the bottom edge has no height left: refused as too small
        // for the arithmetic, never a panel of no area.
        assert_eq!(
            within_graded(one(), SurfaceConvention::ThinSheet, u32::MAX, 1127 * 1127),
            Err(Error::GeometryOverflow { shape: 0 })
        );
    }

    #[test]
    fn graded_cuts_nest_and_never_repeat() {
        for cells in [1, 2, 3, 5, 8] {
            for (low, high) in [(true, true), (true, false), (false, true), (false, false)] {
                let mut previous = Vec::new();
                for levels in 0..=12 {
                    let cuts = graded(cells, levels, low, high);
                    assert!(cuts.windows(2).all(|pair| pair[0] < pair[1]), "{cuts:?}");
                    assert_eq!(cuts.len() - 1, graded_parts(cells, levels, low, high));
                    assert_eq!(
                        (cuts.first(), cuts.last()),
                        (Some(&0.0), Some(&(cells as f64)))
                    );
                    // Each level keeps every cut of the one before.
                    assert!(
                        previous.iter().all(|&t| cuts.contains(&t)),
                        "{previous:?} in {cuts:?}"
                    );
                    previous = cuts;
                }
            }
        }
        // One cell graded from both ends is cut in the middle once.
        assert_eq!(graded(1, 1, true, true), [0.0, 0.5, 1.0]);
        assert_eq!(graded(1, 2, true, true), [0.0, 0.25, 0.5, 0.75, 1.0]);
        assert_eq!(
            graded(2, 2, true, true),
            [0.0, 0.25, 0.5, 1.0, 1.5, 1.75, 2.0]
        );
        assert_eq!(graded(2, 2, true, false), [0.0, 0.25, 0.5, 1.0, 2.0]);
        assert_eq!(graded(3, 1, false, false), [0.0, 1.0, 2.0, 3.0]);
        // The grading of a level too deep for `f64` ends in a cut it can
        // still tell apart, and stops there.
        for levels in [1000u32, u32::MAX] {
            let cuts = graded(1, levels, true, true);
            assert!(cuts.len() < 2200, "{}", cuts.len());
            assert!(cuts.windows(2).all(|pair| pair[0] < pair[1]));
        }
    }

    fn facet(vertices: &[[f64; 3]]) -> Facet {
        Facet::new(vertices).unwrap()
    }

    /// An `a` by `b` rectangle at height `z` with its lower left corner at
    /// `x`, `y`.
    fn rectangle(x: f64, y: f64, z: f64, a: f64, b: f64) -> Facet {
        facet(&[[x, y, z], [x + a, y, z], [x + a, y + b, z], [x, y + b, z]])
    }

    fn pair(first: &Facet, second: &Facet) -> f64 {
        pair_integral(first, second, &Rules::new(), &SolveControl::default()).unwrap()
    }

    /// `∫ potential dS` of `source` over `test` by a rule of `order` nodes
    /// an axis drawn towards the edges twice as hard as the solver's.
    fn reference(test: &Facet, source: &Facet, order: usize) -> f64 {
        let rule: Vec<(f64, f64)> = gauss_legendre(order)
            .into_iter()
            .map(|(s, w)| {
                (
                    s * s * s * (10.0 - 15.0 * s + 6.0 * s * s),
                    w * 30.0 * s * s * (1.0 - s) * (1.0 - s),
                )
            })
            .collect();
        test.integrate(&rule, |r| source.potential(r))
    }

    /// The function whose mixed fourth derivative `∂⁴/∂x²∂y²` is
    /// `1 / √(x² + y² + z²)`: the integral of `1/r` over two rectangles in
    /// parallel planes `z` apart is its alternating sum over their corners.
    fn fourfold(x: f64, y: f64, z: f64) -> f64 {
        let r = (x * x + y * y + z * z).sqrt();
        let mut value = -r * (x * x + y * y - 2.0 * z * z) / 6.0;
        if (x * x - z * z) * y != 0.0 {
            value += 0.5 * (x * x - z * z) * y * (y + r).ln();
        }
        if (y * y - z * z) * x != 0.0 {
            value += 0.5 * (y * y - z * z) * x * (x + r).ln();
        }
        if x * y * z != 0.0 {
            value -= x * y * z * (x * y / (z * r)).atan();
        }
        value
    }

    /// `∫∫ dS dS′ / |r − r′|` over the rectangles `[x0, x1] × [y0, y1]` of
    /// `first` and of `second`, in planes `z` apart.
    fn rectangles(first: [f64; 4], second: [f64; 4], z: f64) -> f64 {
        let mut sum = 0.0;
        for (i, x) in [first[0], first[1]].into_iter().enumerate() {
            for (j, y) in [first[2], first[3]].into_iter().enumerate() {
                for (k, u) in [second[0], second[1]].into_iter().enumerate() {
                    for (l, v) in [second[2], second[3]].into_iter().enumerate() {
                        let sign = if (i + j + k + l) % 2 == 0 { 1.0 } else { -1.0 };
                        sum += sign * fourfold(x - u, y - v, z);
                    }
                }
            }
        }
        sum
    }

    fn relative(actual: f64, expected: f64) -> f64 {
        ((actual - expected) / expected).abs()
    }

    #[test]
    fn gauss_legendre_rules_are_exact_to_their_degree() {
        for order in 1..=8 {
            let rule = gauss_legendre(order);
            assert_eq!(rule.len(), order);
            for degree in 0..2 * order {
                let sum: f64 = rule.iter().map(|&(x, w)| w * x.powi(degree as i32)).sum();
                let exact = 1.0 / (degree as f64 + 1.0);
                assert!((sum - exact).abs() < 1e-14, "{order} {degree} {sum}");
            }
        }
    }

    #[test]
    fn the_potential_of_a_rectangle_matches_its_closed_forms() {
        // A 3 by 2 rectangle about the origin, half sides a and b.
        let (a, b) = (1.5, 1.0);
        let plate = rectangle(-a, -b, 0.0, 2.0 * a, 2.0 * b);
        // On the axis at height z.
        for z in [1e-6, 0.01, 0.3, 1.0, 7.0, 400.0] {
            let exact = 4.0
                * (a * (b / a.hypot(z)).asinh() + b * (a / b.hypot(z)).asinh()
                    - z * (a * b / (z * (a * a + b * b + z * z).sqrt())).atan());
            let error = relative(plate.potential([0.0, 0.0, z]), exact);
            eprintln!("axis z={z} error={error:e}");
            assert!(error < 1e-12, "{z} {error}");
            let below = relative(plate.potential([0.0, 0.0, -z]), exact);
            assert!(below < 1e-12, "{z} {below}");
        }
        // At a corner of a w by h rectangle, in its plane.
        let corner = |w: f64, h: f64| w * (h / w).asinh() + h * (w / h).asinh();
        let checks = [
            // Centre: four quarter rectangles.
            ([0.0, 0.0, 0.0], 4.0 * corner(a, b)),
            // A corner, the middle of an edge and a point on an edge.
            ([a, b, 0.0], corner(2.0 * a, 2.0 * b)),
            ([a, 0.0, 0.0], 2.0 * corner(2.0 * a, b)),
            (
                [0.5, -b, 0.0],
                corner(a + 0.5, 2.0 * b) + corner(a - 0.5, 2.0 * b),
            ),
            // On the line of an edge, beyond its end.
            (
                [a + 1.0, b, 0.0],
                corner(2.0 * a + 1.0, 2.0 * b) - corner(1.0, 2.0 * b),
            ),
            // Inside, off centre: four rectangles that share the point.
            (
                [0.5, 0.25, 0.0],
                corner(a + 0.5, b + 0.25)
                    + corner(a - 0.5, b + 0.25)
                    + corner(a + 0.5, b - 0.25)
                    + corner(a - 0.5, b - 0.25),
            ),
            // Outside, off every edge line.
            (
                [a + 1.0, b + 2.0, 0.0],
                corner(2.0 * a + 1.0, 2.0 * b + 2.0)
                    - corner(1.0, 2.0 * b + 2.0)
                    - corner(2.0 * a + 1.0, 2.0)
                    + corner(1.0, 2.0),
            ),
        ];
        for (point, exact) in checks {
            let error = relative(plate.potential(point), exact);
            eprintln!("in-plane {point:?} error={error:e}");
            assert!(error < 1e-12, "{point:?} {error}");
        }
    }

    #[test]
    fn the_line_primitive_differentiates_to_the_reduced_kernel() {
        for offset in [0.0, 0.05, 1.0, 3.0] {
            for across in [0.0, 0.02, 0.7, 2.5] {
                for u in [-3.0, -0.4, 0.3, 1.1, 6.0] {
                    let h = 1e-5;
                    let slope = (line_primitive(u + h, across, offset)
                        - line_primitive(u - h, across, offset))
                        / (2.0 * h);
                    let rho2 = u * u + across * across;
                    let r = (rho2 + offset * offset).sqrt();
                    let kernel = if offset > 0.0 {
                        r - offset * ((r + offset) / offset).ln()
                    } else {
                        r
                    };
                    assert!(
                        (slope - kernel).abs() < 1e-8,
                        "{offset} {across} {u} {slope} {kernel}"
                    );
                }
                assert_eq!(line_primitive(0.0, across, offset), 0.0);
            }
        }
    }

    #[test]
    fn parallel_rectangles_match_the_fourfold_antiderivative() {
        // The mean inverse distance of the unit square with itself.
        let unit = rectangle(0.0, 0.0, 0.0, 1.0, 1.0);
        let square = 2.0 * (2.0 * 1.0_f64.asinh() + (2.0 - 2.0 * 2.0_f64.sqrt()) / 3.0);
        assert!(
            relative(
                rectangles([0.0, 1.0, 0.0, 1.0], [0.0, 1.0, 0.0, 1.0], 0.0),
                square
            ) < 1e-14
        );
        let error = relative(pair(&unit, &unit), square);
        eprintln!("unit square self error={error:e}");
        assert!(error < 1e-9, "{error}");

        // Self terms over aspect ratios, neighbours that share an edge or
        // a corner, and facing rectangles from a tight to a wide gap, in
        // line and shifted so that their edges cross in the drawing.
        let cases: [([f64; 4], [f64; 4], f64); 14] = [
            ([0.0, 3.0, 0.0, 1.0], [0.0, 3.0, 0.0, 1.0], 0.0),
            ([0.0, 40.0, 0.0, 1.0], [0.0, 40.0, 0.0, 1.0], 0.0),
            ([0.0, 1.0, 0.0, 1.0], [1.0, 2.0, 0.0, 1.0], 0.0),
            ([0.0, 1.0, 0.0, 1.0], [1.0, 2.0, 1.0, 2.0], 0.0),
            ([0.0, 1.0, 0.0, 1.0], [1.0, 3.0, 0.25, 0.5], 0.0),
            ([0.0, 2.0, 0.0, 1.0], [0.0, 2.0, 0.0, 1.0], 1e-4),
            ([0.0, 2.0, 0.0, 1.0], [0.0, 2.0, 0.0, 1.0], 0.01),
            ([0.0, 2.0, 0.0, 1.0], [0.0, 2.0, 0.0, 1.0], 0.2),
            ([0.0, 2.0, 0.0, 1.0], [0.0, 2.0, 0.0, 1.0], 1.5),
            ([0.0, 2.0, 0.0, 1.0], [0.7, 2.3, -0.4, 0.6], 0.003),
            ([0.0, 2.0, 0.0, 1.0], [0.7, 2.3, -0.4, 0.6], 0.3),
            ([0.0, 2.0, 0.0, 1.0], [0.5, 1.0, 0.25, 0.5], 0.05),
            ([0.0, 1.0, 0.0, 1.0], [1.5, 2.5, 0.0, 1.0], 0.02),
            ([0.0, 30.0, 0.0, 1.0], [0.0, 30.0, 0.0, 1.0], 0.02),
        ];
        for (first, second, z) in cases {
            let a = rectangle(
                first[0],
                first[2],
                0.0,
                first[1] - first[0],
                first[3] - first[2],
            );
            let b = rectangle(
                second[0],
                second[2],
                z,
                second[1] - second[0],
                second[3] - second[2],
            );
            let exact = rectangles(first, second, z);
            let scale = a.area * b.area / (a.radius + b.radius);
            let error = (pair(&a, &b) - exact).abs() / scale;
            eprintln!("rectangles {first:?} {second:?} z={z} error={error:e}");
            assert!(error < 1e-8, "{first:?} {second:?} {z} {error}");
            assert_eq!(pair(&a, &b), pair(&b, &a), "{first:?} {second:?} {z}");
        }
    }

    #[test]
    fn triangles_and_trapezoids_add_up_to_their_rectangle() {
        // A 2 by 1 rectangle cut along its diagonal, and cut into two
        // trapezoids by a sloped line: the parts and twice their mutual
        // integral are the rectangle's own.
        let exact = rectangles([0.0, 2.0, 0.0, 1.0], [0.0, 2.0, 0.0, 1.0], 0.0);
        let lower = facet(&[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0]]);
        let upper = facet(&[[0.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
        let sum = pair(&lower, &lower) + pair(&upper, &upper) + 2.0 * pair(&lower, &upper);
        eprintln!("triangles error={:e}", relative(sum, exact));
        assert!(relative(sum, exact) < 1e-9);

        let left = facet(&[
            [0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [1.25, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ]);
        let right = facet(&[
            [0.5, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [1.25, 1.0, 0.0],
        ]);
        let sum = pair(&left, &left) + pair(&right, &right) + 2.0 * pair(&left, &right);
        eprintln!("trapezoids error={:e}", relative(sum, exact));
        assert!(relative(sum, exact) < 1e-9);

        // The same across a gap: the two triangles over the whole
        // rectangle a tenth of its width away.
        let facing = rectangles([0.0, 2.0, 0.0, 1.0], [0.0, 2.0, 0.0, 1.0], 0.1);
        let plate = rectangle(0.0, 0.0, 0.1, 2.0, 1.0);
        let sum = pair(&lower, &plate) + pair(&upper, &plate);
        eprintln!("triangles over a gap error={:e}", relative(sum, facing));
        assert!(relative(sum, facing) < 1e-9);
    }

    #[test]
    fn separated_pairs_match_a_rule_of_high_order() {
        // Unit squares in one plane and in facing planes, a wall beside a
        // face, at centre distances that cover every order of the rule.
        let unit = rectangle(0.0, 0.0, 0.0, 1.0, 1.0);
        for shift in [1.9, 2.5, 2.9, 3.5, 4.9, 5.1, 9.0, 42.0, 43.0, 200.0] {
            for (what, other) in [
                ("coplanar", rectangle(shift, 0.3, 0.0, 1.0, 1.0)),
                ("facing", rectangle(shift, 0.3, 0.4, 1.0, 1.0)),
                (
                    "wall",
                    facet(&[
                        [shift, 0.0, 0.0],
                        [shift, 1.0, 0.0],
                        [shift, 1.0, 1.0],
                        [shift, 0.0, 1.0],
                    ]),
                ),
            ] {
                let exact = reference(&unit, &other, 24);
                let error = relative(pair(&unit, &other), exact);
                eprintln!("{what} shift={shift} error={error:e}");
                assert!(error < 3e-5, "{what} {shift} {error}");
            }
        }
    }

    #[test]
    fn panels_that_meet_at_an_angle_match_a_rule_of_high_order() {
        // A face and a wall that hangs from one of its edges, a short
        // wall under a long face, two walls round a corner, and a sloped
        // panel on an edge.
        let face = rectangle(0.0, 0.0, 0.0, 1.0, 1.0);
        let wall = facet(&[
            [0.0, 0.0, -1.0],
            [1.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ]);
        let short = facet(&[
            [0.0, 0.0, -0.2],
            [1.0, 0.0, -0.2],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ]);
        let corner = facet(&[
            [1.0, 0.0, -1.0],
            [1.0, 1.0, -1.0],
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        ]);
        let sloped = facet(&[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, -0.6, 0.8],
            [0.0, -0.6, 0.8],
        ]);
        let apart = facet(&[
            [0.0, -0.1, -1.0],
            [1.0, -0.1, -1.0],
            [1.0, -0.1, 0.0],
            [0.0, -0.1, 0.0],
        ]);
        for (what, first, second) in [
            ("face and wall", &face, &wall),
            ("face and short wall", &face, &short),
            ("walls round a corner", &wall, &corner),
            ("face and sloped panel", &face, &sloped),
            ("face and wall a tenth away", &face, &apart),
        ] {
            let one = reference(first, second, 48);
            let other = reference(second, first, 48);
            let exact = 0.5 * (one + other);
            eprintln!(
                "{what}: reciprocity of the reference {:e}, error {:e}",
                relative(one, other),
                relative(pair(first, second), exact)
            );
            assert!(relative(one, other) < 1e-7, "{what}");
            assert!(relative(pair(first, second), exact) < 1e-5, "{what}");
            assert_eq!(pair(first, second), pair(second, first), "{what}");
        }
    }

    #[test]
    fn the_factor_solves_and_refuses_a_singular_matrix() {
        // A symmetric positive definite matrix, upper triangle given.
        let mut matrix = vec![4.0, 2.0, -1.0, 0.0, 3.0, 0.5, 0.0, 0.0, 2.0];
        let full = [[4.0, 2.0, -1.0], [2.0, 3.0, 0.5], [-1.0, 0.5, 2.0]];
        let diagonal = factor(&mut matrix, 3).unwrap();
        assert_eq!(matrix[1], 2.0);
        assert_eq!(matrix[2], -1.0);
        assert_eq!(matrix[5], 0.5);
        let rhs = [1.0, -2.0, 0.25];
        let x = substitute(&matrix, &diagonal, 3, &rhs);
        for (row, b) in full.iter().zip(rhs) {
            let sum: f64 = row.iter().zip(&x).map(|(a, x)| a * x).sum();
            assert!((sum - b).abs() < 1e-14);
        }
        for r in residual(&matrix, 3, &x, &rhs) {
            assert!(r.abs() < 1e-14);
        }
        assert_eq!(residual(&matrix, 3, &[0.0; 3], &rhs), rhs);

        // Two equal rows, an indefinite matrix and a NaN are refused at
        // the row that shows it.
        assert_eq!(factor(&mut [1.0, 1.0, 0.0, 1.0], 2), Err(1));
        assert_eq!(factor(&mut [1.0, 2.0, 0.0, 1.0], 2), Err(1));
        assert_eq!(factor(&mut [-1.0, 0.0, 0.0, 1.0], 2), Err(0));
        assert_eq!(factor(&mut [1.0, f64::NAN, 0.0, 1.0], 2), Err(1));
    }

    /// [`refined`] on the scalar `T`: two panels over the identity as the
    /// potential matrix, so that the residual is `rhs − x`, and a
    /// substitution that answers as each case scripts it.
    fn check_refined<T: stratified::Scalar + fmt::Debug>() {
        let value = |v: f64| T::ONE * v;
        let matrix = [value(1.0), value(0.0), value(0.0), value(1.0)];
        // A unit panel and one ten times its area: `small` weighs both
        // residuals alike, `mixed` by the area they fall on.
        let unit = || rectangle(0.0, 0.0, 0.0, 1.0, 1.0);
        let wide = || rectangle(0.0, 0.0, 0.0, 1.0, 10.0);
        assert_eq!((unit().area, wide().area), (1.0, 10.0));
        let small = [unit(), unit()];
        let mixed = [unit(), wide()];
        let control = SolveControl::default();
        let twice = SolveControl {
            max_refinements: 2,
            ..control
        };

        // A substitution that never moves. Each error is taken per unit of
        // panel area, so the smaller residual on the smaller panel is the
        // larger error; two corrections are spent, three substitutions in
        // all, before the excitation is given up with that error.
        let rhs = [value(2e-9), value(1.5e-8)];
        let calls = Cell::new(0);
        let stuck = |_: &[T]| {
            calls.set(calls.get() + 1);
            vec![T::ZERO; 2]
        };
        let error = refined(&matrix, &mixed, &rhs, &twice, 7, None, stuck).unwrap_err();
        assert_eq!(
            (calls.get(), error),
            (
                3,
                SolveError::NotConverged {
                    conductor: 7,
                    residual: 2e-9
                }
            )
        );
        let error = refined(&matrix, &small, &rhs, &twice, 0, None, stuck).unwrap_err();
        assert_eq!(
            (calls.get(), error),
            (
                6,
                SolveError::NotConverged {
                    conductor: 0,
                    residual: 1.5e-8
                }
            )
        );
        // At the tolerance itself the first substitution stands.
        let lenient = SolveControl {
            potential_tolerance: 2e-9,
            ..twice
        };
        let x = refined(&matrix, &mixed, &rhs, &lenient, 0, None, stuck).unwrap();
        assert_eq!((calls.get(), x), (7, vec![T::ZERO; 2]));

        // A residual that is not a number is the largest error wherever it
        // falls: taken by `f64::max` alone, the finite error on the other
        // panel would be reported instead.
        let rhs = [value(2.0), value(f64::NAN)];
        let error = refined(&matrix, &small, &rhs, &control, 0, None, stuck).unwrap_err();
        assert!(matches!(
            error,
            SolveError::NotConverged { conductor: 0, residual } if residual.is_nan()
        ));

        // A correction is the substitution of the residual, and the
        // corrected solution is returned once it meets the tolerance.
        let rhs = [value(1.0), value(2.0)];
        let calls = Cell::new(0);
        let step = |right: &[T]| {
            calls.set(calls.get() + 1);
            if calls.get() == 1 {
                vec![value(0.5), value(2.0)]
            } else {
                assert_eq!(right.to_vec(), [value(0.5), value(0.0)]);
                right.to_vec()
            }
        };
        let x = refined(&matrix, &small, &rhs, &control, 0, None, step).unwrap();
        assert_eq!((calls.get(), x), (2, vec![value(1.0), value(2.0)]));
    }

    #[test]
    fn the_refinement_weighs_each_residual_by_its_panel_and_stops_at_the_limit() {
        check_refined::<f64>();
        check_refined::<admittance::Complex>();
    }
}
