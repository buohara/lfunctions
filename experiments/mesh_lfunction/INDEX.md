# Scripts

One line per script, from its docstring. Results: [NOTES.md](NOTES.md); status: [STATUS.md](STATUS.md).


## Shared code and checks

| Script | What it does |
|---|---|
| [meshga.py](meshga.py) | Mesh, multivector field, constraint, counter: one library for the mesh experiments. |
| [ga.py](ga.py) | A small geometric-algebra helper for meshes in any dimension. |
| [sta.py](sta.py) | Spacetime algebra with exact coefficients. A multivector is a dict {blade bitmask: coefficient}. |
| [references.py](references.py) | Reference values for the comparison tests (compare.py). Each is independent of the mesh method. |
| [compare.py](compare.py) | The mesh method (meshga.py) against independent references (references.py). |
| [meshga_check.py](meshga_check.py) | Checks of meshga.py against results already known, then first runs of the new pieces. |
| [check.py](check.py) | Numerical checks of the identities stated in lfunction.tex. Run: python3 scripts/check.py |
| [worked_examples.py](worked_examples.py) | The small worked examples of the second draft (docs/lfunction/lfunction2.tex), each recomputed. |

## Line and plane: free and massive fields

| Script | What it does |
|---|---|
| [cell_derivative.py](cell_derivative.py) | Free field on all the cells of a square mesh (vertices, edges, faces). |
| [cell_walks.py](cell_walks.py) | The field on every kind of cell (vertices, edges, faces) of a square mesh, and its walks. |
| [prime_steps.py](prime_steps.py) | Steps along any direction, and steps of prime size, for the field on all the cells of a square mesh. |
| [mesh_lvalue.py](mesh_lvalue.py) | Free energy per site of a free field on the infinite square mesh with mass^2 = 1, |
| [plane_grades.py](plane_grades.py) | The plane, cell by cell: which L-values appear on vertices, edges and faces. |
| [dual_mass.py](dual_mass.py) | Mesh and dual as two fields, mass as the coupling between them (meshga DualPair), plane. |
| [volume_mass.py](volume_mass.py) | Mass written with the volume element, on the plane (meshga Constraint kind="volume"). |
| [mass_tests.py](mass_tests.py) | Two readings of mass, tested. |
| [rotation_mass.py](rotation_mass.py) | The plane at the one mass where the counts are built from prime multivectors: c = 4 sqrt 2 (c^2 = 32). |
| [tilted_grids.py](tilted_grids.py) | Refinements that scale and turn: tilted grids on the plane and in four dimensions. |
| [tilted_refinement.py](tilted_refinement.py) | Tilted refinement on the plane: lambda = a + b e12 (a^2 + b^2 = p) acting on patterns modulo p by |
| [h3_refinement.py](h3_refinement.py) | H3, level 2 and 3: refine the periodic square mesh from p^s x p^s to p^(s+1) x p^(s+1). |
| [h3_resolution.py](h3_resolution.py) | H3: does a mesh whose size is a prime p 'see' the per-prime number a_p? |
| [three_readings.py](three_readings.py) | One mesh operator read three ways: as waves (count of solutions), as paths, and as checks. |
| [projector_mod_p.py](projector_mod_p.py) | One operator, three readings, modulo p. |
| [paths_mod_p.py](paths_mod_p.py) | Sums over closed mesh paths, read modulo p, against the numbers a_p from counting solutions. |

## Plane: gauge fields and interactions

| Script | What it does |
|---|---|
| [flux_constraint.py](flux_constraint.py) | A background gauge field changes the constraint itself. |
| [rotor_constraint.py](rotor_constraint.py) | A field whose internal direction turns as it hops (uniform non-commuting background). |
| [turning_all_cells.py](turning_all_cells.py) | The field on all the cells in the turning field (steps along x turn by R1, steps along y by R2). |
| [turning_lvalue.py](turning_lvalue.py) | Turning field (quarter turns that do not commute): is the free energy a value of its L-function? |
| [placement2d.py](placement2d.py) | Where do the gauge turns and the mass go? The plane, half a unit of flux through every face. |
| [electron_lvalue.py](electron_lvalue.py) | The lattice electron (Wilson-Dirac field) on the square mesh: constraint, count mod p, L-value. |
| [electron_masses.py](electron_masses.py) | Lattice electron: at which masses is the free energy a value of the constraint's L-function? |
| [ising.py](ising.py) | The two-dimensional Ising model on the chain: mesh, dual, one equation, primes, L-function. |
| [clock.py](clock.py) | The three-state clock (Potts) model: flux conserved modulo 3, no known reduction to free paths. |
| [refinement_tests.py](refinement_tests.py) | Prime refinement on models with interactions: what carries over, and what does not yet. |
| [interaction_levels.py](interaction_levels.py) | Do interacting quantities have their own refinement number? |
| [four_photon.py](four_photon.py) | One electron loop with four photons attached, massless QED on a 2D mesh. |
| [loop_schwinger.py](loop_schwinger.py) | One-loop photon self-energy of massless QED in two dimensions on an N x N mesh. |
| [lattice_exact.py](lattice_exact.py) | One-loop bubble on a periodic N x N lattice, computed exactly: modular Fourier transforms |

## 4D: free and massive fields

| Script | What it does |
|---|---|
| [mesh4d.py](mesh4d.py) | The massless field on the four-dimensional mesh. |
| [dual_mass_nd.py](dual_mass_nd.py) | Mass as the coupling between each cell and its dual partner, in 2, 3, 4 (and 5) dimensions, with and |
| [neighbour_nd.py](neighbour_nd.py) | Neighbour coupling (each cell to the dual cells of its kind half a diagonal away, averaged) in 2D and 4D. |
| [wzh_lfunction.py](wzh_lfunction.py) | The L-functions of the W, Z and Higgs on the 4D mesh: u1 + u2 + u3 + u4 = M, M = 18, 21, 32. |
| [wz_precise.py](wz_precise.py) | W and Z (sign -): L-functions with more coefficients, then a search for the Higgs-shaped formula. |
| [periods4d.py](periods4d.py) | Massive 4D field (W, Z, Higgs masses): L-values against cross-products of periods. |
| [mass_family.py](mass_family.py) | More masses for the identity L(2) = r x pi^2 x (y0 th y2 - y2 th y0) (found at M = 32 with r = -1/32). |
| [mass_limit4d.py](mass_limit4d.py) | Mass as a limit of ratios on the 4D mesh (plan A1, A2). |
| [freeenergy4d.py](freeenergy4d.py) | Massive 4D field: L'(2) against cross-products of the free-energy family with the loop family. |
| [freeenergy_lvalues.py](freeenergy_lvalues.py) | Massive 4D field: free energy f(M) against L(4), L(3), L(E_M, 2 or 3), zeta(3), logs (single quantities). |
| [scan4d_masses.py](scan4d_masses.py) | 4D: is there a mass where the counts of u1 + u2 + u3 + u4 = M become simple (vanish on a class of primes, or split |
| [mirrored_pair.py](mirrored_pair.py) | Mirrored-pair test for the two angles per prime (W, Z, Higgs masses, 4D). |
| [angles.py](angles.py) | Each prime acts on the solutions as one operation; its trace is the count. Pull out its angles. |
| [free_ladder.py](free_ladder.py) | The free field on meshes of 2 to 5 dimensions: how many numbers each prime gives. |

## 4D: electron and gauge fields

| Script | What it does |
|---|---|
| [dsta_handedness.py](dsta_handedness.py) | Tests on the DSTA Dirac operator (imported read-only from ~/Documents/resuem/dsta/code), massless, |
| [electron4d.py](electron4d.py) | The DSTA electron on the 4D mesh, neutral and charged, counted modulo primes. |
| [electron4d_equation.py](electron4d_equation.py) | Check: the charged mesh electron (whole multivector, half a unit of flux in the 1-2 plane, time direction 0) |
| [placement4d.py](placement4d.py) | The plane's placement, carried to four dimensions. |
| [slides.py](slides.py) | Right multiplication on the mesh as a half-step slide. |
| [trivector_mass.py](trivector_mass.py) | Hestenes' equation with the mass term as one trivector:  nabla psi = m psi T,  T = g0 g1 g2,  psi even, 4D (+ - - -). |
| [trivector_count.py](trivector_count.py) | Counts modulo p for Hestenes' equation in the centre-label form  k psi = m psi T  (trivector_mass.py). |
| [trivector_law.py](trivector_law.py) | Pieces of the counts for the centre-label Hestenes equation, and the rules they follow (4D, + - - -). |
| [gauge_lfunction.py](gauge_lfunction.py) | L-function of the 4D charged field in a uniform half-flux (face turn w = -1 in the 0-1 plane). |
| [su2_mesh.py](su2_mesh.py) | An SU(2) gauge field on the four-dimensional mesh, counted modulo p, and the rotation at each prime. |
| [electroweak.py](electroweak.py) | The electroweak fields on the four-dimensional mesh, to second order about the Higgs vacuum. |
| [w_self.py](w_self.py) | The W's self-interaction on the mesh: a W moving through a W field. |

## QED against an Euler product

| Script | What it does |
|---|---|
| [qed_e2.py](qed_e2.py) | The e^2 term on the 4D mesh (electron loop with one photon), by direct expansion: a reference for two-loop counts. |
| [two_loop_count.py](two_loop_count.py) | Two-loop diagram (electron loop with one photon) counted modulo primes; modulo p it is the diagram with every line cut off at p steps. |
| [one_line_counts.py](one_line_counts.py) | The photon and electron lines of that diagram, one time direction: counts split into a polynomial and the numbers per prime; the photon line's closed loop as (3/pi^2) L(g, 2), g of level 12. |
| [two_loop_split.py](two_loop_split.py) | The two-loop count with everything built from fewer lines taken away; size of the leftover, whole and for the part the integrand can see. |
| [two_loop_slices.py](two_loop_slices.py) | The two-loop count cut into slices, one for each photon wave (the electron in a fixed wave of A); along an axis each slice is a plane curve plus a 3D part with four numbers per prime. |
| [slice_family.py](slice_family.py) | How a slice's rule changes with the photon wave: one counting rule for the family, two signs that fix the shape of its four numbers, special waves, exact solutions in fractions. |
| [line_gas.py](line_gas.py) | The line read as a gas: states are whole-number solutions, energy is log Q, the L-function zeta(s) L(s) is the partition function and s the inverse temperature. |
| [group_gap.py](group_gap.py) | The first nonzero level of the mesh {N,3} with rotation group PSL(2, Z/N), against a circle of N points, as N grows. |
| [lattice_constants.py](lattice_constants.py) | The three constants of one-loop perturbation theory on the 4D mesh, Z0, Z1 and F0, to 30 digits, and a search for whole-number relations with values of the card 6.4.a.a. |
| [lattice_slopes.py](lattice_slopes.py) | The averages ⟨ln k²⟩ and ⟨k² ln k²⟩ on the 3D and 4D meshes to 60 digits, searched against the slopes of the cards at s = 0 and s = −1, with a control on the square net. |
| [partner_test.py](partner_test.py) | Partner numbers: the values of φ at the source and at the diagonal neighbour with their twins, on the square net, the 3D mesh and the 4D mesh, searched for product relations; F0 searched with Euler's constant in every list. |
| [twin_rule.py](twin_rule.py) | The rule behind the formula for F0: 96 P′ + 4 P at M = 8 for the four twins of Z0, searched against elementary numbers. |
| [seven_directions.py](seven_directions.py) | The free field on a mesh of 7 directions, counted exactly modulo primes l = 1 mod p: the test of the row predicted from the meshes of 2 to 5 directions. The counts are kept in `seven_directions.json`. |
| [nine_directions.py](nine_directions.py) | The free field on a mesh of 9 directions: the row written before any count, then counted with the exact counter of `seven_directions.py`. The counts are kept in `nine_directions.json`. |
| [su3_face.py](su3_face.py) | The gluon field with its group switched on. The elements of SL(2, Z/p) and SL(3, Z/p) are counted by trace, and one face of SU(3) carries the card of the triangular net times p³. The states on a loop are the points of the lattice of the triangular net, and two sums over them are L-functions of the field Q(√−3). |
| [group_average.py](group_average.py) | The bridge test. The average of 1/(2n − tr U₁ − … − tr U_n) over n independent elements of SU(2), for n = 2, 3, 4, searched against the constants of the mesh of n directions at 100 digits. |
| [partner_card.py](partner_card.py) | A name for Z1. The partner F of the card 6.4.a.a is built as a series with one pole, its values at s = 2 and s = 3 are computed, and Z1 and the unnamed number P1″ are searched against them. The last part recomputes the two constants of Laporta (2008) and compares. |
| [gluon_surface.py](gluon_surface.py) | The gluon field on a closed surface, where faces share edges. Tuples of F elements of SL(2, Z/p) and SL(3, Z/p) with product 1 are counted by total trace and compared with the mesh whose F step factors multiply to 1. A tetrahedron is enumerated field by field as a check. |
| [gluon_junction.py](gluon_junction.py) | The gluon field where three surfaces meet along a curve, with two cubes that share a face as the first case. The count for SL(2, Z/p) is compared with the mesh of the circle group on the same complex, its second form, and a term from the centre of the group. Eight small complexes are enumerated field by field as a check. |
| [gluon_junction_su3.py](gluon_junction_su3.py) | The same count for SL(3, Z/p) at p = 5 and p = 7, for the equation with tr U alone and for the one with tr U + tr U⁻¹. The count on a disc is carried through the classes of the group and compared with a formula of mesh, wall and centre terms. The centre term over the cube roots of 1 in Z/p is tested with controls. |
| [su3_three_faces.py](su3_three_faces.py) | The closed surface of three faces for SL(3, Z/p) with tr U alone, counted in its three forms for the 44 primes from 5 to 199 (stored in `su3_three_faces.json`). The mesh is a product of two meshes of one face, the folded mesh is the hypergeometric family 1/3, 1/3, 2/3, 2/3 at M³/729, and the special values M = 9 and M = 0 carry the cards 27.4.a.a and 27.3.b.a. The return sum at the top value is computed to 50 digits. |
| [su3_three_faces_action.py](su3_three_faces_action.py) | The same surface with the usual action, tr U + tr U⁻¹ on every face: a mesh of 4 dimensions with 18 neighbours. The three forms are counted for the 44 primes from 5 to 199 (`su3_three_faces_action.json`), and every triple of SL(3, Z/p) with product 1 is counted for p = 5 to 13 (`su3_three_faces_direct.json`). The walk series has a recurrence of 10 shifts and degree 4, with special values M = 18, 2, −6, −9, where the cards are 114.4.a.d, 22.4.a.c, 54.4.a.d and 33.4.a.b. The return sum at the top value is computed to 50 digits. The command `scan` compares every weight 4 form of the LMFDB with the special values. |
| [top_value_numbers.py](top_value_numbers.py) | The four solutions of the walk recurrence at the top value of the three-face surface, for tr U alone and for the usual action, each to more than 140 digits. Three of the four numbers are tied to the card: one is a rational multiple of L(1), one combination is a period of the card, and one follows from the others with π² and ζ(3). The return sum stays free. The command `families` runs the same test of the return sum on the fourteen hypergeometric families. The command `scan` searches the return sums against the periods of the card and of its quadratic twists: none for the two gluon cards, 1 of 14 for the hypergeometric families. |
| [group_integral.py](group_integral.py) | The integral over the group for the three-face surface of SU(3) at the top value, for tr U alone and for the usual action, from exact moments by walks in the chamber. For tr U alone it is a hypergeometric sum, and a rational combination of the return sum, 1/π² and two further sums of the walk series. For the usual action the moments obey a recurrence of 12 shifts and degree 6 with the special values of the mesh. Neither integral is one of the four numbers. The last part gives the second piece of the count at M = −6 exactly, with the curves 54.a and 54.b. The command `derive` recomputes 420 moments and finds the recurrence again. |
| [standard_model_surface.py](standard_model_surface.py) | A closed surface of three faces for the group of the Standard Model, the pairs (A, B) of a 3 × 3 and a 2 × 2 matrix with det A · det B = 1. The direct count over Z/p at p = 5 and 7 (`standard_model_direct.json`) equals p⁸ times six forms of the mesh of five eigenvalues plus a constant, at 24 of 24 values of M. The script also holds the walk numbers of the meshes of 2 to 5 eigenvalues, the search for their recurrences (`family`), the critical values of the action over Z/p, and the count sorted by the determinants modulo sixth powers. |
| [face_power_rule.py](face_power_rule.py) | Adding a face multiplies. The count on a closed surface of F faces of SL(3, Z/p) is a sum over the characters of the group of F-th powers of one-face sums, each a sum over the eigenvalues of one face. The rule equals the direct count at 144 of 144 values of M, for 1 to 6 faces at p = 5 and 7 and both actions, where the mesh of eigenvalues alone fails from 4 faces on. The one-face sums are products of Kloosterman sums with a twist, and the free field is the same rule with no twist. |
| [cell_generator.py](cell_generator.py) | A generator of cells. A cell is a list of blocks tied by one sum, its count is the convolution of the histograms of its blocks, and its cards are matched against the LMFDB with no step by hand. Eleven blocks give 32 cells of weight 2 to 4, and the scan is stored in `cell_generator.json`. Cards known before are named again at 11 of 11. Cells of one kind of block have degree equal to weight (22 of 22) and, at weight 4, a card at 38 of 39 special values. Cells of two kinds of block have degree 6 at weight 4 and a card only where two special values coincide (2 of 2, against 0 of 35). The gluon surface has a fifth card, 108.4.a.b at M = 0. |
| [edge_rule.py](edge_rule.py) | The rule for one edge of a gauge mesh. For the rotors of 3D, which are SU(2), the number of rotors R with 2⟨XR⟩ = m is p·k_n(m) + p² − p, with n the norm of X: the sum over one edge is p times a Kloosterman sum in that norm (181,226 of 181,226 values, every X at p = 3 to 11). The tetrahedron with a rotor on each edge is reduced by the rule to one equation in three step factors (39 of 39 values of M against the count, p = 3 to 13), which carries the cards of the four-face surface (18 of 18). |
| [return_sum_scan.py](return_sum_scan.py) | The return sum at the 39 points where the generator found a card for a cell of weight 4 and degree 4. The exact recurrence of each cell is found from its walk numbers, turned into a differential equation and followed at 60 digits past the top value, to the special values inside and to M = 0. Each part is tested against L(1), L(2) and two periods of the card. A part is a card value at 20 of 20 interior points, at 3 of 18 edges and at the 1 regular point. The gluon surface S33 has card values at M = 2, −6 and 0. The rule 'named exactly when L(card, 2) is not zero' holds at 27 of 39. `tally` prints the counts from the stored scan, [return_sum_scan.json](return_sum_scan.json). About 7 minutes. |
| [node_rule.py](node_rule.py) | The singular points of each special value and the rule for a name. The critical points of each block are counted modulo 12 primes with the symbol of their quadratic form, which gives the quadratic character χ of each node. Every part of the return sum is a value of the card exactly when the card twisted by χ has rank 0 in the LMFDB: 29 of 29 points with nodes over Q. Two pairs of constants without a name that share a twisted card of rank 1 are tied by whole numbers (2 of 2). `count` runs the counting test, the product of (p² + p − χ(p) a_p)/p² over the primes up to 200,000. It separates rank 0 from rank 1 at 19 of 19 twisted cards. Results in [node_rule.json](node_rule.json) and [node_rule_count.json](node_rule_count.json). About 1 minute, and 63 minutes for `count`. |
| [banana_r5.py](banana_r5.py) | The cell R5 as the four-loop banana diagram, five lines of equal mass in two dimensions. The action of R5 is the denominator of the diagram, and the moments of the diagram in its Bessel form obey the recurrence of R5 (7 of 7), with −5! on the right-hand side. The diagram at t = 1 is (π²/2) L(6.4.a.a, 2) = (π⁴/6) Z0. At t = 9, −7 and 25 no closed form was found. Results in [banana_r5.json](banana_r5.json). About 2 minutes. |
| [hypergeometric_test.py](hypergeometric_test.py) | The node rule on the 14 hypergeometric families, written as cells whose blocks are tied by a product. The count modulo p is a sum of products of Gauss sums (equal to PARI at 336 of 336 values). The character of the node is that of the product of the block sums and the weights (count against hand: 14 of 14). The rule predicts one named top value of 14 and one is named, 16 L(8.4.a.a, 2)/π² for X2,2,2,2: 14 of 14, against 9 of 14 without the twist. Three top values are tied to the constants of earlier cells with the same twisted card (3 of 3), which gives the part without a name of the 4D mesh at M = 4 in a hypergeometric value. Results in [hypergeometric_test.json](hypergeometric_test.json). About 2 minutes. |
| [low_dimension_scan.py](low_dimension_scan.py) | The return sums at the 36 special values of the 13 cells of two and three variables: the square, triangular, cubic and diamond nets among them. Two variables: logarithms of whole numbers over π at 9 of 9. Three variables: every part is (fraction) √n L(card, 1)/π at 19 of 19 special values whose card is a form of weight 3, a product of two periods of a curve at 1 of 1, and logarithms at the 2 flat points. The stacked triangular net has 5 special values with no card. Checks: the elliptic integral of the square net and the three values of Watson. Results in [low_dimension_scan.json](low_dimension_scan.json). About 3 minutes. |
| [states_per_energy.py](states_per_energy.py) | The return sum along M for eight nets (square, triangular, honeycomb, simple, body-centred and face-centred cubic, diamond, stacked triangular): its imaginary part over π is the number of states per unit of energy. Checked against the elliptic integral of the square net and against a direct count over 2 · 10⁷ random waves (18 of 18 energies). The feature at each special energy (step, peak or corner) in closed form (15 of 15 against the curve). At the regular whole numbers M with a card the return sum is a value of that card (88 of 88 in two variables, 28 of 28 in three). Results and curves in [states_per_energy.json](states_per_energy.json). About 7 minutes. |
| [hopping_models.py](hopping_models.py) | The special energies of the hopping models of graphene, silicon, copper and Fe3Sn2 from the JARVIS-WTB dataset (downloaded to `data/jarvis`, not kept in git): energies at the points of symmetry, a search for bottoms, tops and saddles, and each model against the calculation it was fitted to. 14 measured energies against the special energies: within 0.3 eV at 6 and within 1.0 eV at 14, with the model equal to its source at 12 of 13. The lowest band of silicon against the diamond net (root mean square difference 0.10 eV over a band 4.02 eV wide) and the touching bands of graphene against the honeycomb net with one and two strengths. Results in [hopping_models.json](hopping_models.json). Run with `OMP_NUM_THREADS=1 python3 -I`; about 12 minutes. |
| [net_labels.py](net_labels.py) | The lowest band of every element of JARVIS-WTB with a face-centred cubic, body-centred cubic or diamond net (35 models), fitted by energy = e0 − t × (action of the cell). The diamond class (Si, Ge, Sn) follows its cell to 1.2% to 2.0% of the width (4 of 4 models); the cubic metals to 3% to 19% (3 of 31 within 5%). Results in [net_labels.json](net_labels.json). Run with `OMP_NUM_THREADS=1 python3 -I`; about 1 minute after a download of about 60 MB. |
| [slope_formula.py](slope_formula.py) | The slope L′(g, 2) of the twisted card against four constants of the system, on the 14 hypergeometric families: the matrix that joins the four solutions near zero to the four near the top value (126 of 126 constants agree with the published table to 9 digits), and the search for the relation 1 + X + r Y + logarithms = 0. It holds at 12 of 12 families of rank 1 (the quintic is the published case), reduces to a logarithm at rank 0, and fails at rank 2 with the second derivative. Results in [slope_formula.json](slope_formula.json). About 20 seconds. |
| [slope_cells.py](slope_cells.py) | The slope formula at the top value of eight cells of the scan, built from the recurrence of each cell alone: the matrix between the solutions near zero and near the top value, and the three numbers ρ², u, v read from it (the quintic gives 5, 10, −40). The formula holds at 6 of 6 cells of rank 1, among them the gluon surface at 18 with L′(114.4.a.d, 2) and the four-loop banana diagram at 25, and reduces to 2 log 2 at the 4D mesh (rank 0). Results in [slope_cells.json](slope_cells.json). About 2 minutes on 4 processors. |
| [slope_fractions.py](slope_fractions.py) | The fraction of the slope formula in units without a convention: the period product V w₊ against π⁶ times the Petersson norm of the card (a fraction at 21 of 21 systems), and the fraction c = r/Q of each system with its prime factors. The denominator of c has only 2, 3 and the primes of the levels at 18 of 18, and the numerator is 1 at 17 of 18. Reads the two result files of the slope formula; results in [slope_fractions.json](slope_fractions.json). About 1 minute. |
| [table_picture.py](table_picture.py) | The table so far as one page, [docs/table.html](../../docs/table.html): one tile for each L-function with the systems that carry it, in bands of two, three and four variables. The cards of three variables are sorted by their number field, and the 65 fields that can carry such a card are listed with the 6 the scan has reached. Reads the stored scans and the LMFDB. About 10 seconds. |
| [rcsr_nets.py](rcsr_nets.py) | A net of the RCSR turned into its hopping equation: the space group expands one vertex and one edge of each kind into the primitive cell, and the result is checked against the RCSR's numbers of neighbours. `rcsr_nets.json` lists the 255 nets with at most four vertices in the cell (2,586 of 2,724 nets of three dimensions pass the check). About 4 minutes for the catalogue. |
| [rcsr_scan.py](rcsr_scan.py) | The scan of crystal nets: closed walks counted exactly, the recurrence and differential equation of the return sum, its special values, the constant at each to about 50 digits, the card from a count modulo primes, and a formula for the constant. Run on 25 nets (5 known, 20 new); results in `rcsr_scan.json`. About 5 minutes on 6 processes. |
| [flux_plane.py](flux_plane.py) | A photon value q on one plane of the 4D mesh, q a primitive N-th root of 1: the equation, the number field of its special values for N = 1 .. 12, the search for a card at each special value for N = 2, 3, 4 (with the plain mesh as the check), and with `orders` the size of the recurrence of the walk numbers. Results in `flux_plane.json`. About 3 minutes, and 10 minutes for `orders`. |
| [flux_pieces.py](flux_pieces.py) | The numbers per prime of the 4D mesh with q = -1 on one plane, computed exactly: the sum over the line of E of the products of the numbers of two curves of the square net, over the fields of p to p^4 elements, gives the Frobenius polynomial at each special value, and its factors are the pieces. Checked on the plain mesh (12.4.a.a at 7 of 7 primes). Results in `flux_pieces.json`. About 10 minutes. |
| [flux_constants.py](flux_constants.py) | The return sum of the 4D mesh with q = -1 on one plane, continued to its seven special values: twelve constants to 45 digits or more, with the plain mesh as the check (Z0 recovered). With `relations`: the search for a formula for each constant among the values of 66 forms of weight 4, and for whole-number relations among them. Results in `flux_constants.json`. About 10 minutes, and 5 for `relations`. |
| [group_moments.py](group_moments.py) | The group of a family from the spread of its numbers over M at large primes: the moments of the trace for the 19 cells of four variables and for the 4D mesh with a photon value of order 1 to 4. The group is the full symplectic group in the 10 systems where the count isolates the main piece, whatever the force group. Results in `group_moments.json`. About 15 minutes. |
| [joint_count.py](joint_count.py) | The electron and the photon counted together on the smallest cell with a variable photon value g and strength c. The photon value becomes one more direction of a net (the net cds at c = 0); the special values as exact functions of c, the three threshold strengths √2/8, 1/4, (1 + √5)/8, and the field of the new special values (group S4). Results in `joint_count.json`. `python3 joint_count.py` (10 minutes) and `python3 joint_count.py special` (5 minutes). |
| [plane_families.py](plane_families.py) | The plane with mass: where L(1) vanishes there are exact waves with fraction step factors, and one such wave generates more. |
| [consistency.py](consistency.py) | Checks of the two-loop equations against the mesh's own: sign of the mass, and the photon from F on faces. |
