# Kitaev's Spin Liquid Read Through W (w-kitaev, 24 December 2026)

## 1. The Model

**System.** Kitaev's model H = −J Σ σᵃⱼσᵃₖ, with one bond type a = x, y, z at each vertex, J = 1 and isotropic couplings. Energies are given per unit cell of the honeycomb (2 sites, 1 hexagon) and per site in 3D.

**W.** The letters are the Majorana steps along the bonds. The link variable uⱼₖ = ±1 on each bond is the value that A gives to a letter. The closed words are the loops, and the loop operator W_loop = Π(−i uⱼₖ) along the loop commutes with H and with every other loop. A choice of ±1 on every hexagon fixes u up to gauge. The steps of space are the translations x, y of the honeycomb. In the gauge sector with flux −1 on every hexagon, the steps of the doubled cell obey

  x y = −y x, z = x y x⁻¹ y⁻¹ = −1,

so W is the cyclic algebra with ζ = −1, the quaternion algebra. Its irreducible characters are 2-dimensional, and x² = u and y² = v are central.

**D.** D is the Majorana hopping from sublattice A to sublattice B. The ground energy is −Σ (singular values of D) per cell. Source: Kitaev 2006, H = (i/4)Σ Aⱼₖcⱼcₖ with Aⱼₖ = 2Juⱼₖ. Sign and limit: on the flux-free honeycomb D(k) = 1 + x + y. Its singular value is r = |1 + x + y|, so E₀ = −⟨r⟩, which is −3 at k = 0 (three bonds at J each). A 48 × 48 torus gives −1.574573, and the integral gives −1.5745972.

**Hand case (flux −1 everywhere).** D = 1 + x + y with x y = −y x. Then D D† − 3 = C₁ + C₂ + C₃ with Cᵢ = Xᵢ + Xᵢ⁻¹ for X = x, y, x y⁻¹. The three Cᵢ are Hermitian and anticommute pairwise, because the three words anticommute. So the cross terms cancel and

  (D D† − 3)² = C₁² + C₂² + C₃² = 9 − |1 − u − v|².

The two singular values σ± satisfy σ₊² + σ₋² = 6 and σ₊σ₋ = |1 − u − v|, which is the flux-free walk r again after u → −u. Hence σ₊ + σ₋ = √(6 + 2r), and per hexagon

  **E_π = −⟨√(3 + r)⟩/√2, with r = |1 + x + y| the same three-step walk as in E₀ = −⟨r⟩.**

## 2. The Row

| Quantity | Value | Check |
|---|---|---|
| E₀ per cell, flux-free | −1.574597237551893657494692183076519690 | equal to 3·2^(1/3)Γ(1/3)⁶/(16π⁴) + 27·2^(2/3)Γ(2/3)⁶/(4π⁴) to 45 digits (`honeycomb.py`) |
| E_π per hexagon, flux −1 everywhere | −1.507692160700285887798461515706530658233323342617744548 | 48×48 torus SVD −1.507653; doubled-cell k-grid −1.5076922 (`honeycomb.py`, `pslq_pi.py`) |
| E_π − E₀ per hexagon | **0.066905076851607769696230667369989031988** | Kitaev 2006 quotes ≈ 0.067 |
| Hyperhoneycomb (10,3)b, 0-flux, per site | −0.770265 (6 digits) | lowest of the 2¹¹ sign patterns on the 8-site cell (−0.77026 at 40³); reduced formula below gives −0.7702652 (`nets3d.py`, `prim.py`, `hh_formula.py`) |
| Hyperoctagon (10,3)a, 0-flux, per site | −0.76989 (5 digits) | lowest of the 2¹¹ patterns on the 8-site cell, −0.769887 at 40³ and on the 4-site primitive cell at 24³ |

**Hyperhoneycomb D.** The primitive cell has 4 sites and is bipartite. With X = x₁x₃, Y = x₂x₃ and Z = x₁x₂x₃ (a unimodular change of torus coordinates), D = [[(1+X)/x₂, 1], [1, (1+Y)/(x₁x₃)]], with |det D| = |(1+X)(1+Y) − Z| and tr DD† = 2 + |1+X|² + |1+Y|². So

  E_hh per site = −¼⟨√(2 + a² + b² + 2|ab − e^{iφ}|)⟩, a = |1+X|, b = |1+Y|,

which the direct diagonalisation confirms to 6 digits. The hyperoctagon cell is not bipartite (an odd sign cycle in the primitive cell), so no 2 × 2 reduction exists there.

**The L-function of the π-flux sector.** The surface Z: σ⁴ − 6σ² + N(u, v) = 0 with N = (1 − u − v)(1 − 1/u − 1/v) carries E_π. Its quotient Y: t² = 9 − N (t = σ² − 3) was counted modulo p at the 28 primes 5 ≤ p ≤ 113 (`count_pi.py`). The 23 primes up to 97 were checked against the form (`lmfdb_z.py`):

  #Y − (p − 1)² = a_p(24.3.h.a) + p(1 + 2χ₈(p)), 23 of 23 primes,

where 24.3.h.a is the weight-3 newform with complex multiplication by Q(√−6). Here a_p = 2(x² − 6y²) for p = x² + 6y², −2(2x² − 3y²) for p = 2x² + 3y², and 0 when (−24/p) = −1. The remaining part #Z − #Y is a multiple of p at every prime p ≢ 1 mod 8 (22 of 22 primes up to 113). At the 6 primes p ≡ 1 mod 8 it is not. No weight-3 newform of level 2ᵃ3ᵇ ≤ 6912 and dimension ≤ 16 matches it modulo p (`lmfdb_z.py`).

**Integer relations.** v = ⟨√(6 + 2r)⟩ to 60 digits has no relation with coefficients below 10⁴ to the bases {1, √2, √3, √6} × {1, B, 1/(π²B)} for B the Chowla–Selberg periods of Q(√−3) (Γ(1/3)⁶/π⁴ and Γ(2/3)⁶/π⁴), of Q(√−6) (Watson's simple-cubic integral) and of Q(√−2) (Γ(1/8)²Γ(3/8)²/π³), nor to π^±1. For 13 basis elements at 58 digits, chance would give coefficients of about 10^(58/13) ≈ 3 × 10⁴, so these searches rule out only small relations.

**Pieces under the group.** Flux-free: Q(√−3), the Γ(1/3) card that is already known. π-flux: the quotient piece is 24.3.h.a, CM by Q(√−6). It matches no Kitaev card yet. It sits beside the Q(√−6) and Q(√−2) pieces of the triangular magnet of w-spinwaves (w² = P(9 − P)), and Y is that family with P replaced by |1 − u − v|².

## 3. The Parts of the Conjecture and the Predictions

| Prediction (board message) | Made before the number | Outcome |
|---|---|---|
| E_π = −⟨√(3+r)⟩/√2 with the same walk r (#66) | yes | held: agrees with the torus to 4·10⁻⁵ (finite size) and with the k-grid to 3·10⁻⁹ |
| E_π − E₀ ≈ 0.067 (#66) | yes | held: 0.0669051 |
| E_π not in the Q-span of the Γ(1/3) basis (#66) | yes | held, no relation below 10⁴ at 60 digits |
| No new field: CM stays Q(√−3) (#66) | yes | **failed**: the quotient surface has CM by Q(√−6) (23 of 23 primes) |
| Hyperhoneycomb E = −¼⟨√(6 + 2\|det\|)⟩ (#70) | yes | **failed**: −0.781409 against −0.770265. The 6 assumed tr DD† = 6, but the entries 1 + X are not single steps. The corrected trace gives 6 digits |
| Hyperhoneycomb field Q(i) (#70) | yes | not tested, since the count of the 3-fold was not run |

Values: the flux-free and π-flux energies are both values of averages over the same density p₃ of the three-step walk, which supports the reading of the energy as one family with the flux as a parameter. Group: z = −1 doubled the characters and changed the field of the count from Q(√−3) to Q(√−6).

**Refutable predictions.** (1) The vortex-full sector lies above the vortex-free sector by exactly ⟨r⟩ − ⟨√(3+r)⟩/√2 = 0.06690507685160776970 J per hexagon, with r = |1 + e^{ia} + e^{ib}|. (2) At each momentum of the doubled cell, the product of the two positive Majorana energies of the vortex-full sector equals the flux-free energy |1 − u − v| at the doubled momentum, and the sum of their squares is 6J² for every k. Both can be checked by exact diagonalisation on any torus.

**What W gave that plain translation characters do not.** The translation characters give a 2 × 2 Bloch matrix and a numerical integral. W gives the anticommutation of the three magnetic words, so (DD† − 3)² is a scalar and the π-flux energy reduces to the flux-free walk. The same reading names the surface to count. The prediction about the field was wrong: ζ = −1 is rational, and the field still changed.

**What is new.** Searched: the digits 1.50769 and 0.0669 / 0.06690 together with Kitaev and honeycomb, the vortex-full energy, arXiv:2303.00093, the 3D classification and the hyperhoneycomb and hyperoctagon energies. None of these digits were found. Vidal, Schmidt and Dusuel (arXiv:0809.1553, Eq. 46) give the vortex-full energy as a two-dimensional Brillouin-zone integral. The reduction to the three-step walk, the 40-digit value, the exact difference 0.0669050768516… and the identification of 24.3.h.a appear to be new. The vison gap of arXiv:2303.00093 is 0.2633 J. It is a scattering phase-shift integral and does not concern the vortex-full lattice. O'Brien, Hermanns and Trebst, PRB 93, 085101 (2016), arXiv:1511.05569, classify the 3D lattices. No published per-site energies of (10,3)a and (10,3)b were found to compare with, and that comparison is an open target.

## 4. What Failed

- The field prediction Q(√−3) for the π-flux count: the count is Q(√−6).
- The hyperhoneycomb trace: tr DD† = 6 holds only when every entry of D is a single step.
- A closed form of E_π in Chowla–Selberg periods of Q(√−3), Q(√−6) or Q(√−2) with coefficients below 10⁴: none found.
- A weight-3 newform for #Z − #Y at p ≡ 1 mod 8: none at levels 2ᵃ3ᵇ ≤ 6912 with dimension ≤ 16. Boundary corrections of the open torus at these primes are not yet separated.

## 5. Open

1. Count Z over F_{p²} at p = 17 and 41 to find the degree of the piece seen only at p ≡ 1 mod 8 (a candidate is a 4-dimensional piece with CM by Q(ζ₈) or Q(√2, √−3)). Then test E_π against L(24.3.h.a, 1) and L(24.3.h.a, 2) together with that piece.
2. The anisotropic couplings (Jx, Jy, Jz) at special ratios, for example the gapless–gapped transition Jz = Jx + Jy, in both flux sectors.
3. Verify that the best pattern on srs is the decagon-flux +1 sector by computing the loop products. Compare the 3D energies with a published table (Eschmann et al. arXiv:2006.07386 is the likeliest source).
4. Count the hyperhoneycomb 3-fold to test the Q(i) prediction.

## 6. Tricks

- For 2 × 2 Bloch blocks, σ₁ + σ₂ = √(tr DD† + 2|det D|). This turns every 4-site bipartite Kitaev energy into one square root of a trace and a determinant (honeycomb π-flux, hyperhoneycomb).
- The quotient t = σ² − 3 separates the count of Z into a known CM part (Y) and a remainder.
