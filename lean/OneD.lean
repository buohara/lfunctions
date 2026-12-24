import Size
import Mathlib.LinearAlgebra.Trace

/-!
# One `D` for a group

`D` is a single element built from the group alone: one `e` for each direction of the group, and one term in which three directions meet.  No space and no
connection are chosen.  For SU(2) the three-direction term is the pseudoscalar and equals `1/2`, and `D = Σ eᵢAᵢ + 1/2`.

* In any algebra, an element with `D² = r²` and `r ≠ 0` has the two roots `r` and `-r`, the two idempotents `½(1 ± D/r)`, and the inverse `D/r²`.
* On the irreducible character of dimension `d` of SU(2), `D² = d²/4`.  The idempotents have dimension `d + 1` and `d - 1`.
* On every solution of the rule, `‖Dψ‖² = Σ ‖Aᵢψ‖² + ¼‖ψ‖²`, so `D` sends no vector near 0.
* For three commuting directions `D = Σ kᵢeᵢ` and `D² = k·k`, which is 0 at `k = 0`.
-/

open Module LinearMap Complex

namespace OneD

/-! ### Roots, residues and the inverse, in any algebra -/

section Algebra

variable {R : Type*} [Ring R] [Algebra ℂ R] {D : R} {r : ℂ}

/-- The residue at the root `r`. -/
noncomputable def e (D : R) (r : ℂ) : R := (1 / 2 : ℂ) • (1 + r⁻¹ • D)

/-- `D` acts on the residue at `r` as the number `r`. -/
theorem root (h : D * D = r ^ 2 • (1 : R)) (hr : r ≠ 0) : D * e D r = r • e D r := by
  simp only [e, mul_smul_comm, mul_add, mul_one, h, smul_smul, smul_add]
  rw [show 1 / 2 * r⁻¹ * r ^ 2 = r * (1 / 2) by field_simp, show r * (1 / 2 * r⁻¹) = 1 / 2 by field_simp]
  exact add_comm _ _

/-- The two residues add to 1. -/
theorem residues_add : e D r + e D (-r) = 1 := by
  simp only [e, inv_neg, neg_smul]; module

/-- Each residue squares to itself. -/
theorem residue_square (h : D * D = r ^ 2 • (1 : R)) (hr : r ≠ 0) : e D r * e D r = e D r := by
  nth_rewrite 1 [e]
  rw [smul_mul_assoc, add_mul, one_mul, smul_mul_assoc, root h hr, smul_smul, inv_mul_cancel₀ hr]; module

/-- The product of the two residues is 0. -/
theorem residues_mul (h : D * D = r ^ 2 • (1 : R)) (hr : r ≠ 0) : e D r * e D (-r) = 0 := by
  have h1 : e D (-r) = 1 - e D r := by rw [← residues_add (D := D) (r := r)]; abel
  rw [h1, mul_sub, mul_one, residue_square h hr, sub_self]

/-- **`1/(z - D)` has the two poles `r` and `-r`, with the two residues.** -/
theorem kernel (h : D * D = r ^ 2 • (1 : R)) (hr : r ≠ 0) {z : ℂ} (h1 : z ≠ r) (h2 : z ≠ -r) :
    (z • (1 : R) - D) * ((z - r)⁻¹ • e D r + (z + r)⁻¹ • e D (-r)) = 1 := by
  have h' : D * D = (-r) ^ 2 • (1 : R) := by rw [neg_sq]; exact h
  have e1 : (z • (1 : R) - D) * e D r = (z - r) • e D r := by rw [sub_mul, smul_mul_assoc, one_mul, root h hr, sub_smul]
  have e2 : (z • (1 : R) - D) * e D (-r) = (z + r) • e D (-r) := by
    rw [sub_mul, smul_mul_assoc, one_mul, root h' (neg_ne_zero.2 hr)]; module
  have h3 : z + r ≠ 0 := fun h0 => h2 (eq_neg_of_add_eq_zero_left h0)
  rw [mul_add, mul_smul_comm, mul_smul_comm, e1, e2, smul_smul, smul_smul, inv_mul_cancel₀ (sub_ne_zero.2 h1), inv_mul_cancel₀ h3, one_smul, one_smul,
    residues_add]

/-- **`D` has an inverse exactly when its square is not 0.** -/
theorem invertible_iff [Nontrivial R] {c : ℂ} (h : D * D = c • (1 : R)) : IsUnit D ↔ c ≠ 0 := by
  constructor
  · rintro hD rfl
    rw [zero_smul] at h
    exact hD.ne_zero (hD.mul_left_cancel (by rw [h, mul_zero]))
  · intro hc
    have h1 : D * (c⁻¹ • D) = 1 := by rw [mul_smul_comm, h, smul_smul, inv_mul_cancel₀ hc, one_smul]
    have h2 : (c⁻¹ • D) * D = 1 := by rw [smul_mul_assoc, h, smul_smul, inv_mul_cancel₀ hc, one_smul]
    exact ⟨⟨D, c⁻¹ • D, h1, h2⟩, rfl⟩

end Algebra

/-! ### `D` for SU(2) -/

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]

local notation "⟪" x ", " y "⟫" => inner ℂ x y

/-- Pairs of vectors, on which the three directions act. -/
abbrev Pair (V : Type*) := WithLp 2 (V × V)

/-- An element of the group's algebra acts on both entries. -/
def both (B : End ℂ V) : End ℂ (Pair V) where
  toFun p := WithLp.toLp 2 (B p.fst, B p.snd)
  map_add' p q := by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp
  map_smul' c p := by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp

/-- The three directions. -/
def dir : Fin 3 → End ℂ (Pair V) := ![
  { toFun := fun p => WithLp.toLp 2 (p.snd, p.fst)
    map_add' := fun p q => by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp
    map_smul' := fun c p => by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp },
  { toFun := fun p => WithLp.toLp 2 (-(I • p.snd), I • p.fst)
    map_add' := fun p q => by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp [add_comm]
    map_smul' := fun c p => by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp [smul_comm c I] },
  { toFun := fun p => WithLp.toLp 2 (p.fst, -p.snd)
    map_add' := fun p q => by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp [add_comm]
    map_smul' := fun c p => by apply (WithLp.equiv 2 (V × V)).injective; ext <;> simp }]

/-- Two maps of pairs are equal when both entries agree. -/
theorem pair_ext {S T : End ℂ (Pair V)} (h1 : ∀ p, (S p).fst = (T p).fst) (h2 : ∀ p, (S p).snd = (T p).snd) : S = T := by
  apply LinearMap.ext; intro p; apply (WithLp.equiv 2 (V × V)).injective; exact Prod.ext (h1 p) (h2 p)

/-- Each direction squares to 1. -/
theorem dir_square (i : Fin 3) : (dir i * dir i : End ℂ (Pair V)) = 1 := by
  fin_cases i <;> apply pair_ext <;> intro p <;> simp [dir, smul_smul]

/-- Two different directions anticommute. -/
theorem dir_anti {i j : Fin 3} (h : i ≠ j) : (dir i * dir j : End ℂ (Pair V)) = -(dir j * dir i) := by
  fin_cases i <;> fin_cases j <;> first | exact absurd rfl h | (apply pair_ext <;> intro p <;> simp [dir])

/-- The pseudoscalar is the number `i`. -/
theorem pseudoscalar : (dir 0 * dir 1 * dir 2 : End ℂ (Pair V)) = I • 1 := by
  apply pair_ext <;> intro p <;> simp [dir]

theorem dir_both (i : Fin 3) (B : End ℂ V) : dir i * both B = both B * dir i := by
  fin_cases i <;> apply pair_ext <;> intro p <;> simp [dir, both]

/-- **The one `D`**: a direction for each element, and the term in which the three directions meet. -/
noncomputable def D (A : Fin 3 → End ℂ V) : End ℂ (Pair V) := ∑ i, dir i * both (A i) + (-I / 2 : ℂ) • (dir 0 * dir 1 * dir 2)

variable {A : Fin 3 → End ℂ V}

theorem D_eq : D A = Size.spin A + (1 / 2 : ℂ) • 1 := by
  have h : (-I / 2 : ℂ) • (dir 0 * dir 1 * dir 2 : End ℂ (Pair V)) = (1 / 2 : ℂ) • 1 := by
    rw [pseudoscalar, smul_smul]; congr 1; rw [div_mul_eq_mul_div, neg_mul, I_mul_I]; norm_num
  rw [D, h]; congr 1
  apply pair_ext <;> intro p <;> simp [Fin.sum_univ_three, dir, both, Size.spin, Size.up, Size.down] <;> module

/-- **`D² = A₀² + A₁² + A₂² + 1/4`** for every solution of the rule. -/
theorem D_square (hA : Size.Rule A) : D A * D A = both (Size.square A) + (1 / 4 : ℂ) • 1 := by
  apply LinearMap.ext; intro p
  have h : Size.spin A (Size.spin A p) + Size.spin A p = both (Size.square A) p := Size.spin_square hA p
  rw [D_eq, LinearMap.add_apply, ← h]
  simp only [mul_apply_eq_comp, LinearMap.add_apply, LinearMap.smul_apply, one_apply_eq_self, map_add, map_smul]
  module

/-- **On the irreducible character of dimension `d`, `D² = d²/4`.** -/
theorem D_number [FiniteDimensional ℂ V] [Nontrivial V] (hA : Size.Rule A) (hn : Size.NoCommon A) :
    D A * D A = ((finrank ℂ V : ℂ) / 2) ^ 2 • (1 : End ℂ (Pair V)) := by
  obtain ⟨n, v, hd, -, -, -, -, -, hsq⟩ := Size.highest hA hn
  rw [D_square hA, hd]
  apply pair_ext <;> intro p <;> simp [both, hsq] <;> module

/-- **`‖Dψ‖² = Σ ‖Aᵢψ‖² + ¼‖ψ‖²`**: on every solution of the rule, in any dimension. -/
theorem D_norm (hs : ∀ i, (A i).IsSymmetric) (hA : Size.Rule A) (p : Pair V) :
    ‖D A p‖ ^ 2 = ∑ i, (‖A i p.fst‖ ^ 2 + ‖A i p.snd‖ ^ 2) + 1 / 4 * ‖p‖ ^ 2 := by
  have hD : (D A).IsSymmetric := by
    rw [D_eq]; intro x y
    simp only [LinearMap.add_apply, LinearMap.smul_apply, one_apply_eq_self, inner_add_left, inner_add_right, Size.spin_symmetric hs x y,
      inner_smul_left, inner_smul_right, show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by norm_num, Complex.conj_ofReal]
  have hsq : ∀ w : V, (⟪w, Size.square A w⟫).re = ∑ i, ‖A i w‖ ^ 2 := fun w => by
    simp only [Size.square, LinearMap.sum_apply, mul_apply_eq_comp, inner_sum, Complex.re_sum]
    exact Finset.sum_congr rfl fun i _ => by rw [← hs i, Size.self_re]
  have h : ⟪D A p, D A p⟫ = ⟪p, (D A * D A) p⟫ := hD _ _
  rw [← Size.self_re, h, D_square hA, LinearMap.add_apply, inner_add_right, Complex.add_re, LinearMap.smul_apply, one_apply_eq_self, inner_smul_right,
    show ((1 / 4 : ℂ)) = ((1 / 4 : ℝ) : ℂ) by norm_num, Complex.re_ofReal_mul, Size.self_re]
  congr 1
  rw [WithLp.prod_inner_apply, Complex.add_re, Finset.sum_add_distrib, ← hsq, ← hsq]; rfl

/-- **The gap**: `D` sends no vector to less than half its length. -/
theorem gap (hs : ∀ i, (A i).IsSymmetric) (hA : Size.Rule A) (p : Pair V) : 1 / 2 * ‖p‖ ≤ ‖D A p‖ := by
  have h := D_norm hs hA p
  have h0 : 0 ≤ ∑ i, (‖A i p.fst‖ ^ 2 + ‖A i p.snd‖ ^ 2) := Finset.sum_nonneg fun i _ => by positivity
  nlinarith [norm_nonneg p, norm_nonneg (D A p)]

/-- `D` has an inverse on every irreducible character. -/
theorem invertible [FiniteDimensional ℂ V] [Nontrivial V] (hA : Size.Rule A) (hn : Size.NoCommon A) : IsUnit (D A) := by
  obtain ⟨v, hv⟩ := exists_ne (0 : V)
  have : Nontrivial (Pair V) := ⟨WithLp.toLp 2 (v, 0), 0, fun h => hv (congrArg (fun p : Pair V => p.fst) h)⟩
  refine (invertible_iff (D_number hA hn)).2 (pow_ne_zero _ (div_ne_zero ?_ two_ne_zero))
  exact_mod_cast finrank_pos.ne'

/-! ### The size of the two residues -/

/-- An element that anticommutes with one of the directions has trace 0. -/
theorem trace_zero [FiniteDimensional ℂ V] {S X : End ℂ (Pair V)} (h1 : S * S = 1) (h2 : S * X = -(X * S)) : trace ℂ (Pair V) X = 0 := by
  have h : trace ℂ (Pair V) X = -trace ℂ (Pair V) X := by
    calc trace ℂ (Pair V) X = trace ℂ (Pair V) (S * (S * X)) := by rw [← mul_assoc, h1, one_mul]
      _ = trace ℂ (Pair V) (S * X * S) := trace_mul_comm ℂ _ _
      _ = -trace ℂ (Pair V) X := by rw [h2, neg_mul, mul_assoc, h1, mul_one, map_neg]
  exact self_eq_neg.1 h

theorem finrank_pair [FiniteDimensional ℂ V] : finrank ℂ (Pair V) = 2 * finrank ℂ V := by
  rw [(WithLp.linearEquiv 2 ℂ (V × V)).finrank_eq, finrank_prod, two_mul]

theorem trace_D [FiniteDimensional ℂ V] : trace ℂ (Pair V) (D A) = finrank ℂ V := by
  have h : ∀ i j : Fin 3, i ≠ j → trace ℂ (Pair V) (dir i * both (A i)) = 0 := fun i j hij =>
    trace_zero (S := dir j) (dir_square j) (by rw [← mul_assoc, dir_anti hij.symm, neg_mul, mul_assoc, dir_both j, ← mul_assoc])
  have h3 : (-I / 2 : ℂ) • (dir 0 * dir 1 * dir 2 : End ℂ (Pair V)) = (1 / 2 : ℂ) • 1 := by
    rw [pseudoscalar, smul_smul]; congr 1; rw [div_mul_eq_mul_div, neg_mul, I_mul_I]; norm_num
  rw [D, h3, map_add, map_sum, Fin.sum_univ_three, h 0 1 (by decide), h 1 2 (by decide), h 2 0 (by decide), map_smul, trace_one, finrank_pair]
  push_cast; simp

/-- The dimension of a residue at the root `r`, from the trace. -/
theorem residue_dim [FiniteDimensional ℂ V] {r : ℂ} (h : D A * D A = r ^ 2 • 1) (hr : r ≠ 0) :
    (finrank ℂ (range (e (D A) r)) : ℂ) = finrank ℂ V + r⁻¹ * (finrank ℂ V / 2) := by
  have hp : IsIdempotentElem (e (D A) r) := residue_square h hr
  rw [← LinearMap.IsProj.trace (LinearMap.IsIdempotentElem.isProj_range _ hp), e, map_smul, map_add, map_smul, trace_one, trace_D, finrank_pair]
  push_cast; simp only [smul_eq_mul]; ring

/-- **The residue at `d/2` has dimension `d + 1`, the residue at `-d/2` has dimension `d - 1`**, so they never cancel. -/
theorem residues [FiniteDimensional ℂ V] [Nontrivial V] (hA : Size.Rule A) (hn : Size.NoCommon A) :
    finrank ℂ (range (e (D A) (finrank ℂ V / 2))) = finrank ℂ V + 1 ∧
    finrank ℂ (range (e (D A) (-(finrank ℂ V / 2)))) + 1 = finrank ℂ V := by
  have h := D_number hA hn
  have hd : (finrank ℂ V : ℂ) ≠ 0 := by exact_mod_cast finrank_pos.ne'
  have hr : (finrank ℂ V : ℂ) / 2 ≠ 0 := div_ne_zero hd two_ne_zero
  have h1 := residue_dim h hr
  have h2 := residue_dim (r := -((finrank ℂ V : ℂ) / 2)) (by rw [neg_sq]; exact h) (neg_ne_zero.2 hr)
  rw [inv_mul_cancel₀ hr] at h1
  rw [inv_neg, neg_mul, inv_mul_cancel₀ hr] at h2
  exact ⟨by exact_mod_cast h1, by have : ((finrank ℂ (range (e (D A) (-(finrank ℂ V / 2)))) : ℂ)) + 1 = finrank ℂ V := by rw [h2]; ring
                                  exact_mod_cast this⟩

/-! ### Three directions that commute -/

/-- `D` for commuting directions with the numbers `k`: there is no term in which three directions meet. -/
noncomputable def flat (k : Fin 3 → ℝ) : End ℂ (Pair ℂ) := ∑ i, (k i : ℂ) • dir i

theorem flat_square (k : Fin 3 → ℝ) : flat k * flat k = ((∑ i, k i ^ 2 : ℝ) : ℂ) • (1 : End ℂ (Pair ℂ)) := by
  apply pair_ext <;> intro p <;> simp [flat, Fin.sum_univ_three, dir] <;> ring_nf <;> simp

/-- **For commuting directions `D` has an inverse exactly when `k ≠ 0`**, so there is no gap. -/
theorem flat_invertible_iff (k : Fin 3 → ℝ) : IsUnit (flat k) ↔ k ≠ 0 := by
  have : Nontrivial (Pair ℂ) := ⟨WithLp.toLp 2 (1, 0), 0, fun h => one_ne_zero (congrArg (fun p : Pair ℂ => p.fst) h)⟩
  rw [invertible_iff (flat_square k), Ne, Ne, Complex.ofReal_eq_zero, not_iff_not, Finset.sum_eq_zero_iff_of_nonneg fun i _ => sq_nonneg _]
  constructor
  · intro h; funext i; exact pow_eq_zero_iff two_ne_zero |>.1 (h i (Finset.mem_univ i))
  · rintro rfl i -; simp

end OneD
