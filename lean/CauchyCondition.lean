import Mathlib.Analysis.Complex.Circle
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.GroupTheory.Abelianization.Defs
import Mathlib.GroupTheory.FreeGroup.Basic
import Mathlib.LinearAlgebra.Eigenspace.Triangularizable
import Mathlib.Tactic

/-!
# D exists, and it has an inverse when the commutators are not 0

`G` is given by its generators `x i`, one letter for each.  `a i` is the outer product with the letter `i` and `b i` the
inner product.  `D = Σ a i (x i - 1) + b i (1 - (x i)⁻¹)` is a finite sum, so it exists for every `G`.
-/

open scoped InnerProductSpace ComplexConjugate commutatorElement

namespace CauchyCondition

universe u

set_option linter.unusedSectionVars false

/-! ### The identity, in any ring -/

section Ring

variable {ι R : Type*} [Fintype ι] [DecidableEq ι] [Ring R]

/-- The rule of the letters: outer products anticommute, inner products anticommute, and the two together give the
squared length, here 1 for each letter and 0 between two of them. -/
structure Letters (a b : ι → R) : Prop where
  aa : ∀ i j, a i * a j + a j * a i = 0
  bb : ∀ i j, b i * b j + b j * b i = 0
  ab : ∀ i j, a i * b j + b j * a i = if i = j then 1 else 0

/-- The group geometric derivative, with `y i` the inverse of `x i`. -/
def D (a b x y : ι → R) : R := ∑ i, (a i * (x i - 1) + b i * (1 - y i))

/-- The part of `D` that holds no element of `G`: the sum of the letters, outer minus inner. -/
def E (a b : ι → R) : R := ∑ i, (a i - b i)

/-- **The identity.**  `E D + D E = Σ (2 - x i - (x i)⁻¹)`.  No commutator of `G` is left in it. -/
theorem identity {a b x y : ι → R} (h : Letters a b) (xa : ∀ i j, x i * a j = a j * x i)
    (xb : ∀ i j, x i * b j = b j * x i) (ya : ∀ i j, y i * a j = a j * y i) (yb : ∀ i j, y i * b j = b j * y i) :
    E a b * D a b x y + D a b x y * E a b = ∑ i, (2 - x i - y i) := by
  have key : ∀ i j, (a j - b j) * (a i * (x i - 1) + b i * (1 - y i)) +
      (a i * (x i - 1) + b i * (1 - y i)) * (a j - b j) = if i = j then 2 - x i - y i else 0 := by
    intro i j
    have e : (a j - b j) * (a i * (x i - 1) + b i * (1 - y i)) + (a i * (x i - 1) + b i * (1 - y i)) * (a j - b j) =
        (a j * a i + a i * a j) * (x i - 1) + (a j * b i + b i * a j) * (1 - y i)
        - (a i * b j + b j * a i) * (x i - 1) - (b j * b i + b i * b j) * (1 - y i) := by
      have h1 : (x i - 1) * (a j - b j) = (a j - b j) * (x i - 1) := by
        simp only [sub_mul, mul_sub, xa, xb, one_mul, mul_one]; abel
      have h2 : (1 - y i) * (a j - b j) = (a j - b j) * (1 - y i) := by
        simp only [sub_mul, mul_sub, ya, yb, one_mul, mul_one]; abel
      rw [add_mul (a i * (x i - 1)), mul_assoc (a i), h1, mul_assoc (b i), h2]
      noncomm_ring
    rw [e, h.aa, h.bb, h.ab, h.ab]
    by_cases hij : i = j
    · subst hij; simp only [ite_true, zero_mul, one_mul, sub_zero]; rw [← one_add_one_eq_two]; abel
    · simp [hij, Ne.symm hij]
  simp only [E, D, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm, ← Finset.sum_add_distrib]
  simp only [← Finset.sum_add_distrib, key]
  simp

end Ring

/-! ### Every grade kept: `D ψ = 0` exactly when every `x i` leaves `ψ` alone -/

section Size

variable {ι H : Type*} [Fintype ι] [DecidableEq ι] [NormedAddCommGroup H] [InnerProductSpace ℂ H]

/-- A character of `G` with its letters: the inner product with a letter is the mirror of the outer product, each `x i`
keeps lengths, `y i` is its inverse, and the letters commute with `G`. -/
structure Acts (a b x y : ι → Module.End ℂ H) : Prop extends Letters a b where
  mirror : ∀ i u v, ⟪a i u, v⟫_ℂ = ⟪u, b i v⟫_ℂ
  keeps : ∀ i u v, ⟪x i u, v⟫_ℂ = ⟪u, y i v⟫_ℂ
  inv : ∀ i v, y i (x i v) = v
  xa : ∀ i j, x i * a j = a j * x i
  xb : ∀ i j, x i * b j = b j * x i
  ya : ∀ i j, y i * a j = a j * y i
  yb : ∀ i j, y i * b j = b j * y i

variable {a b x y : ι → Module.End ℂ H}

theorem mirror' (h : Acts a b x y) (i : ι) (u v : H) : ⟪b i u, v⟫_ℂ = ⟪u, a i v⟫_ℂ := by
  rw [← inner_conj_symm, ← h.mirror, inner_conj_symm]

theorem keeps' (h : Acts a b x y) (i : ι) (u v : H) : ⟪y i u, v⟫_ℂ = ⟪u, x i v⟫_ℂ := by
  rw [← inner_conj_symm, ← h.keeps, inner_conj_symm]

theorem E_skew (h : Acts a b x y) (u v : H) : ⟪E a b u, v⟫_ℂ = -⟪u, E a b v⟫_ℂ := by
  simp only [E, LinearMap.sum_apply, LinearMap.sub_apply, sum_inner, inner_sum, inner_sub_left, inner_sub_right,
    h.mirror, mirror' h, ← Finset.sum_neg_distrib, neg_sub]

theorem D_skew (h : Acts a b x y) (u v : H) : ⟪D a b x y u, v⟫_ℂ = -⟪u, D a b x y v⟫_ℂ := by
  have hb : ∀ i w, y i (b i w) = b i (y i w) := fun i w => LinearMap.congr_fun (h.yb i i) w
  have ha : ∀ i w, x i (a i w) = a i (x i w) := fun i w => LinearMap.congr_fun (h.xa i i) w
  simp only [D, LinearMap.sum_apply, LinearMap.add_apply, mul_apply_eq_comp, LinearMap.sub_apply, one_apply_eq_self,
    sum_inner, inner_sum, inner_add_left, inner_add_right, h.mirror, mirror' h, inner_sub_left, map_sub, inner_sub_right,
    h.keeps, keeps' h, hb, ha, ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- One generator: `2 - x - x⁻¹` measures how far `x` moves `ψ`. -/
theorem moved (h : Acts a b x y) (i : ι) (ψ : H) :
    ⟪ψ, (2 - x i - y i) ψ⟫_ℂ = ((‖x i ψ - ψ‖ ^ 2 : ℝ) : ℂ) := by
  have e : ((‖x i ψ - ψ‖ ^ 2 : ℝ) : ℂ) = ⟪x i ψ - ψ, x i ψ - ψ⟫_ℂ := by
    rw [inner_self_eq_norm_sq_to_K]; norm_cast
  have t : (2 : Module.End ℂ H) ψ = ψ + ψ := by
    rw [← one_add_one_eq_two, LinearMap.add_apply, one_apply_eq_self]
  rw [e]
  simp only [LinearMap.sub_apply, t, inner_sub_left, inner_sub_right, inner_add_right, h.keeps, h.inv]
  ring

/-- The letters alone: `‖E ψ‖² = d ‖ψ‖²`, which is the identity read at `x = 0`. -/
theorem E_size (h : Acts a b x y) (ψ : H) : ‖E a b ψ‖ ^ 2 = Fintype.card ι * ‖ψ‖ ^ 2 := by
  have h0 := identity h.toLetters (x := 0) (y := 0) (by simp) (by simp) (by simp) (by simp)
  have hD : D a b (0 : ι → Module.End ℂ H) 0 = -E a b := by
    simp only [D, E, Pi.zero_apply, ← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun i _ => by noncomm_ring
  have h1 := congrArg (fun T : Module.End ℂ H => ⟪ψ, T ψ⟫_ℂ) h0
  have t : (2 : Module.End ℂ H) ψ = (2 : ℂ) • ψ := by
    rw [← one_add_one_eq_two, LinearMap.add_apply, one_apply_eq_self, two_smul]
  have h2 : ⟪ψ, E a b (E a b ψ)⟫_ℂ = -((‖E a b ψ‖ ^ 2 : ℝ) : ℂ) := by
    rw [← neg_neg ⟪ψ, E a b (E a b ψ)⟫_ℂ, ← E_skew h, inner_self_eq_norm_sq_to_K]; norm_cast
  have h3 : ⟪ψ, ψ⟫_ℂ = ((‖ψ‖ ^ 2 : ℝ) : ℂ) := by rw [inner_self_eq_norm_sq_to_K]; norm_cast
  simp only [hD, LinearMap.add_apply, mul_apply_eq_comp, LinearMap.neg_apply, map_neg, inner_add_right, inner_neg_right, h2,
    Pi.zero_apply, sub_zero, Finset.sum_const, Finset.card_univ, LinearMap.smul_apply, t, ← Nat.cast_smul_eq_nsmul ℂ,
    inner_smul_right, h3] at h1
  have h4 : ((‖E a b ψ‖ ^ 2 : ℝ) : ℂ) = ((Fintype.card ι * ‖ψ‖ ^ 2 : ℝ) : ℂ) := by
    push_cast at h1 ⊢; linear_combination h1 / 2
  exact_mod_cast h4

/-- **The size of `D`, with every grade kept.**  `Σ ‖x i ψ - ψ‖² ≤ 2 √d ‖ψ‖ ‖D ψ‖`. -/
theorem size (h : Acts a b x y) (ψ : H) :
    ∑ i, ‖x i ψ - ψ‖ ^ 2 ≤ 2 * Real.sqrt (Fintype.card ι) * ‖ψ‖ * ‖D a b x y ψ‖ := by
  have h1 := congrArg (fun T : Module.End ℂ H => ⟪ψ, T ψ⟫_ℂ) (identity h.toLetters h.xa h.xb h.ya h.yb)
  have h2 : ⟪ψ, (∑ i, (2 - x i - y i)) ψ⟫_ℂ = ((∑ i, ‖x i ψ - ψ‖ ^ 2 : ℝ) : ℂ) := by
    rw [LinearMap.sum_apply, inner_sum, Complex.ofReal_sum]
    exact Finset.sum_congr rfl fun i _ => moved h i ψ
  have h3 : ⟪ψ, E a b (D a b x y ψ)⟫_ℂ = -⟪E a b ψ, D a b x y ψ⟫_ℂ := by rw [E_skew h, neg_neg]
  have h4 : ⟪ψ, D a b x y (E a b ψ)⟫_ℂ = -⟪D a b x y ψ, E a b ψ⟫_ℂ := by rw [D_skew h, neg_neg]
  simp only [LinearMap.add_apply, mul_apply_eq_comp, inner_add_right, h3, h4] at h1
  rw [h2] at h1
  have h5 := congrArg Complex.re h1
  rw [Complex.ofReal_re, Complex.add_re, Complex.neg_re, Complex.neg_re] at h5
  have hE : ‖E a b ψ‖ = Real.sqrt (Fintype.card ι) * ‖ψ‖ := by
    rw [← Real.sqrt_sq (norm_nonneg (E a b ψ)), E_size h, Real.sqrt_mul (Nat.cast_nonneg _), Real.sqrt_sq (norm_nonneg _)]
  have h6 : -(⟪E a b ψ, D a b x y ψ⟫_ℂ).re ≤ ‖E a b ψ‖ * ‖D a b x y ψ‖ :=
    (neg_le_abs _).trans ((Complex.abs_re_le_norm _).trans (norm_inner_le_norm _ _))
  have h7 : -(⟪D a b x y ψ, E a b ψ⟫_ℂ).re ≤ ‖E a b ψ‖ * ‖D a b x y ψ‖ := by
    rw [mul_comm]; exact (neg_le_abs _).trans ((Complex.abs_re_le_norm _).trans (norm_inner_le_norm _ _))
  rw [← h5]
  calc _ ≤ 2 * (‖E a b ψ‖ * ‖D a b x y ψ‖) := by linarith
    _ = _ := by rw [hE]; ring

/-- **`D ψ = 0` exactly when every `x i` leaves `ψ` alone.**  `H` may have any dimension. -/
theorem zero_iff (h : Acts a b x y) (ψ : H) : D a b x y ψ = 0 ↔ ∀ i, x i ψ = ψ := by
  constructor
  · intro h0 i
    have h1 := size h ψ
    rw [h0, norm_zero, mul_zero] at h1
    have h2 := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => by positivity).1
      (le_antisymm h1 (Finset.sum_nonneg fun i _ => by positivity)) i (Finset.mem_univ i)
    exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h2))
  · intro h0
    have hy : ∀ i, y i ψ = ψ := fun i => by conv_lhs => rw [← h0 i, h.inv]
    simp [D, LinearMap.sum_apply, h0, hy]

end Size

/-! ### The letters, built on all grades -/

section Grades

variable {ι V : Type*} [Fintype ι] [LinearOrder ι] [NormedAddCommGroup V] [InnerProductSpace ℂ V]

/-- One state of `V` for each product of letters: all `2^d` of them. -/
abbrev Grades (ι V : Type*) [Fintype ι] [NormedAddCommGroup V] := PiLp 2 (fun _ : Finset ι => V)

/-- The sign from moving the letter `i` to its place in the product `S`. -/
def sg (i : ι) (S : Finset ι) : ℂ := (-1) ^ (S.filter (· < i)).card

theorem sg_sq (i : ι) (S : Finset ι) : sg i S * sg i S = 1 := by
  simp [sg, ← mul_pow]

theorem sg_conj (i : ι) (S : Finset ι) : conj (sg i S) = sg i S := by simp [sg]

theorem sg_insert {i j : ι} {S : Finset ι} (hi : i ∉ S) :
    sg j (insert i S) = (if i < j then -1 else 1) * sg j S := by
  unfold sg
  rw [Finset.filter_insert]
  split_ifs with h
  · rw [Finset.card_insert_of_notMem (by simp [hi]), pow_succ]; ring
  · ring

theorem sg_erase {i j : ι} {S : Finset ι} (hi : i ∈ S) :
    sg j (S.erase i) = (if i < j then -1 else 1) * sg j S := by
  conv_rhs => rw [← Finset.insert_erase hi, sg_insert (Finset.notMem_erase i S)]
  split_ifs <;> ring

/-- The outer product with the letter `i`. -/
def outer (i : ι) : Module.End ℂ (Grades ι V) where
  toFun ψ := WithLp.toLp 2 fun S => if i ∈ S then sg i S • ψ (S.erase i) else 0
  map_add' u v := by ext S; by_cases h : i ∈ S <;> simp [h]
  map_smul' c u := by ext S; by_cases h : i ∈ S <;> simp [h, smul_comm c]

/-- The inner product with the letter `i`. -/
def inner' (i : ι) : Module.End ℂ (Grades ι V) where
  toFun ψ := WithLp.toLp 2 fun S => if i ∈ S then 0 else sg i S • ψ (insert i S)
  map_add' u v := by ext S; by_cases h : i ∈ S <;> simp [h]
  map_smul' c u := by ext S; by_cases h : i ∈ S <;> simp [h, smul_comm c]

/-- An element of `G` acts on every grade alike. -/
def every (T : Module.End ℂ V) : Module.End ℂ (Grades ι V) where
  toFun ψ := WithLp.toLp 2 fun S => T (ψ S)
  map_add' u v := by ext S; simp
  map_smul' c u := by ext S; simp

theorem outer_apply (i : ι) (ψ : Grades ι V) (S : Finset ι) :
    outer i ψ S = if i ∈ S then sg i S • ψ (S.erase i) else 0 := rfl
theorem inner'_apply (i : ι) (ψ : Grades ι V) (S : Finset ι) :
    inner' i ψ S = if i ∈ S then 0 else sg i S • ψ (insert i S) := rfl
theorem every_apply (T : Module.End ℂ V) (ψ : Grades ι V) (S : Finset ι) : every T ψ S = T (ψ S) := rfl

theorem flip {i j : ι} (h : i ≠ j) : (if i < j then (-1 : ℂ) else 1) + (if j < i then -1 else 1) = 0 := by
  rcases lt_or_gt_of_ne h with h | h <;> simp [h, h.not_gt]

theorem letters : Letters (outer : ι → Module.End ℂ (Grades ι V)) inner' where
  aa i j := by
    ext ψ S
    simp only [LinearMap.add_apply, mul_apply_eq_comp, PiLp.add_apply, outer_apply, LinearMap.zero_apply, PiLp.zero_apply,
      Finset.mem_erase]
    by_cases hij : i = j
    · subst hij; simp
    by_cases hi : i ∈ S <;> by_cases hj : j ∈ S <;> simp only [hi, hj, hij, Ne.symm hij, ne_eq, not_false_eq_true, and_true,
      and_false, ite_true, ite_false, smul_zero, add_zero]
    rw [Finset.erase_right_comm, smul_smul, smul_smul, ← add_smul, sg_erase hi, sg_erase hj]
    have := flip hij
    rw [show sg i S * ((if i < j then -1 else 1) * sg j S) + sg j S * ((if j < i then -1 else 1) * sg i S) =
      ((if i < j then (-1 : ℂ) else 1) + (if j < i then -1 else 1)) * (sg i S * sg j S) by ring, this, zero_mul, zero_smul]
  bb i j := by
    ext ψ S
    simp only [LinearMap.add_apply, mul_apply_eq_comp, PiLp.add_apply, inner'_apply, LinearMap.zero_apply, PiLp.zero_apply,
      Finset.mem_insert]
    by_cases hij : i = j
    · subst hij; simp
    by_cases hi : i ∈ S <;> by_cases hj : j ∈ S <;> simp only [hi, hj, hij, Ne.symm hij, or_true, or_false, ite_true, ite_false,
      smul_zero, add_zero]
    rw [Finset.insert_comm, smul_smul, smul_smul, ← add_smul, sg_insert hi, sg_insert hj]
    have := flip hij
    rw [show sg i S * ((if i < j then -1 else 1) * sg j S) + sg j S * ((if j < i then -1 else 1) * sg i S) =
      ((if i < j then (-1 : ℂ) else 1) + (if j < i then -1 else 1)) * (sg i S * sg j S) by ring, this, zero_mul, zero_smul]
  ab i j := by
    ext ψ S
    by_cases hij : i = j
    · subst hij
      simp only [LinearMap.add_apply, mul_apply_eq_comp, PiLp.add_apply, outer_apply, inner'_apply, ite_true, one_apply_eq_self]
      by_cases hi : i ∈ S
      · simp [hi, sg_erase hi, smul_smul, sg_sq, Finset.insert_erase hi]
      · simp [hi, sg_insert hi, smul_smul, sg_sq, Finset.erase_insert hi]
    · simp only [LinearMap.add_apply, mul_apply_eq_comp, PiLp.add_apply, outer_apply, inner'_apply, ite_eq_right hij,
        LinearMap.zero_apply, PiLp.zero_apply, Finset.mem_erase, Finset.mem_insert]
      by_cases hi : i ∈ S <;> by_cases hj : j ∈ S <;> simp only [hi, hj, hij, Ne.symm hij, ne_eq, not_false_eq_true, and_true,
        and_false, or_true, or_false, ite_true, ite_false, smul_zero, add_zero]
      rw [Finset.erase_insert_of_ne (Ne.symm hij), smul_smul, smul_smul, ← add_smul, sg_erase hi, sg_insert hj]
      have := flip hij
      rw [show sg i S * ((if i < j then -1 else 1) * sg j S) + sg j S * ((if j < i then -1 else 1) * sg i S) =
        ((if i < j then (-1 : ℂ) else 1) + (if j < i then -1 else 1)) * (sg i S * sg j S) by ring, this, zero_mul, zero_smul]

theorem outer_mirror (i : ι) (u v : Grades ι V) : ⟪outer i u, v⟫_ℂ = ⟪u, inner' i v⟫_ℂ := by
  have hl : ⟪outer i u, v⟫_ℂ = ∑ S ∈ Finset.univ.filter fun S : Finset ι => i ∈ S, ⟪sg i S • u (S.erase i), v S⟫_ℂ := by
    rw [PiLp.inner_apply, Finset.sum_filter]
    refine Finset.sum_congr rfl fun S _ => ?_
    by_cases h : i ∈ S <;> simp [outer_apply, h]
  have hr : ⟪u, inner' i v⟫_ℂ = ∑ S ∈ Finset.univ.filter fun S : Finset ι => ¬ i ∈ S, ⟪u S, sg i S • v (insert i S)⟫_ℂ := by
    rw [PiLp.inner_apply, Finset.sum_filter]
    refine Finset.sum_congr rfl fun S _ => ?_
    by_cases h : i ∈ S <;> simp [inner'_apply, h]
  rw [hl, hr]
  refine Finset.sum_bij' (fun S _ => S.erase i) (fun S _ => insert i S) ?_ ?_ ?_ ?_ ?_
  · intro S _; simp
  · intro S _; simp
  · intro S hS; exact Finset.insert_erase (Finset.mem_filter.1 hS).2
  · intro S hS; exact Finset.erase_insert (Finset.mem_filter.1 hS).2
  · intro S hS
    have hi := (Finset.mem_filter.1 hS).2
    simp [sg_erase hi, inner_smul_left, inner_smul_right, sg_conj, Finset.insert_erase hi]

/-- `c i x i` on every grade, with `c i` a number of size 1.  No commutator of `G` changes when the `c i` are put in. -/
def gen (x : ι → V ≃ₗᵢ[ℂ] V) (c : ι → Circle) (i : ι) : Module.End ℂ (Grades ι V) :=
  every ((c i : ℂ) • (x i).toLinearEquiv.toLinearMap)

/-- The inverse of `c i x i` on every grade. -/
def genInv (x : ι → V ≃ₗᵢ[ℂ] V) (c : ι → Circle) (i : ι) : Module.End ℂ (Grades ι V) :=
  every (conj (c i : ℂ) • (x i).symm.toLinearEquiv.toLinearMap)

theorem gen_apply (x : ι → V ≃ₗᵢ[ℂ] V) (c : ι → Circle) (i : ι) (ψ : Grades ι V) (S : Finset ι) :
    gen x c i ψ S = (c i : ℂ) • x i (ψ S) := rfl
theorem genInv_apply (x : ι → V ≃ₗᵢ[ℂ] V) (c : ι → Circle) (i : ι) (ψ : Grades ι V) (S : Finset ι) :
    genInv x c i ψ S = conj (c i : ℂ) • (x i).symm (ψ S) := rfl

theorem conj_mul_self (z : Circle) : conj (z : ℂ) * z = 1 := by
  rw [mul_comm, Complex.mul_conj, Circle.normSq_coe]; simp

theorem acts (x : ι → V ≃ₗᵢ[ℂ] V) (c : ι → Circle) : Acts outer inner' (gen x c) (genInv x c) where
  toLetters := letters
  mirror := outer_mirror
  keeps i u v := by
    simp only [PiLp.inner_apply, gen_apply, genInv_apply, inner_smul_left, inner_smul_right]
    refine Finset.sum_congr rfl fun S _ => ?_
    rw [← (x i).inner_map_map (u S), LinearIsometryEquiv.apply_symm_apply]
  inv i v := by
    ext S
    rw [genInv_apply, gen_apply, map_smul, smul_smul, conj_mul_self, one_smul, LinearIsometryEquiv.symm_apply_apply]
  xa i j := by ext ψ S; by_cases h : j ∈ S <;> simp [gen_apply, outer_apply, h, smul_comm (c i : ℂ)]
  xb i j := by ext ψ S; by_cases h : j ∈ S <;> simp [gen_apply, inner'_apply, h, smul_comm (c i : ℂ)]
  ya i j := by ext ψ S; by_cases h : j ∈ S <;> simp [genInv_apply, outer_apply, h, smul_comm (conj (c i : ℂ))]
  yb i j := by ext ψ S; by_cases h : j ∈ S <;> simp [genInv_apply, inner'_apply, h, smul_comm (conj (c i : ℂ))]

/-- `D` for the generators `c i x i`, on every grade. -/
def Dgen (x : ι → V ≃ₗᵢ[ℂ] V) (c : ι → Circle) : Module.End ℂ (Grades ι V) := D outer inner' (gen x c) (genInv x c)

/-- A bound for the differences on `V` is a bound for `D` on every grade. -/
theorem carry (x : ι → V ≃ₗᵢ[ℂ] V) (c : ι → Circle) {m : ℝ}
    (h : ∀ v : V, m * ‖v‖ ^ 2 ≤ ∑ i, ‖(c i : ℂ) • x i v - v‖ ^ 2) (ψ : Grades ι V) :
    m * ‖ψ‖ ≤ 2 * Real.sqrt (Fintype.card ι) * ‖Dgen x c ψ‖ := by
  have h1 := size (acts x c) ψ
  have h2 : m * ‖ψ‖ ^ 2 ≤ ∑ i, ‖gen x c i ψ - ψ‖ ^ 2 := by
    simp only [PiLp.norm_sq_eq_of_L2, PiLp.sub_apply, gen_apply]
    rw [Finset.sum_comm, Finset.mul_sum]
    exact Finset.sum_le_sum fun S _ => h (ψ S)
  rcases (norm_nonneg ψ).eq_or_lt with h0 | h0
  · rw [← h0, mul_zero]; positivity
  · refine le_of_mul_le_mul_right ?_ h0
    calc m * ‖ψ‖ * ‖ψ‖ = m * ‖ψ‖ ^ 2 := by ring
      _ ≤ _ := h2.trans h1
      _ = _ := by unfold Dgen; ring

/-! ### One character: a gap exactly when a commutator is not 0 -/

/-- No part of `V` is kept by every generator, other than 0 and `V`. -/
def Whole (x : ι → V ≃ₗᵢ[ℂ] V) : Prop := ∀ W : Submodule ℂ V, (∀ i, ∀ w ∈ W, x i w ∈ W) → W = ⊥ ∨ W = ⊤

theorem differences [FiniteDimensional ℂ V] {x : ι → V ≃ₗᵢ[ℂ] V} (hx : Whole x) (hc : ∃ i j v, x i (x j v) ≠ x j (x i v)) :
    ∃ m : ℝ, 0 < m ∧ ∀ (c : ι → Circle) (v : V), m * ‖v‖ ^ 2 ≤ ∑ i, ‖(c i : ℂ) • x i v - v‖ ^ 2 := by
  obtain ⟨i₀, j₀, v₀, h₀⟩ := hc
  have hv₀ : v₀ ≠ 0 := by rintro rfl; simp at h₀
  have : Nontrivial V := ⟨v₀, 0, hv₀⟩
  have : ProperSpace V := FiniteDimensional.proper ℂ V
  let _ : NormedSpace ℝ V := NormedSpace.restrictScalars ℝ ℂ V
  let f : (ι → Circle) × V → ℝ := fun p => ∑ i, ‖(p.1 i : ℂ) • x i p.2 - p.2‖ ^ 2
  have hf : Continuous f := by
    refine continuous_finsetSum _ fun i _ => ?_
    have h1 : Continuous fun p : (ι → Circle) × V => (p.1 i : ℂ) := continuous_subtypeVal.comp ((continuous_apply i).comp continuous_fst)
    have h2 : Continuous fun p : (ι → Circle) × V => x i p.2 := (x i).continuous.comp continuous_snd
    exact ((h1.smul h2).sub continuous_snd).norm.pow 2
  obtain ⟨⟨c, u⟩, hu, hmin⟩ := ((isCompact_univ (X := ι → Circle)).prod (isCompact_sphere (0 : V) 1)).exists_isMinOn
    (Set.univ_nonempty.prod (NormedSpace.sphere_nonempty.2 zero_le_one)) hf.continuousOn
  have hu1 : ‖u‖ = 1 := by simpa using hu.2
  have hu0 : u ≠ 0 := by rintro rfl; simp at hu1
  have hpos : 0 < f (c, u) := by
    refine lt_of_le_of_ne (Finset.sum_nonneg fun i _ => by positivity) fun h0 => h₀ ?_
    have h1 : ∀ i, x i u = conj (c i : ℂ) • u := fun i => by
      have h2 := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => by positivity).1 h0.symm i (Finset.mem_univ i)
      have h3 : (c i : ℂ) • x i u = u := sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h2))
      rw [← h3, smul_smul, h3, conj_mul_self, one_smul]
    have h4 : (ℂ ∙ u) = ⊤ := (hx (ℂ ∙ u) fun i w hw => by
      obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hw
      rw [map_smul, h1]
      exact Submodule.smul_mem _ _ (Submodule.smul_mem _ _ (Submodule.mem_span_singleton_self u))).resolve_left
        (by simpa using hu0)
    obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 (h4 ▸ Submodule.mem_top : v₀ ∈ (ℂ ∙ u))
    simp only [map_smul, h1]
    rw [smul_comm (conj (c j₀ : ℂ))]
  refine ⟨f (c, u), hpos, fun c' v => ?_⟩
  by_cases hv : v = 0
  · subst hv; simp
  have hn : ‖v‖ ≠ 0 := norm_ne_zero_iff.2 hv
  have hw : ‖((‖v‖⁻¹ : ℝ) : ℂ) • v‖ = 1 := by
    simp only [norm_smul, Complex.norm_real, norm_inv, norm_norm]; exact inv_mul_cancel₀ hn
  have h1 : f (c, u) ≤ f (c', ((‖v‖⁻¹ : ℝ) : ℂ) • v) := hmin ⟨Set.mem_univ _, by simpa using hw⟩
  have h2 : f (c', ((‖v‖⁻¹ : ℝ) : ℂ) • v) = (‖v‖⁻¹) ^ 2 * ∑ i, ‖(c' i : ℂ) • x i v - v‖ ^ 2 := by
    simp only [f, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_smul, smul_comm (c' i : ℂ), ← smul_sub, norm_smul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]
  rw [h2] at h1
  calc f (c, u) * ‖v‖ ^ 2 ≤ (‖v‖⁻¹ ^ 2 * ∑ i, ‖(c' i : ℂ) • x i v - v‖ ^ 2) * ‖v‖ ^ 2 := by gcongr
    _ = _ := by field_simp

/-- When every commutator is 0, one state is turned into a multiple of itself by every generator. -/
theorem common [FiniteDimensional ℂ V] [Nontrivial V] {x : ι → V ≃ₗᵢ[ℂ] V} (hx : Whole x)
    (hc : ∀ i j v, x i (x j v) = x j (x i v)) : ∃ (c : ι → Circle) (v : V), v ≠ 0 ∧ ∀ i, (c i : ℂ) • x i v = v := by
  have key : ∀ i, ∃ b : ℂ, ∀ v, x i v = b • v := by
    intro i
    obtain ⟨b, hb⟩ := Module.End.exists_eigenvalue (K := ℂ) (x i).toLinearEquiv.toLinearMap
    refine ⟨b, fun v => ?_⟩
    have h1 := (hx (Module.End.eigenspace (x i).toLinearEquiv.toLinearMap b) fun j w hw => by
      rw [Module.End.mem_eigenspace_iff] at hw ⊢
      have h2 : x i w = b • w := hw
      change x i (x j w) = b • x j w
      rw [hc, h2, map_smul]).resolve_left hb
    exact Module.End.mem_eigenspace_iff.1 (h1 ▸ Submodule.mem_top : v ∈ Module.End.eigenspace (x i).toLinearEquiv.toLinearMap b)
  choose b hb using key
  obtain ⟨v, hv⟩ := exists_ne (0 : V)
  have hb1 : ∀ i, ‖b i‖ = 1 := fun i => by
    have h1 := (x i).norm_map v
    rw [hb, norm_smul] at h1
    exact mul_right_cancel₀ (norm_ne_zero_iff.2 hv) (by rw [h1, one_mul])
  refine ⟨fun i => (⟨b i, mem_sphere_zero_iff_norm.2 (hb1 i)⟩ : Circle)⁻¹, v, hv, fun i => ?_⟩
  rw [hb, smul_smul]
  change ((b i)⁻¹ * b i) • v = v
  rw [inv_mul_cancel₀ (norm_ne_zero_iff.1 (by rw [hb1]; exact one_ne_zero)), one_smul]

/-- **The Cauchy condition on one character.**  `x` is a character of `G` of finite dimension with no smaller part.
`D` keeps one least size `m > 0` on every grade and for every choice of the numbers `c i`, so that `D⁻¹ = D/D²` exists,
exactly when some commutator is not 0. -/
theorem cauchy_condition [FiniteDimensional ℂ V] [Nontrivial V] {x : ι → V ≃ₗᵢ[ℂ] V} (hx : Whole x) :
    (∃ m : ℝ, 0 < m ∧ ∀ (c : ι → Circle) (ψ : Grades ι V), m * ‖ψ‖ ≤ ‖Dgen x c ψ‖) ↔
      ∃ i j v, x i (x j v) ≠ x j (x i v) := by
  constructor
  · rintro ⟨m, hm, h⟩
    by_contra hc
    push Not at hc
    obtain ⟨c, v, hv, hcv⟩ := common hx hc
    let ψ : Grades ι V := WithLp.toLp 2 fun _ => v
    have h0 : Dgen x c ψ = 0 := (zero_iff (acts x c) ψ).2 fun i => by ext S; exact hcv i
    have h1 := h c ψ
    rw [h0, norm_zero] at h1
    have h2 : ψ = 0 := norm_eq_zero.1 (le_antisymm (by nlinarith [norm_nonneg ψ]) (norm_nonneg ψ))
    exact hv (congrArg (fun u : Grades ι V => u ∅) h2)
  · intro hc
    obtain ⟨m, hm, h⟩ := differences hx hc
    refine ⟨m / (2 * Real.sqrt (Fintype.card ι) + 1), by positivity, fun c ψ => ?_⟩
    have h1 := carry x c (h c) ψ
    rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    nlinarith [norm_nonneg (Dgen x c ψ)]

/-! ### All characters at once -/

section Every

variable {G : Type*} [Group G]

theorem apply_mul (S T : V ≃ₗᵢ[ℂ] V) (v : V) : (S * T) v = S (T v) := rfl
theorem apply_one (v : V) : (1 : V ≃ₗᵢ[ℂ] V) v = v := rfl

/-- `V` is a character of `G` with no smaller part.  `V` may have any dimension. -/
def Whole' (ρ : G →* (V ≃ₗᵢ[ℂ] V)) : Prop :=
  ∀ W : Submodule ℂ V, IsClosed (W : Set V) → (∀ g, ∀ w ∈ W, ρ g w ∈ W) → W = ⊥ ∨ W = ⊤

/-- A word in the generators moves a state by at most its length times the largest move of a generator.  The number `L`
depends on the word alone, and not on the character. -/
theorem word (x : ι → G) (w : FreeGroup ι) : ∃ L : ℝ, 0 ≤ L ∧
    ∀ (V : Type u) [NormedAddCommGroup V] [InnerProductSpace ℂ V] (ρ : G →* (V ≃ₗᵢ[ℂ] V)) (c : ι → Circle) (v : V) (δ : ℝ),
      0 ≤ δ → (∀ i, ‖(c i : ℂ) • ρ (x i) v - v‖ ≤ δ) →
        ‖((FreeGroup.lift c w : Circle) : ℂ) • ρ (FreeGroup.lift x w) v - v‖ ≤ L * δ := by
  induction w using FreeGroup.induction_on with
  | one => exact ⟨0, le_rfl, fun V _ _ ρ c v δ hδ h => by simp⟩
  | of i => exact ⟨1, zero_le_one, fun V _ _ ρ c v δ hδ h => by simpa using h i⟩
  | inv_of i _ =>
    refine ⟨1, zero_le_one, fun V _ _ ρ c v δ hδ h => ?_⟩
    rw [one_mul]
    refine le_trans (le_of_eq ?_) (h i)
    have e : ‖(c i : ℂ) • ρ (x i) ((((c i)⁻¹ : Circle) : ℂ) • ρ (x i)⁻¹ v - v)‖ =
        ‖(((c i)⁻¹ : Circle) : ℂ) • ρ (x i)⁻¹ v - v‖ := by
      rw [norm_smul, Circle.norm_coe, one_mul, LinearIsometryEquiv.norm_map]
    rw [map_inv, map_inv, FreeGroup.lift_apply_of, FreeGroup.lift_apply_of, ← e, map_sub, map_smul, smul_sub, smul_smul,
      ← Circle.coe_mul, mul_inv_cancel, Circle.coe_one, one_smul, ← apply_mul, ← map_mul,
      mul_inv_cancel, map_one, apply_one, norm_sub_rev]
  | mul a b ha hb =>
    obtain ⟨A, hA, ha⟩ := ha
    obtain ⟨B, hB, hb⟩ := hb
    refine ⟨A + B, add_nonneg hA hB, fun V _ _ ρ c v δ hδ h => ?_⟩
    have h1 := ha V ρ c v δ hδ h
    have h2 := hb V ρ c v δ hδ h
    have e : ((FreeGroup.lift c (a * b) : Circle) : ℂ) • ρ (FreeGroup.lift x (a * b)) v - v =
        ((FreeGroup.lift c a : Circle) : ℂ) • ρ (FreeGroup.lift x a)
          (((FreeGroup.lift c b : Circle) : ℂ) • ρ (FreeGroup.lift x b) v - v) +
        (((FreeGroup.lift c a : Circle) : ℂ) • ρ (FreeGroup.lift x a) v - v) := by
      rw [map_mul, map_mul, map_mul, Circle.coe_mul, apply_mul, map_sub, map_smul, smul_sub, smul_smul]
      abel
    rw [e]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, Circle.norm_coe, one_mul, LinearIsometryEquiv.norm_map]
    linarith

/-- **One bound for all characters.**  `G` is generated by the `x i`, and its commutators generate a finite subgroup.
Then one number `m > 0` holds on every character of `G`, of any dimension, on which some commutator is not 0. -/
theorem differences_all (x : ι → G) (hx : Subgroup.closure (Set.range x) = ⊤) [Finite (commutator G)] :
    ∃ m : ℝ, 0 < m ∧ ∀ (V : Type u) [NormedAddCommGroup V] [InnerProductSpace ℂ V] (ρ : G →* (V ≃ₗᵢ[ℂ] V)), Whole' ρ →
      (∃ g h v, ρ g (ρ h v) ≠ ρ h (ρ g v)) → ∀ (c : ι → Circle) (v : V),
        m * ‖v‖ ^ 2 ≤ ∑ i, ‖(c i : ℂ) • ρ (x i) v - v‖ ^ 2 := by
  classical
  have := Fintype.ofFinite (commutator G)
  have hsurj : Function.Surjective (FreeGroup.lift x) := by
    rw [← MonoidHom.range_eq_top, FreeGroup.range_lift_eq_closure, hx]
  have hmap : (commutator (FreeGroup ι)).map (FreeGroup.lift x) = commutator G := by
    rw [commutator_def, commutator_def, Subgroup.map_commutator, ← MonoidHom.range_eq_map, MonoidHom.range_eq_top.2 hsurj]
  have hw : ∀ g : commutator G, ∃ w ∈ commutator (FreeGroup ι), FreeGroup.lift x w = g := fun g => by
    have h1 : (g : G) ∈ (commutator (FreeGroup ι)).map (FreeGroup.lift x) := hmap.symm ▸ g.2
    exact Subgroup.mem_map.1 h1
  choose w hwc hwg using hw
  choose L hL hLb using fun g => word.{u} x (w g)
  let Λ : ℝ := ∑ g, L g + 1
  have hΛ : 0 < Λ := add_pos_of_nonneg_of_pos (Finset.sum_nonneg fun g _ => hL g) one_pos
  refine ⟨1 / Λ ^ 2, by positivity, fun V _ _ ρ hρ hc c v => ?_⟩
  -- the states that every commutator leaves alone
  let W : Submodule ℂ V := ⨅ g : commutator G, LinearMap.ker ((ρ g).toLinearEquiv.toLinearMap - LinearMap.id)
  have hW : ∀ u, u ∈ W ↔ ∀ g : commutator G, ρ g u = u := fun u => by
    simp [W, Submodule.mem_iInf, LinearMap.mem_ker, sub_eq_zero]
  have hWbot : W = ⊥ := by
    refine (hρ W ?_ ?_).resolve_right fun htop => ?_
    · have : (W : Set V) = ⋂ g : commutator G, {u | ρ g u = u} := by ext u; simp [hW]
      rw [this]
      exact isClosed_iInter fun g => isClosed_eq (ρ g).continuous continuous_id
    · intro h u hu
      rw [hW] at hu ⊢
      intro g
      have h1 := hu ⟨h⁻¹ * g * h⁻¹⁻¹, (inferInstance : (commutator G).Normal).conj_mem _ g.2 h⁻¹⟩
      have h2 : ρ h (ρ (h⁻¹ * g * h⁻¹⁻¹) u) = ρ g (ρ h u) := by
        rw [← apply_mul, ← apply_mul, ← map_mul, ← map_mul]
        congr 2; group
      rw [← h2]; exact congrArg _ h1
    · obtain ⟨g, h, u, hu⟩ := hc
      refine hu ?_
      have h1 := (hW (ρ h (ρ g u))).1 (htop ▸ Submodule.mem_top) ⟨g * h * g⁻¹ * h⁻¹, by
        rw [← commutatorElement_def]; exact Subgroup.commutator_mem_commutator (Subgroup.mem_top g) (Subgroup.mem_top h)⟩
      rw [← h1, ← apply_mul, ← apply_mul, ← apply_mul,
        ← map_mul, ← map_mul, ← map_mul]
      congr 2; group
  -- so the sum over the commutator subgroup is 0
  have hsum : ∑ g : commutator G, ρ g v = 0 := by
    rw [← Submodule.mem_bot ℂ, ← hWbot, hW]
    intro h
    rw [map_sum]
    refine Fintype.sum_equiv (Equiv.mulLeft h) _ _ fun g => ?_
    rw [Equiv.coe_mulLeft, Subgroup.coe_mul, map_mul, apply_mul]
  let δ : ℝ := Real.sqrt (∑ i, ‖(c i : ℂ) • ρ (x i) v - v‖ ^ 2)
  have hδ : ∀ i, ‖(c i : ℂ) • ρ (x i) v - v‖ ≤ δ := fun i => by
    refine Real.le_sqrt_of_sq_le ?_
    exact Finset.single_le_sum (f := fun i => ‖(c i : ℂ) • ρ (x i) v - v‖ ^ 2) (fun i _ => by positivity) (Finset.mem_univ i)
  have hg : ∀ g : commutator G, ‖ρ g v - v‖ ≤ L g * δ := fun g => by
    have h1 := hLb g V ρ c v δ (Real.sqrt_nonneg _) hδ
    have h2 : FreeGroup.lift c (w g) = 1 := Group.Abelianization.commutator_le_ker (FreeGroup.lift c) (hwc g)
    rwa [h2, hwg, Circle.coe_one, one_smul] at h1
  have hv : ‖v‖ ≤ Λ * δ := by
    have h1 : (Fintype.card (commutator G) : ℝ) * ‖v‖ = ‖∑ g : commutator G, (ρ g v - v)‖ := by
      rw [Finset.sum_sub_distrib, hsum, zero_sub, norm_neg, Finset.sum_const, Finset.card_univ, ← Nat.cast_smul_eq_nsmul ℂ,
        norm_smul]; simp
    have h2 : (1 : ℝ) ≤ Fintype.card (commutator G) := by exact_mod_cast Fintype.card_pos
    calc ‖v‖ ≤ Fintype.card (commutator G) * ‖v‖ := le_mul_of_one_le_left (norm_nonneg v) h2
      _ ≤ ∑ g, L g * δ := h1 ▸ (norm_sum_le _ _).trans (Finset.sum_le_sum fun g _ => hg g)
      _ ≤ Λ * δ := by rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right (by simp [Λ]) (Real.sqrt_nonneg _)
  have h1 : ‖v‖ ^ 2 ≤ Λ ^ 2 * δ ^ 2 := by rw [← mul_pow]; gcongr
  rw [Real.sq_sqrt (Finset.sum_nonneg fun i _ => by positivity)] at h1
  rw [one_div, inv_mul_le_iff₀ (by positivity)]
  exact h1

/-- **The Cauchy condition on all characters at once**, with every grade kept. -/
theorem cauchy_condition_all (x : ι → G) (hx : Subgroup.closure (Set.range x) = ⊤) [Finite (commutator G)] :
    ∃ m : ℝ, 0 < m ∧ ∀ (V : Type u) [NormedAddCommGroup V] [InnerProductSpace ℂ V] (ρ : G →* (V ≃ₗᵢ[ℂ] V)), Whole' ρ →
      (∃ g h v, ρ g (ρ h v) ≠ ρ h (ρ g v)) → ∀ (c : ι → Circle) (ψ : Grades ι V),
        m * ‖ψ‖ ≤ ‖Dgen (fun i => ρ (x i)) c ψ‖ := by
  obtain ⟨m, hm, h⟩ := differences_all.{u} x hx
  refine ⟨m / (2 * Real.sqrt (Fintype.card ι) + 1), by positivity, fun V _ _ ρ hρ hc c ψ => ?_⟩
  have h1 := carry (fun i => ρ (x i)) c (h V ρ hρ hc c) ψ
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  nlinarith [norm_nonneg (Dgen (fun i => ρ (x i)) c ψ)]

end Every

end Grades

end CauchyCondition
