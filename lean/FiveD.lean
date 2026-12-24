import FiveDTable
import EveryW
import OneD
import Mathlib.LinearAlgebra.CliffordAlgebra.Contraction
import Mathlib.RingTheory.Flat.Basic

/-!
# The 5D conformal algebra

**Unfinished, and not part of the build.** The kernel check of `square` below runs out of memory (more than 15 GB), and three other steps have errors, so nothing here counts as proved.
It is run only under a memory cap.

`W` has the ten turns `L i j` of five directions.  Directions 0, 1, 2 are turned by `G = SU(2)`, the turn `(3, 4)` is the stretch, and `L i 3 - i L i 4` are the
three flat directions, which commute with each other.  Which signs the metric has is decided by which `L`'s are symmetric; the algebra below is the same for all of them.

A character is given by a space `U` on which the flat directions vanish, `G` acts irreducibly with dimension `d`, and the stretch has the number `ν`
(`x ↦ t x` multiplies by `t ^ (3/2 + iν)`).  Then

`D² = d²/4 - ν²`,

so `D` has no inverse exactly at the two roots `ν = d/2` and `ν = -d/2`, and no root is smaller than `1/2`.
-/

open Module LinearMap Complex Finset TensorProduct

namespace FiveD

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]

/-- The turns of five directions. -/
structure Turns (L : Fin 5 → Fin 5 → End ℂ V) : Prop where
  anti : ∀ i j, L i j = -L j i
  rel : ∀ i j k l, L i j * L k l - L k l * L i j =
    I • ((d j k : ℂ) • L i l - (d i k : ℂ) • L j l - (d j l : ℂ) • L i k + (d i l : ℂ) • L j k)

/-- The ten elements of `W`. -/
def X (L : Fin 5 → Fin 5 → End ℂ V) (a : Fin 10) : End ℂ V := L (P a).1 (P a).2

/-- The three turns of the directions 0, 1, 2. -/
def A (L : Fin 5 → Fin 5 → End ℂ V) : Fin 3 → End ℂ V := ![L 0 1, L 1 2, L 0 2]

/-- The commutators as complex numbers. -/
def f (a b c : Fin 10) : ℂ := (fz a b c : ℂ)

theorem group : EveryW.Group f where
  cyc a b c := by simp only [f, fz_cyc a b c]
  anti a b c := by simp only [f, fz_anti a b c]; push_cast; rfl
  jacobi a b c d := by simp only [f]; exact_mod_cast fz_jacobi a b c d

variable {L : Fin 5 → Fin 5 → End ℂ V}

theorem Turns.self (hL : Turns L) (i : Fin 5) : L i i = 0 := self_eq_neg.1 (hL.anti i i)

theorem expand (hL : Turns L) (p q : Fin 5) : L p q = ∑ c, (co p q c : ℂ) • X L c := by
  have h := hL.self
  fin_cases p <;> fin_cases q <;> simp [Fin.sum_univ_succ, co, d, P, X, h] <;> exact hL.anti _ _

theorem rel_X (hL : Turns L) (a b : Fin 10) : X L a * X L b - X L b * X L a = I • ∑ c, f a b c • X L c := by
  rw [X, X, hL.rel, expand hL (P a).1 (P b).2, expand hL (P a).2 (P b).2, expand hL (P a).1 (P b).1, expand hL (P a).2 (P b).1]
  congr 1
  simp only [smul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  refine sum_congr rfl fun c _ => ?_
  simp only [f, fz]; push_cast; module

/-- `G` satisfies the rule of SU(2). -/
theorem rule (hL : Turns L) : Size.Rule (A L) := by
  refine ⟨?_, ?_, ?_⟩
  · simpa [A, d] using hL.rel 0 1 1 2
  · have h := hL.rel 1 2 0 2; rw [hL.anti 1 0] at h; simpa [A, d] using h
  · have h := hL.rel 0 2 0 1; rw [hL.anti 2 1] at h; simpa [A, d] using h

/-- A character of `W` with the space `U` and the number `ν` of the stretch. -/
structure Character (L : Fin 5 → Fin 5 → End ℂ V) (U : Submodule ℂ V) (ν : ℂ) : Prop where
  turns : Turns L
  kept : ∀ i, ∀ v ∈ U, A L i v ∈ U
  irreducible : Size.NoCommon (Size.on (A L) U kept)
  flat : ∀ i : Fin 5, i < 3 → ∀ v ∈ U, L i 3 v = I • L i 4 v
  stretch : ∀ v ∈ U, L 3 4 v = -((3 / 2 + I * ν) • v)
  whole : ∀ W : Submodule ℂ V, (∀ i j, ∀ v ∈ W, L i j v ∈ W) → U ≤ W → W = ⊤

variable {U : Submodule ℂ V} {ν : ℂ}

/-- The three flat directions commute with each other. -/
theorem flat_comm (hL : Turns L) {i j : Fin 5} (hi : i < 3) (hj : j < 3) :
    (L i 3 - I • L i 4) * (L j 3 - I • L j 4) = (L j 3 - I • L j 4) * (L i 3 - I • L i 4) := by
  have h33 := hL.rel i 3 j 3; have h34 := hL.rel i 3 j 4; have h43 := hL.rel i 4 j 3; have h44 := hL.rel i 4 j 4
  have a : (3 : Fin 5) ≠ j := hj.ne'
  have b : i ≠ 3 := hi.ne
  have c : (4 : Fin 5) ≠ j := (hj.trans (by decide)).ne'
  have e : i ≠ 4 := (hi.trans (by decide)).ne
  simp only [d, a, b, c, e, if_false, Int.cast_zero, zero_smul, show (3 : Fin 5) ≠ 4 by decide, show (4 : Fin 5) ≠ 3 by decide, if_true, Int.cast_one, one_smul,
    zero_sub, sub_zero, add_zero, neg_zero, hL.self, hL.anti 4 3, smul_neg, sub_neg_eq_add, zero_add] at h33 h34 h43 h44
  rw [← sub_eq_zero]
  calc _ = (L i 3 * L j 3 - L j 3 * L i 3) - I • (L i 3 * L j 4 - L j 4 * L i 3) - I • (L i 4 * L j 3 - L j 3 * L i 4)
        + (I * I) • (L i 4 * L j 4 - L j 4 * L i 4) := by
          simp only [sub_mul, mul_sub, smul_mul_assoc, mul_smul_comm, smul_smul, smul_sub]; abel
    _ = 0 := by rw [h33, h34, h43, h44, I_mul_I]; module

/-- The sum of the squares on `U`. -/
theorem casimir_on (h : Character L U ν) [FiniteDimensional ℂ U] [Nontrivial U] {v : V} (hv : v ∈ U) :
    (∑ a, X L a * X L a) v = ((finrank ℂ U : ℂ) ^ 2 / 4 - ν ^ 2 - 5 / 2) • v := by
  have hL := h.turns
  obtain ⟨n, -, hd, -, -, -, -, -, hsq⟩ := Size.highest (Size.rule_on h.kept (rule hL)) h.irreducible
  have h1 : L 0 1 (L 0 1 v) + L 1 2 (L 1 2 v) + L 0 2 (L 0 2 v) = ((n : ℂ) / 2 * ((n : ℂ) / 2 + 1)) • v := by
    have := congrArg Subtype.val (hsq ⟨v, hv⟩)
    rw [Size.square_apply] at this; exact this
  have h2 : ∀ i : Fin 5, i < 3 → L i 3 (L i 3 v) + L i 4 (L i 4 v) = L 3 4 v := fun i hi => by
    have hr := congrArg (fun S : End ℂ V => S v) (hL.rel i 3 i 4)
    have b : (3 : Fin 5) ≠ i := hi.ne'
    have e : i ≠ 4 := (hi.trans (by decide)).ne
    simp only [d, b, e, if_false, Int.cast_zero, zero_smul, show (3 : Fin 5) ≠ 4 by decide, if_true, Int.cast_one, one_smul, zero_sub, sub_zero, add_zero,
      LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply, LinearMap.neg_apply] at hr
    have h3 : L i 3 (L i 4 v) = L i 4 (L i 3 v) - I • L 3 4 v := by rw [← sub_eq_iff_eq_add'.1 hr]; module
    rw [h.flat i hi v hv, map_smul, h3, h.flat i hi v hv, map_smul, smul_sub, smul_smul, smul_smul, I_mul_I]; module
  have hs : (∑ a, X L a * X L a) v = (L 0 1 (L 0 1 v) + L 1 2 (L 1 2 v) + L 0 2 (L 0 2 v)) + L 3 4 (L 3 4 v) +
      ((L 0 3 (L 0 3 v) + L 0 4 (L 0 4 v)) + (L 1 3 (L 1 3 v) + L 1 4 (L 1 4 v)) + (L 2 3 (L 2 3 v) + L 2 4 (L 2 4 v))) := by
    simp only [LinearMap.sum_apply, mul_apply_eq_comp, Fin.sum_univ_succ, X, P]; simp; abel
  rw [hs, h1, h2 0 (by decide), h2 1 (by decide), h2 2 (by decide), h.stretch v hv, map_neg, map_smul, h.stretch v hv, hd]
  push_cast
  have hI : (3 / 2 + I * ν) * (3 / 2 + I * ν) = 9 / 4 + 3 * I * ν - ν ^ 2 := by ring_nf; rw [I_sq]; ring
  rw [smul_neg, neg_neg, smul_smul, hI]; module

/-- The sum of the squares is one number on the whole character. -/
theorem casimir (h : Character L U ν) [FiniteDimensional ℂ U] [Nontrivial U] :
    ∑ a, X L a * X L a = ((finrank ℂ U : ℂ) ^ 2 / 4 - ν ^ 2 - 5 / 2) • (1 : End ℂ V) := by
  set k : ℂ := (finrank ℂ U : ℂ) ^ 2 / 4 - ν ^ 2 - 5 / 2
  have hcX : ∀ b v, (∑ a, X L a * X L a) (X L b v) = X L b ((∑ a, X L a * X L a) v) := fun b v =>
    congrArg (fun S : End ℂ V => S v) (EveryW.casimir_comm group (rel_X h.turns) b)
  have hc : ∀ i j v, (∑ a, X L a * X L a) (L i j v) = L i j ((∑ a, X L a * X L a) v) := fun i j v => by
    rw [expand h.turns i j]
    simp only [LinearMap.sum_apply (s := univ) (fun c => (co i j c : ℂ) • X L c), LinearMap.smul_apply, map_sum, map_smul, hcX]
  have hW := h.whole (LinearMap.ker (∑ a, X L a * X L a - k • (1 : End ℂ V))) (fun i j v hv => by
      rw [LinearMap.mem_ker, LinearMap.sub_apply, LinearMap.smul_apply, one_apply_eq_self, sub_eq_zero] at hv ⊢
      rw [hc, hv, map_smul]) (fun v hv => by
      rw [LinearMap.mem_ker, LinearMap.sub_apply, LinearMap.smul_apply, one_apply_eq_self, casimir_on h hv, sub_self])
  exact sub_eq_zero.1 (LinearMap.ker_eq_top.1 hW)

/-! ### `D` -/

/-- Ten directions of length 1. -/
noncomputable abbrev form : QuadraticForm ℂ (Fin 10 → ℂ) := QuadraticMap.weightedSumSquares ℂ fun _ : Fin 10 => (1 : ℂ)

/-- The algebra in which `D` lives. -/
abbrev Alg (V : Type*) [NormedAddCommGroup V] [InnerProductSpace ℂ V] := CliffordAlgebra form ⊗[ℂ] End ℂ V

/-- One `e` for each direction of `W`. -/
noncomputable def e (a : Fin 10) : Alg V := CliffordAlgebra.ι form (Pi.single a 1) ⊗ₜ 1

theorem e_e (a b : Fin 10) : (e a * e b + e b * e a : Alg V) = EveryW.δ a b • 1 := by
  rw [e, e, Algebra.TensorProduct.tmul_mul_tmul, Algebra.TensorProduct.tmul_mul_tmul, ← TensorProduct.add_tmul, CliffordAlgebra.ι_mul_ι_add_swap, mul_one,
    Algebra.algebraMap_eq_smul_one, ← TensorProduct.smul_tmul', Algebra.TensorProduct.one_def]
  congr 1
  simp only [QuadraticMap.polar, QuadraticMap.weightedSumSquares_apply, EveryW.δ, Pi.add_apply, one_smul, Pi.single_apply]
  by_cases h : a = b
  · subst h; simp [Finset.sum_ite_eq', add_mul, mul_add, sum_add_distrib]; norm_num
  · simp [h, add_mul, mul_add, sum_add_distrib, Ne.symm h]

/-- **The one `D` of the 5D conformal algebra.** -/
noncomputable def D (L : Fin 5 → Fin 5 → End ℂ V) : Alg V := EveryW.D f e fun a => 1 ⊗ₜ X L a

/-- **`D² = d²/4 - ν²`.** -/
theorem square (h : Character L U ν) [FiniteDimensional ℂ U] [Nontrivial U] : D L * D L = ((finrank ℂ U : ℂ) ^ 2 / 4 - ν ^ 2) • (1 : Alg V) := by
  have hX : ∀ a b, ((1 ⊗ₜ X L a) * (1 ⊗ₜ X L b) - (1 ⊗ₜ X L b) * (1 ⊗ₜ X L a) : Alg V) = I • ∑ c, f a b c • (1 ⊗ₜ X L c) := fun a b => by
    rw [Algebra.TensorProduct.tmul_mul_tmul, Algebra.TensorProduct.tmul_mul_tmul, ← TensorProduct.tmul_sub, rel_X h.turns, mul_one]
    simp only [TensorProduct.tmul_smul, TensorProduct.tmul_sum]
  have hc : ∀ a b, (e a * (1 ⊗ₜ X L b) : Alg V) = (1 ⊗ₜ X L b) * e a := fun a b => by
    rw [e, Algebra.TensorProduct.tmul_mul_tmul, Algebra.TensorProduct.tmul_mul_tmul]; simp
  have hF : ∑ a, ∑ b, ∑ c, f a b c ^ 2 = 60 := by simp only [f]; exact_mod_cast fz_sum
  rw [D, EveryW.square e_e group hX hc, hF]
  have hC : ∑ a, ((1 ⊗ₜ X L a) * (1 ⊗ₜ X L a) : Alg V) = ((finrank ℂ U : ℂ) ^ 2 / 4 - ν ^ 2 - 5 / 2) • 1 := by
    simp only [Algebra.TensorProduct.tmul_mul_tmul, mul_one]
    rw [← TensorProduct.tmul_sum, casimir h, TensorProduct.tmul_smul, Algebra.TensorProduct.one_def]
  rw [hC, ← add_smul]; congr 1; ring

/-- **The roots are `d/2` and `-d/2`**: `D` has an inverse for every other `ν`. -/
theorem roots (h : Character L U ν) [FiniteDimensional ℂ U] [Nontrivial U] : ¬IsUnit (D L) ↔ ν = finrank ℂ U / 2 ∨ ν = -(finrank ℂ U / 2) := by
  have : Nontrivial (End ℂ V) := by
    obtain ⟨x, hx⟩ := exists_ne (0 : U)
    exact ⟨1, 0, fun h0 => hx (Subtype.ext (congrArg (fun S : End ℂ V => S x) h0))⟩
  have : Nontrivial (Alg V) := inferInstance
  rw [OneD.invertible_iff (square h), not_not, sub_eq_zero, eq_comm, show (finrank ℂ U : ℂ) ^ 2 / 4 = ((finrank ℂ U : ℂ) / 2) ^ 2 by ring, sq_eq_sq_iff_eq_or_eq_neg]

/-- **The gap**: no root is smaller than `1/2`. -/
theorem smallest (h : Character L U ν) [FiniteDimensional ℂ U] [Nontrivial U] (h0 : ¬IsUnit (D L)) : 1 / 2 ≤ ‖ν‖ := by
  have hd : (1 : ℝ) ≤ finrank ℂ U := by exact_mod_cast finrank_pos (R := ℂ) (M := U)
  have hn : ‖(finrank ℂ U : ℂ) / 2‖ = finrank ℂ U / 2 := by rw [norm_div, Complex.norm_natCast]; norm_num
  rcases (roots h).1 h0 with h1 | h1
  · rw [h1, hn]; linarith
  · rw [h1, norm_neg, hn]; linarith

end FiveD
