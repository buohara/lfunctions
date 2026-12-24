import Harmonic
import Gaussian
import Mathlib.Analysis.Complex.Isometry

/-!
# The two sides joined, for the square

`f t = ∑ z⁴ exp(-2πt|z|²)` over the whole numbers `z = a + b i`.
-/

open Module Complex MeasureTheory Lattice
open scoped Real

namespace Square

local notation "ℤi" => GaussianInt

/-- The wave built from the numbers. -/
noncomputable def f (t : ℝ) : ℂ := ∑' z : ℤi, (z : ℂ) ^ 4 * cexp (-(2 * π * t * z.norm))

/-- The square lattice is its own dual. -/
lemma isDual : IsDual basisOneI basisOneI := by
  intro i j
  fin_cases i <;> fin_cases j <;> simp [Complex.inner]

noncomputable def e : (Fin 2 → ℤ) ≃ ℤi where
  toFun n := ⟨n 0, n 1⟩
  invFun z := ![z.re, z.im]
  left_inv n := by funext i; fin_cases i <;> rfl
  right_inv z := rfl

lemma pt_eq (n : Fin 2 → ℤ) : pt basisOneI n = (e n : ℂ) := by
  have h : (e n : ℂ) = n 0 + n 1 * I := GaussianInt.toComplex_def' _ _
  rw [h]; simp [pt, Fin.sum_univ_two]

lemma form_eq (v : ℂ) : form 1 I v = v := by
  simp only [form, Complex.inner, map_one, conj_I]
  apply Complex.ext <;> simp

lemma null : Null (1 : ℂ) I := ⟨by simp [Complex.inner], by simp [Complex.inner]⟩

lemma cell_eq : cell basisOneI = 1 := by
  have h := orthonormalBasisOneI.volume_parallelepiped
  rw [cell, ← toBasis_orthonormalBasisOneI, OrthonormalBasis.coe_toBasis, Measure.real, h]; simp

lemma gauss_eq (s : ℝ) (z : ℤi) : gauss (2 * π * s) (z : ℂ) = cexp (-(2 * π * s * z.norm)) := by
  rw [gauss]; congr 1
  have : ((‖(z : ℂ)‖ : ℝ) : ℂ) ^ 2 = z.norm := by
    rw [GaussianInt.intCast_complex_norm, normSq_eq_norm_sq]; push_cast; rfl
  rw [this]; push_cast; ring

lemma f_eq (s : ℝ) : f s = ∑' n : Fin 2 → ℤ, form 1 I (pt basisOneI n) ^ 4 * gauss (2 * π * s) (pt basisOneI n) := by
  rw [f, ← e.tsum_eq]
  exact tsum_congr fun n => by rw [form_eq, pt_eq, gauss_eq]

/-- **The wave side**: the mirror symmetry of `f`. -/
theorem mirror {t : ℝ} (ht : 0 < t) : f (1 / (4 * t)) = (2 * t) ^ 5 * f t := by
  have hπ := Real.pi_pos
  have h := heat_P isDual (J := Unit) (u := fun _ => 1) (w := fun _ => I) (fun _ => null) (fun _ => 1) 4
    (P := fun v => form 1 I v ^ 4) (fun v => by simp) (t := t / (2 * π)) (by positivity) 0
  have h1 : 1 / (4 * (t / (2 * π))) = 2 * π * (1 / (4 * t)) := by field_simp
  have h2 : 4 * π ^ 2 * (t / (2 * π)) = 2 * π * t := by field_simp; ring
  have h3 : (4 * π * ((t / (2 * π) : ℝ) : ℂ)) = 2 * t := by
    push_cast; have : (π : ℂ) ≠ 0 := ofReal_ne_zero.2 hπ.ne'
    field_simp; ring
  have h4 : (4 * π * I * ((t / (2 * π) : ℝ) : ℂ)) = I * (2 * t) := by rw [← h3]; ring
  rw [h1, h2, h3, h4, cell_eq, show finrank ℝ ℂ = 2 by rw [finrank_eq_card_basis basisOneI]; rfl] at h
  simp only [zero_add, inner_zero_right, ofReal_zero, mul_zero, Complex.exp_zero, mul_one, ofReal_one, one_mul] at h
  rw [f_eq, f_eq, h]
  have h5 : ((2 : ℕ) : ℂ) / 2 = 1 := by norm_num
  rw [h5, cpow_one]
  have h6 : (-(I * (2 * t : ℂ))) ^ 4 = (2 * t) ^ 4 := by
    have : I ^ 4 = 1 := I_pow_four
    linear_combination (2 * t : ℂ) ^ 4 * this
  rw [h6]; ring

/-- **The number side of the same `f`**: its coefficient at `n` is `A n`, which Frobenius decides. -/
theorem coefficients {t : ℝ} (ht : 0 < t) :
    f t = ∑' n : ℕ, (Gaussian.A n : ℂ) * cexp (-(2 * π * t * n)) := by
  have hs : Summable fun z : ℤi => (z : ℂ) ^ 4 * cexp (-(2 * π * t * z.norm)) := by
    rw [← e.summable_iff]
    have ht' : 0 < 1 / (4 * t) := by positivity
    have h := (heat_ride isDual null (t := 1 / (8 * π * t)) (by have := Real.pi_pos; positivity) 4 0).1
    refine h.congr fun n => ?_
    have h1 : 1 / (4 * (1 / (8 * π * t))) = 2 * π * t := by have := Real.pi_pos; field_simp; ring
    rw [h1, zero_add, ride, form_eq, pt_eq, gauss_eq]; rfl
  let g : ℤi → ℕ := fun z => z.norm.natAbs
  have hsig := hs.hasSum.tsum_fiberwise g
  rw [f, ← hsig.tsum_eq]
  refine tsum_congr fun n => ?_
  have hmem : ∀ z : ℤi, z ∈ Gaussian.S n ↔ z ∈ g ⁻¹' {n} := by
    intro z
    rw [Gaussian.mem_S, Set.mem_preimage, Set.mem_singleton_iff]
    have := GaussianInt.norm_nonneg z
    simp only [g]; omega
  have hset : g ⁻¹' {n} = (Gaussian.S n : Set ℤi) := by ext z; exact (hmem z).symm
  rw [hset, Finset.tsum_subtype' (Gaussian.S n) fun z : ℤi => (z : ℂ) ^ 4 * cexp (-(2 * π * t * z.norm))]
  rw [Gaussian.A, map_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun z hz => ?_
  rw [map_pow, Gaussian.mem_S.1 hz]; push_cast; rfl

/-- **One function, both sides.**  `f` has the mirror symmetry of a wave; its coefficients multiply over coprime norms,
vanish at the primes where Frobenius swaps `i` and `-i`, and are `π⁴ + π̄⁴` at the primes `p = π π̄` where it keeps them. -/
theorem one_operator_two_sides :
    (∀ t : ℝ, 0 < t → f (1 / (4 * t)) = (2 * t) ^ 5 * f t) ∧
    (∀ t : ℝ, 0 < t → f t = ∑' n : ℕ, (Gaussian.A n : ℂ) * cexp (-(2 * π * t * n))) ∧
    (∀ m n : ℕ, m ≠ 0 → m.Coprime n → Gaussian.A m * Gaussian.A n = 4 * Gaussian.A (m * n)) ∧
    (∀ p : ℕ, p % 4 = 3 → Gaussian.A p = 0) ∧
    (∀ p : ℕ, p.Prime → p % 4 = 1 → ∃ ϖ : ℤi, ϖ * star ϖ = p ∧ Gaussian.A p = 4 * (ϖ ^ 4 + star ϖ ^ 4)) :=
  ⟨fun _ ht => mirror ht, fun _ ht => coefficients ht, fun _ _ hm hmn => Gaussian.A_mul hm hmn,
    fun _ h => Gaussian.A_swap h, fun p hp h => have := Fact.mk hp; Gaussian.A_keep h⟩

end Square


