import Lattice

open MeasureTheory Set Filter Topology Module
open scoped Real

set_option linter.unusedSectionVars false

namespace Lattice

variable {ι : Type*} [Fintype ι] {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V]

local notation "⟪" x ", " y "⟫" => inner ℝ x y

omit [MeasurableSpace V] [BorelSpace V] in
/-- Gaussians are summable over any lattice. -/
lemma summable_gauss (b : Basis ι ℝ V) {a : ℝ} (ha : 0 < a) :
    Summable fun n : ι → ℤ => Real.exp (-a * ‖pt b n‖ ^ 2) := by
  classical
  let L := Submodule.span ℤ (Set.range b)
  let e : (ι → ℤ) ≃ L := (b.restrictScalars ℤ).equivFun.symm.toEquiv
  have he : ∀ n, ((e n : L) : V) = pt b n := by
    intro n
    simp only [e, LinearEquiv.coe_toEquiv, Basis.equivFun_symm_apply, pt, Submodule.coe_sum, Submodule.coe_smul,
      Basis.restrictScalars_apply]
    exact Finset.sum_congr rfl fun i _ => (Int.cast_smul_eq_zsmul ℝ _ _).symm
  set N := finrank ℤ L + 1
  have hs : Summable fun n : ι → ℤ => ‖pt b n‖⁻¹ ^ (2 * N) := by
    have := (ZLattice.summable_norm_pow_inv L (2 * N) (by omega)).comp_injective e.injective
    refine this.congr fun n => ?_
    simp only [Function.comp_apply, ← he]; rfl
  have h0 : Summable fun n : ι → ℤ => if n = 0 then (1 : ℝ) else 0 :=
    summable_of_ne_finset_zero (s := {0}) fun n hn => by simpa using hn
  refine Summable.of_nonneg_of_le (fun _ => (Real.exp_pos _).le) (fun n => ?_)
    ((hs.mul_left ((N.factorial : ℝ) / a ^ N)).add h0)
  by_cases hn : n = 0
  · subst hn
    have : pt b 0 = 0 := by simp [pt]
    simp only [this, norm_zero, ite_true]
    simp
  · have hp : 0 < ‖pt b n‖ := by
      refine norm_pos_iff.2 fun h => hn ?_
      have : e n = e 0 := Subtype.ext (by rw [he, he, h]; simp [pt])
      exact e.injective this
    rw [ite_eq_right hn, add_zero]
    have h1 := Real.pow_div_factorial_le_exp (a * ‖pt b n‖ ^ 2) (by positivity) N
    rw [neg_mul, Real.exp_neg]
    refine (inv_anti₀ (by positivity) h1).trans (le_of_eq ?_)
    rw [inv_div, mul_pow, ← pow_mul, inv_pow]; field_simp

set_option maxHeartbeats 1600000 in
/-- **Heat on any flat torus.**  On the left, the characters, each damped by its energy `(2π)²‖m‖²`.  On the right, the
cocharacters, a Gaussian in the length of each closed path. -/
theorem heat {c b : Basis ι ℝ V} (h : IsDual c b) {t : ℝ} (ht : 0 < t) (x : V) :
    ∑' m : ι → ℤ, Complex.exp (-(4 * π ^ 2 * t * ‖pt c m‖ ^ 2 : ℝ)) * Complex.exp (2 * π * Complex.I * ⟪pt c m, x⟫) =
      (cell b : ℂ) * (4 * π * t : ℂ) ^ (-(finrank ℝ V / 2 : ℂ)) *
        ∑' n : ι → ℤ, Complex.exp (-(‖x + pt b n‖ ^ 2 / (4 * t) : ℝ)) := by
  set a : ℝ := 1 / (4 * t) with ha'
  have ha : 0 < a := by positivity
  have hac : 0 < (a : ℂ).re := by simpa using ha
  set K : ℂ := (4 * π * t : ℂ) ^ (finrank ℝ V / 2 : ℂ) with hK
  have hbase : (4 * π * t : ℂ) ≠ 0 := by
    have : (4 * π * t : ℂ) = ((4 * π * t : ℝ) : ℂ) := by push_cast; ring
    rw [this]; exact Complex.ofReal_ne_zero.2 (by positivity)
  have hK0 : K ≠ 0 := by rw [hK, Complex.cpow_def_of_ne_zero hbase]; exact Complex.exp_ne_zero _
  have htc : (t : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 ht.ne'
  set f : V → ℂ := fun v => Complex.exp (-(a : ℂ) * ‖v‖ ^ 2) with hf
  have hFT : ∀ w, FourierTransform.fourier f w = K * Complex.exp (-(4 * π ^ 2 * t * ‖w‖ ^ 2 : ℝ)) := by
    intro w
    rw [hf, fourier_gaussian_innerProductSpace hac w]
    have e1 : (π : ℂ) / a = 4 * π * t := by rw [ha']; push_cast; field_simp
    rw [e1, hK]; congr 2; rw [ha']; push_cast; field_simp
  have hnorm : ∀ v, ‖f v‖ = Real.exp (-a * ‖v‖ ^ 2) := by
    intro v
    have : f v = ((Real.exp (-a * ‖v‖ ^ 2) : ℝ) : ℂ) := by simp only [hf]; push_cast; rfl
    rw [this, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
  have hint : Integrable f := by
    refine (GaussianFourier.integrable_cexp_neg_mul_sq_norm_add hac 0 (0 : V)).congr (ae_of_all _ fun v => ?_)
    simp only [hf, zero_mul, add_zero]
  have hloc : ∀ R : ℝ, ∃ u : (ι → ℤ) → ℝ, Summable u ∧ ∀ x, ‖x‖ < R → ∀ n, ‖f (x + pt b n)‖ ≤ u n := by
    intro R
    refine ⟨_, (summable_gauss b (half_pos ha)).mul_left (Real.exp (a * R ^ 2)), fun x hx n => ?_⟩
    rw [hnorm, ← Real.exp_add]
    refine Real.exp_le_exp.2 ?_
    have h1 : ‖pt b n‖ ≤ ‖x + pt b n‖ + ‖x‖ := by
      calc ‖pt b n‖ = ‖(x + pt b n) - x‖ := by congr 1; abel
        _ ≤ _ := norm_sub_le _ _
    have h2 : ‖x‖ ^ 2 ≤ R ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hx.le 2
    have h3 : ‖pt b n‖ ^ 2 ≤ 2 * ‖x + pt b n‖ ^ 2 + 2 * ‖x‖ ^ 2 := by
      nlinarith [sq_nonneg (‖x + pt b n‖ - ‖x‖), norm_nonneg (pt b n), pow_le_pow_left₀ (norm_nonneg _) h1 2]
    nlinarith [mul_le_mul_of_nonneg_left h3 ha.le, mul_le_mul_of_nonneg_left h2 ha.le]
  have hsF : Summable fun m : ι → ℤ => FourierTransform.fourier f (pt c m) := by
    simp_rw [hFT]
    refine Summable.mul_left _ (Summable.of_norm ?_)
    refine (summable_gauss c (a := 4 * π ^ 2 * t) (by positivity)).congr fun m => ?_
    rw [← Complex.ofReal_neg, ← Complex.ofReal_exp, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    congr 1; ring
  have key := poisson_lattice h (by simp only [hf]; fun_prop) hint hloc hsF x
  simp_rw [hFT, mul_assoc K] at key
  rw [tsum_mul_left] at key
  have hfx : ∀ n, f (x + pt b n) = Complex.exp (-(‖x + pt b n‖ ^ 2 / (4 * t) : ℝ)) := by
    intro n; simp only [hf]; congr 1; rw [ha']; push_cast; ring
  simp_rw [hfx] at key
  rw [Complex.cpow_neg, ← hK]
  field_simp
  linear_combination -key

end Lattice

#print axioms Lattice.summable_gauss
#print axioms Lattice.heat
