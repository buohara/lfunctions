import LatticeHeat
import Mathlib.Analysis.Fourier.FourierTransformDeriv

/-!
# A solution of `∇²P = 0` riding on the two lattices

`ℓ(v) = ⟪u, v⟫ + I ⟪w, v⟫` with `‖u‖ = ‖w‖` and `⟪u, w⟫ = 0` is a linear form of square zero, so `ℓ ^ k` solves `∇²P = 0`.
-/

open MeasureTheory Set Filter Topology Module Complex
open scoped Real FourierTransform

set_option linter.unusedSectionVars false

namespace Lattice

variable {ι : Type*} [Fintype ι] {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V]

local notation "⟪" x ", " y "⟫" => inner ℝ x y

/-- The linear form. -/
noncomputable def form (u w v : V) : ℂ := (⟪u, v⟫ : ℂ) + I * (⟪w, v⟫ : ℂ)

/-- Its square is zero. -/
structure Null (u w : V) : Prop where
  norm_eq : ⟪u, u⟫ = ⟪w, w⟫
  orth : ⟪u, w⟫ = 0

lemma form_null {u w : V} (h : Null u w) : form u w u + I * form u w w = 0 := by
  simp only [form, real_inner_comm u w, h.orth, h.norm_eq, ofReal_zero]
  linear_combination (⟪w, w⟫ : ℂ) * I_sq

lemma form_add (u w x y : V) : form u w (x + y) = form u w x + form u w y := by
  simp only [form, inner_add_right]; push_cast; ring

lemma form_smul (u w x : V) (s : ℝ) : form u w (s • x) = s * form u w x := by
  simp only [form, real_inner_smul_right]; push_cast; ring

lemma continuous_form (u w : V) : Continuous (form u w) := by unfold form; fun_prop

lemma norm_form_le (u w v : V) : ‖form u w v‖ ≤ (‖u‖ + ‖w‖) * ‖v‖ := by
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, norm_I, one_mul, norm_real, norm_real, add_mul]
  exact add_le_add (norm_inner_le_norm u v) (norm_inner_le_norm w v)

/-- The Gaussian, and the form riding on it. -/
noncomputable def gauss (a : ℝ) (v : V) : ℂ := cexp (-(a : ℂ) * ‖v‖ ^ 2)
noncomputable def ride (u w : V) (a : ℝ) (k : ℕ) (v : V) : ℂ := form u w v ^ k * gauss a v

lemma norm_gauss (a : ℝ) (v : V) : ‖gauss a v‖ = Real.exp (-a * ‖v‖ ^ 2) := by
  have : gauss a v = ((Real.exp (-a * ‖v‖ ^ 2) : ℝ) : ℂ) := by simp only [gauss]; push_cast; rfl
  rw [this, norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]

lemma pow_mul_exp_le {a : ℝ} (ha : 0 < a) (j : ℕ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ r : ℝ, 0 ≤ r → r ^ j * Real.exp (-a * r ^ 2) ≤ C * Real.exp (-(a / 2) * r ^ 2) := by
  refine ⟨1 + j.factorial / (a / 2) ^ j, by positivity, fun r hr => ?_⟩
  have h1 := Real.pow_div_factorial_le_exp (a / 2 * r ^ 2) (by positivity) j
  have h2 : r ^ j ≤ 1 + (r ^ 2) ^ j := by
    rw [← pow_mul, mul_comm, pow_mul]; nlinarith [sq_nonneg (r ^ j - 1)]
  have h3 : (1 : ℝ) ≤ Real.exp (a / 2 * r ^ 2) := Real.one_le_exp (by positivity)
  have h4 : (r ^ 2) ^ j ≤ j.factorial / (a / 2) ^ j * Real.exp (a / 2 * r ^ 2) := by
    rw [mul_pow] at h1
    rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
    rw [div_le_iff₀ (by positivity)] at h1
    linarith
  have h5 : r ^ j ≤ (1 + j.factorial / (a / 2) ^ j) * Real.exp (a / 2 * r ^ 2) := by linarith
  calc r ^ j * Real.exp (-a * r ^ 2) ≤ _ := mul_le_mul_of_nonneg_right h5 (Real.exp_pos _).le
    _ = _ := by rw [mul_assoc, ← Real.exp_add]; congr 2; ring

lemma continuous_gauss (a : ℝ) : Continuous (gauss (V := V) a) := by unfold gauss; fun_prop

lemma continuous_ride (u w : V) (a : ℝ) (k : ℕ) : Continuous (ride u w a k) :=
  ((continuous_form u w).pow k).mul (continuous_gauss a)

lemma integrable_gauss {a : ℝ} (ha : 0 < a) : Integrable (gauss (V := V) a) := by
  refine (GaussianFourier.integrable_cexp_neg_mul_sq_norm_add (b := (a : ℂ)) (by simpa using ha) 0 (0 : V)).congr
    (ae_of_all _ fun v => ?_)
  simp only [gauss, zero_mul, add_zero]

lemma exists_ride_le (u w : V) {a : ℝ} (ha : 0 < a) (k j : ℕ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ v, ‖v‖ ^ j * ‖ride u w a k v‖ ≤ C * Real.exp (-(a / 2) * ‖v‖ ^ 2) := by
  obtain ⟨C, hC, h⟩ := pow_mul_exp_le ha (j + k)
  refine ⟨(‖u‖ + ‖w‖) ^ k * C, by positivity, fun v => ?_⟩
  rw [ride, norm_mul, norm_pow, norm_gauss]
  have h1 := pow_le_pow_left₀ (norm_nonneg _) (norm_form_le u w v) k
  have h2 := h ‖v‖ (norm_nonneg _)
  calc ‖v‖ ^ j * (‖form u w v‖ ^ k * Real.exp (-a * ‖v‖ ^ 2))
      ≤ ‖v‖ ^ j * (((‖u‖ + ‖w‖) * ‖v‖) ^ k * Real.exp (-a * ‖v‖ ^ 2)) := by gcongr
    _ = (‖u‖ + ‖w‖) ^ k * (‖v‖ ^ (j + k) * Real.exp (-a * ‖v‖ ^ 2)) := by rw [mul_pow, pow_add]; ring
    _ ≤ (‖u‖ + ‖w‖) ^ k * (C * Real.exp (-(a / 2) * ‖v‖ ^ 2)) := by gcongr
    _ = _ := by ring

lemma integrable_pow_ride (u w : V) {a : ℝ} (ha : 0 < a) (k j : ℕ) :
    Integrable fun v => ‖v‖ ^ j * ‖ride u w a k v‖ := by
  obtain ⟨C, -, h⟩ := exists_ride_le u w ha k j
  refine ((integrable_gauss (V := V) (half_pos ha)).norm.const_mul C).mono'
    ((continuous_norm.pow j).mul (continuous_ride u w a k).norm).aestronglyMeasurable (ae_of_all _ fun v => ?_)
  rw [Real.norm_of_nonneg (by positivity), norm_gauss]; exact h v

lemma integrable_ride (u w : V) {a : ℝ} (ha : 0 < a) (k : ℕ) : Integrable (ride u w a k) := by
  have := integrable_pow_ride u w ha k 0
  simp only [pow_zero, one_mul] at this
  exact (integrable_norm_iff (continuous_ride u w a k).aestronglyMeasurable).1 this

lemma integrable_inner_ride (u w e : V) {a : ℝ} (ha : 0 < a) (k : ℕ) :
    Integrable fun v => (⟪e, v⟫ : ℂ) * ride u w a k v := by
  have := (integrable_pow_ride u w ha k 1).const_mul ‖e‖
  refine this.mono' (Continuous.aestronglyMeasurable (by have := continuous_ride u w a k; fun_prop))
    (ae_of_all _ fun v => ?_)
  rw [norm_mul, norm_real, pow_one, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (norm_inner_le_norm e v) (norm_nonneg _)

/-- The derivative of the Fourier transform along `e` brings down `⟪e, v⟫`. -/
lemma hasDerivAt_fourier_ride (u w e x : V) {a : ℝ} (ha : 0 < a) (k : ℕ) :
    HasDerivAt (fun s : ℝ => 𝓕 (ride u w a k) (x + s • e))
      (-(2 * π * I) * 𝓕 (fun v => (⟪e, v⟫ : ℂ) * ride u w a k v) x) 0 := by
  have hi := integrable_ride u w ha k
  have hi' : Integrable fun v => ‖v‖ * ‖ride u w a k v‖ := by simpa using integrable_pow_ride u w ha k 1
  have h := Real.hasFDerivAt_fourier hi hi' (x + (0 : ℝ) • e)
  have hl : HasDerivAt (fun s : ℝ => x + s • e) e 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const e).const_add x
  have h2 := h.comp_hasDerivAt (0 : ℝ) hl
  refine HasDerivAt.congr_deriv h2 ?_
  symm
  rw [zero_smul, add_zero, Real.fourier_continuousLinearMap_apply]
  · simp only [Real.fourier_eq', smul_eq_mul]
    rw [← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun v => ?_)
    simp only [VectorFourier.fourierSMulRight_apply, real_smul, smul_eq_mul]
    have hv : innerSL ℝ v e = ⟪e, v⟫ := real_inner_comm e v
    rw [hv]; ring
  · refine (hi'.const_mul (2 * π * ‖innerSL ℝ (E := V)‖)).mono' (hi.aestronglyMeasurable.fourierSMulRight)
      (ae_of_all _ fun v => ?_)
    rw [← mul_assoc]; exact VectorFourier.norm_fourierSMulRight_le _ _ v

/-- **The Fourier transform hands `P` back.**  With `a = 1/(4t)`: the transform of `ℓ^k` on a Gaussian is
`(-4πi t)^k ℓ^k` on the transformed Gaussian. -/
theorem fourier_ride {u w : V} (h : Null u w) {t : ℝ} (ht : 0 < t) (k : ℕ) (x : V) :
    𝓕 (ride u w (1 / (4 * t)) k) x =
      (4 * π * t : ℂ) ^ (finrank ℝ V / 2 : ℂ) * (-(4 * π * I * t)) ^ k * form u w x ^ k *
        gauss (4 * π ^ 2 * t) x := by
  have ha : 0 < 1 / (4 * t) := by positivity
  have htc : (t : ℂ) ≠ 0 := ofReal_ne_zero.2 ht.ne'
  have hπ : (π : ℂ) ≠ 0 := ofReal_ne_zero.2 Real.pi_ne_zero
  induction k generalizing x with
  | zero =>
    have : ride u w (1 / (4 * t)) 0 = fun v => cexp (-((1 / (4 * t) : ℝ) : ℂ) * ‖v‖ ^ 2) := by
      funext v; simp only [ride, gauss, pow_zero, one_mul]
    rw [this, fourier_gaussian_innerProductSpace (by simpa using ht)]
    have e1 : (π : ℂ) / ((1 / (4 * t) : ℝ) : ℂ) = 4 * π * t := by push_cast; field_simp
    rw [e1, pow_zero, pow_zero, mul_one, mul_one, gauss]
    congr 2; push_cast; field_simp
  | succ k ih =>
    set K : ℂ := (4 * π * t : ℂ) ^ (finrank ℝ V / 2 : ℂ)
    set c : ℂ := -(4 * π * I * t)
    -- the derivative of the closed form along e
    have hcl : ∀ e : V, HasDerivAt (fun s : ℝ => 𝓕 (ride u w (1 / (4 * t)) k) (x + s • e))
        (K * c ^ k * (k * form u w x ^ (k - 1) * form u w e * gauss (4 * π ^ 2 * t) x +
          form u w x ^ k * (gauss (4 * π ^ 2 * t) x * (-(8 * π ^ 2 * t) * ⟪x, e⟫)))) 0 := by
      intro e
      have hf : HasDerivAt (fun s : ℝ => form u w (x + s • e)) (form u w e) 0 := by
        have h1 : HasDerivAt (fun s : ℝ => form u w x + (s : ℂ) * form u w e) (form u w e) 0 := by
          simpa using ((hasDerivAt_id (0 : ℝ)).ofReal_comp.mul_const (form u w e)).const_add (form u w x)
        refine h1.congr_of_eventuallyEq (Eventually.of_forall fun s => ?_)
        simp only [form_add, form_smul]
      have hn : HasDerivAt (fun s : ℝ => ‖x + s • e‖ ^ 2) (2 * ⟪x, e⟫) 0 := by
        have hl : HasDerivAt (fun s : ℝ => x + s • e) e 0 := by
          simpa using ((hasDerivAt_id (0 : ℝ)).smul_const e).const_add x
        simpa using hl.norm_sq
      have hg : HasDerivAt (fun s : ℝ => gauss (4 * π ^ 2 * t) (x + s • e))
          (gauss (4 * π ^ 2 * t) x * (-(8 * π ^ 2 * t) * ⟪x, e⟫)) 0 := by
        have h1 := (hn.ofReal_comp.const_mul (-((4 * π ^ 2 * t : ℝ) : ℂ))).cexp
        simp only [zero_smul, add_zero] at h1
        refine (h1.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun s => ?_)
        · simp only [gauss]; push_cast; ring
        · simp only [gauss]; push_cast; rfl
      have hp := ((hf.pow k).mul hg).const_mul (K * c ^ k)
      simp only [zero_smul, add_zero, Pi.pow_apply] at hp
      refine hp.congr_of_eventuallyEq (Eventually.of_forall fun s => ?_)
      simp only [ih, Pi.mul_apply, Pi.pow_apply]; ring
    have key : ∀ e : V, -(2 * π * I) * 𝓕 (fun v => (⟪e, v⟫ : ℂ) * ride u w (1 / (4 * t)) k v) x = _ :=
      fun e => (hasDerivAt_fourier_ride u w e x ha k).unique (hcl e)
    have hs : 𝓕 (ride u w (1 / (4 * t)) (k + 1)) x =
        𝓕 (fun v => (⟪u, v⟫ : ℂ) * ride u w (1 / (4 * t)) k v) x +
          I * 𝓕 (fun v => (⟪w, v⟫ : ℂ) * ride u w (1 / (4 * t)) k v) x := by
      have i1 := (Real.fourierIntegral_convergent_iff x).2 (integrable_inner_ride u w u ha k)
      have i2 := (Real.fourierIntegral_convergent_iff x).2 (integrable_inner_ride u w w ha k)
      simp only [Real.fourier_eq]
      rw [← integral_const_mul, ← integral_add i1 (i2.const_mul I)]
      refine integral_congr_ae (ae_of_all _ fun v => ?_)
      simp only [ride, form, Circle.smul_def, smul_eq_mul]; ring
    have k1 := key u
    have k2 := key w
    have hn := form_null h
    have hx : (⟪x, u⟫ : ℂ) + I * ⟪x, w⟫ = form u w x := by
      simp only [form, real_inner_comm]
    have hne : -(2 * π * I : ℂ) ≠ 0 := neg_ne_zero.2 two_pi_I_ne_zero
    refine mul_left_cancel₀ hne ?_
    rw [hs]
    have hc : -(2 * π * I : ℂ) * c = -(8 * π ^ 2 * t) := by
      simp only [c]; linear_combination (8 * π ^ 2 * t : ℂ) * I_sq
    rw [pow_succ, pow_succ]
    linear_combination k1 + I * k2 + (K * c ^ k * (k * form u w x ^ (k - 1) * gauss (4 * π ^ 2 * t) x)) * hn +
      (K * c ^ k * form u w x ^ k * gauss (4 * π ^ 2 * t) x * (-(8 * π ^ 2 * t))) * hx -
      (K * c ^ k * form u w x ^ k * form u w x * gauss (4 * π ^ 2 * t) x) * hc

/-- Both sums converge, and they agree, for one form. -/
theorem heat_ride {c b : Basis ι ℝ V} (hd : IsDual c b) {u w : V} (h : Null u w) {t : ℝ} (ht : 0 < t) (k : ℕ) (x : V) :
    (Summable fun n : ι → ℤ => ride u w (1 / (4 * t)) k (x + pt b n)) ∧
    (Summable fun m : ι → ℤ => 𝓕 (ride u w (1 / (4 * t)) k) (pt c m) * cexp (2 * π * I * ⟪pt c m, x⟫)) ∧
    (cell b : ℂ) * ∑' n : ι → ℤ, ride u w (1 / (4 * t)) k (x + pt b n) =
      ∑' m : ι → ℤ, 𝓕 (ride u w (1 / (4 * t)) k) (pt c m) * cexp (2 * π * I * ⟪pt c m, x⟫) := by
  set a : ℝ := 1 / (4 * t) with ha'
  have ha : 0 < a := by positivity
  have hloc : ∀ R : ℝ, ∃ v : (ι → ℤ) → ℝ, Summable v ∧ ∀ y, ‖y‖ < R → ∀ n, ‖ride u w a k (y + pt b n)‖ ≤ v n := by
    intro R
    obtain ⟨C, hC, hb⟩ := exists_ride_le u w ha k 0
    refine ⟨_, (summable_gauss b (half_pos (half_pos ha))).mul_left (C * Real.exp (a / 2 * R ^ 2)), fun y hy n => ?_⟩
    have h0 := hb (y + pt b n)
    rw [pow_zero, one_mul] at h0
    refine h0.trans ?_
    rw [mul_assoc, ← Real.exp_add]
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) hC
    have h1 : ‖pt b n‖ ≤ ‖y + pt b n‖ + ‖y‖ := by
      calc ‖pt b n‖ = ‖(y + pt b n) - y‖ := by congr 1; abel
        _ ≤ _ := norm_sub_le _ _
    have h2 : ‖y‖ ^ 2 ≤ R ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hy.le 2
    have h3 : ‖pt b n‖ ^ 2 ≤ 2 * ‖y + pt b n‖ ^ 2 + 2 * ‖y‖ ^ 2 := by
      nlinarith [sq_nonneg (‖y + pt b n‖ - ‖y‖), norm_nonneg (pt b n), pow_le_pow_left₀ (norm_nonneg _) h1 2]
    nlinarith [mul_le_mul_of_nonneg_left h3 ha.le, mul_le_mul_of_nonneg_left h2 ha.le]
  have hsF : Summable fun m : ι → ℤ => 𝓕 (ride u w a k) (pt c m) := by
    have hB : 0 < 4 * π ^ 2 * t := by positivity
    obtain ⟨C, hC, hb⟩ := exists_ride_le u w hB k 0
    have h1 : Summable fun m : ι → ℤ => ride u w (4 * π ^ 2 * t) k (pt c m) := by
      refine Summable.of_norm_bounded ((summable_gauss c (half_pos hB)).mul_left C) fun m => ?_
      simpa using hb (pt c m)
    refine (h1.mul_left ((4 * π * t : ℂ) ^ (finrank ℝ V / 2 : ℂ) * (-(4 * π * I * t)) ^ k)).congr fun m => ?_
    rw [ha', fourier_ride h ht, ride]; ring
  refine ⟨?_, ?_, poisson_lattice hd (continuous_ride u w a k) (integrable_ride u w ha k) hloc hsF x⟩
  · obtain ⟨v, hv, hb⟩ := hloc (‖x‖ + 1)
    exact Summable.of_norm_bounded hv fun n => hb x (by linarith) n
  · refine Summable.of_norm ?_
    refine hsF.norm.congr fun m => ?_
    have : 2 * π * I * (⟪pt c m, x⟫ : ℂ) = ((2 * π * ⟪pt c m, x⟫ : ℝ) : ℂ) * I := by push_cast; ring
    rw [norm_mul, this, norm_exp_ofReal_mul_I, mul_one]

/-- **Characters and cocharacters with `P` riding on both.**  `P = ∑ q ℓ^k` over finitely many forms of square zero.
Left: the cocharacters, a Gaussian in the length of the closed path.  Right: the characters with their energies. -/
theorem heat_P {c b : Basis ι ℝ V} (hd : IsDual c b) {J : Type*} [Fintype J] {u w : J → V} (h : ∀ j, Null (u j) (w j))
    (q : J → ℂ) (k : ℕ) {P : V → ℂ} (hP : ∀ v, P v = ∑ j, q j * form (u j) (w j) v ^ k) {t : ℝ} (ht : 0 < t) (x : V) :
    (cell b : ℂ) * ∑' n : ι → ℤ, P (x + pt b n) * gauss (1 / (4 * t)) (x + pt b n) =
      (4 * π * t : ℂ) ^ (finrank ℝ V / 2 : ℂ) * (-(4 * π * I * t)) ^ k *
        ∑' m : ι → ℤ, P (pt c m) * gauss (4 * π ^ 2 * t) (pt c m) * cexp (2 * π * I * ⟪pt c m, x⟫) := by
  have H := fun j => heat_ride hd (h j) ht k x
  have L : ∑' n : ι → ℤ, P (x + pt b n) * gauss (1 / (4 * t)) (x + pt b n) =
      ∑ j, q j * ∑' n : ι → ℤ, ride (u j) (w j) (1 / (4 * t)) k (x + pt b n) := by
    simp_rw [← tsum_mul_left]
    rw [← Summable.tsum_finsetSum fun j _ => (H j).1.mul_left (q j)]
    refine tsum_congr fun n => ?_
    rw [hP, Finset.sum_mul]
    exact Finset.sum_congr rfl fun j _ => by rw [ride]; ring
  rw [L, Finset.mul_sum]
  have e : ∀ j, (cell b : ℂ) * (q j * ∑' n : ι → ℤ, ride (u j) (w j) (1 / (4 * t)) k (x + pt b n)) =
      ∑' m : ι → ℤ, q j * (𝓕 (ride (u j) (w j) (1 / (4 * t)) k) (pt c m) * cexp (2 * π * I * ⟪pt c m, x⟫)) := by
    intro j; rw [mul_left_comm, (H j).2.2, tsum_mul_left]
  simp_rw [e]
  rw [← Summable.tsum_finsetSum fun j _ => (H j).2.1.mul_left (q j), ← tsum_mul_left]
  refine tsum_congr fun m => ?_
  rw [hP, Finset.sum_mul, Finset.sum_mul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by rw [fourier_ride (h j) ht]; ring

/-- **The square**: `(x + iy)^k` is one such form, so `k⁴` on `Z[i]` is a case. -/
lemma null_of_orthonormal {e₀ e₁ : V} (h0 : ⟪e₀, e₀⟫ = 1) (h1 : ⟪e₁, e₁⟫ = 1) (h01 : ⟪e₀, e₁⟫ = 0) :
    Null e₀ e₁ ∧ Null e₀ (-e₁) :=
  ⟨⟨by rw [h0, h1], h01⟩, ⟨by rw [inner_neg_neg, h0, h1], by rw [inner_neg_right, h01, neg_zero]⟩⟩

/-- **SU(3)**: the product of the three roots `α₁`, `α₂`, `α₁ + α₂` is a sum of two cubes of forms of square zero. -/
theorem su3_roots (e₀ e₁ v : V) :
    let α₁ : V := √2 • e₀
    let α₂ : V := (-(√2 / 2)) • e₀ + (√6 / 2) • e₁
    ((⟪α₁, v⟫ * ⟪α₂, v⟫ * ⟪α₁ + α₂, v⟫ : ℝ) : ℂ) =
      -(√2 / 4 : ℝ) * form e₀ e₁ v ^ 3 + -(√2 / 4 : ℝ) * form e₀ (-e₁) v ^ 3 := by
  intro α₁ α₂
  have h2 : ((√2 : ℝ) : ℂ) ^ 2 = 2 := by rw [← ofReal_pow, Real.sq_sqrt (by norm_num)]; norm_num
  have h6 : ((√6 : ℝ) : ℂ) ^ 2 = 6 := by rw [← ofReal_pow, Real.sq_sqrt (by norm_num)]; norm_num
  simp only [α₁, α₂, form, inner_add_left, real_inner_smul_left, inner_neg_left]
  push_cast
  set X : ℂ := (⟪e₀, v⟫ : ℂ)
  set Y : ℂ := (⟪e₁, v⟫ : ℂ)
  linear_combination (-(√2 : ℂ) * X ^ 3 / 4) * h2 + ((√2 : ℂ) * X * Y ^ 2 / 4) * h6 + (3 * (√2 : ℂ) / 2 * X * Y ^ 2) * I_sq

/-- **SU(3), both lattices**: `heat_P` for the product of the three roots, on any lattice with a dual. -/
theorem heat_su3 {c b : Basis ι ℝ V} (hd : IsDual c b) {e₀ e₁ : V} (h0 : ⟪e₀, e₀⟫ = 1) (h1 : ⟪e₁, e₁⟫ = 1)
    (h01 : ⟪e₀, e₁⟫ = 0) {t : ℝ} (ht : 0 < t) (x : V) :
    let P : V → ℂ := fun v =>
      ((⟪√2 • e₀, v⟫ * ⟪(-(√2 / 2)) • e₀ + (√6 / 2) • e₁, v⟫ * ⟪√2 • e₀ + ((-(√2 / 2)) • e₀ + (√6 / 2) • e₁), v⟫ : ℝ) : ℂ)
    (cell b : ℂ) * ∑' n : ι → ℤ, P (x + pt b n) * gauss (1 / (4 * t)) (x + pt b n) =
      (4 * π * t : ℂ) ^ (finrank ℝ V / 2 : ℂ) * (-(4 * π * I * t)) ^ 3 *
        ∑' m : ι → ℤ, P (pt c m) * gauss (4 * π ^ 2 * t) (pt c m) * cexp (2 * π * I * ⟪pt c m, x⟫) := by
  intro P
  obtain ⟨n1, n2⟩ := null_of_orthonormal h0 h1 h01
  refine heat_P hd (J := Fin 2) (u := fun _ => e₀) (w := ![e₁, -e₁]) (fun j => ?_)
    (fun _ => -(√2 / 4 : ℝ)) 3 (fun v => ?_) ht x
  · fin_cases j
    · exact n1
    · exact n2
  · rw [Fin.sum_univ_two]
    refine (su3_roots e₀ e₁ v).trans ?_
    simp

end Lattice
