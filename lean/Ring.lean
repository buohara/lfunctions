import Mathlib.Analysis.SpecialFunctions.Gaussian.PoissonSummation
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Cotangent
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
# The ring: characters and cocharacters

The ring has length 1.  A character is a whole number `k`, with the wave `exp(2πI k x)`.
A cocharacter is a whole number `n`, the closed path `t ↦ n t`, `0 ≤ t ≤ 1`, that winds `n` times.
-/

open Complex Real Filter

namespace Ring

/-- The wave of frequency `z`; it is a character when `z` is a whole number. -/
noncomputable def wave (z x : ℂ) : ℂ := cexp (2 * π * I * z * x)

/-- A wave is unchanged by one turn exactly when its frequency is a whole number. -/
theorem unchanged_iff (z : ℂ) : wave z 1 = 1 ↔ ∃ k : ℤ, z = k := by
  have h : (2 * π * I : ℂ) ≠ 0 := two_pi_I_ne_zero
  rw [wave, mul_one, Complex.exp_eq_one_iff]
  constructor
  · rintro ⟨k, hk⟩; exact ⟨k, mul_left_cancel₀ h (by rw [hk]; ring)⟩
  · rintro ⟨k, rfl⟩; exact ⟨k, by ring⟩

/-- The derivative acts on a wave as multiplication by `2πI z`. -/
theorem hasDerivAt_wave (z x : ℂ) : HasDerivAt (wave z) (2 * π * I * z * wave z x) x := by
  have h : HasDerivAt (fun x : ℂ => 2 * π * I * z * x) (2 * π * I * z) x := by
    simpa using (hasDerivAt_id x).const_mul (2 * π * I * z)
  exact h.cexp.congr_deriv (mul_comm _ _)

/-- The energy: the derivative taken twice gives `-(2πk)²`. -/
theorem deriv_deriv_wave (z x : ℂ) : deriv (deriv (wave z)) x = -(2 * π * z) ^ 2 * wave z x := by
  have h : deriv (wave z) = fun x => 2 * π * I * z * wave z x := funext fun x => (hasDerivAt_wave z x).deriv
  rw [h, ((hasDerivAt_wave z x).const_mul _).deriv]
  linear_combination (4 * π ^ 2 * z ^ 2 * wave z x) * I_sq

/-- **The pairing.**  The integral of `dX/X` for the character `k` over the path that winds `n` times is `k n`. -/
theorem pairing (k n : ℤ) :
    (1 / (2 * π * I)) * ∫ t in (0 : ℝ)..1, deriv (fun s : ℂ => wave k (n * s)) t / wave k (n * t) = k * n := by
  have h : ∀ t : ℝ, deriv (fun s : ℂ => wave k (n * s)) t / wave k (n * t) = 2 * π * I * k * n := by
    intro t
    have h1 : HasDerivAt (fun s : ℂ => (n : ℂ) * s) n (t : ℂ) := by
      simpa using (hasDerivAt_id (t : ℂ)).const_mul (n : ℂ)
    have h2 := (hasDerivAt_wave k (n * t)).comp (t : ℂ) h1
    have h3 : deriv (fun s : ℂ => wave k (n * s)) t = 2 * π * I * k * wave k (n * t) * n := h2.deriv
    have h4 : wave k (n * t) ≠ 0 := Complex.exp_ne_zero _
    rw [h3]; field_simp
  simp_rw [h]
  have h5 : (2 * π * I : ℂ) ≠ 0 := two_pi_I_ne_zero
  simp only [intervalIntegral.integral_const, sub_zero, one_smul]
  field_simp

/-- **Poisson, all levels at once.**  Heat on the ring after time `t`: the sum over the characters `k`, each damped by
its energy `(2πk)²`, equals the sum over the cocharacters `n`, a Gaussian in the length `x + n` of the winding path. -/
theorem characters_eq_cocharacters {t : ℝ} (ht : 0 < t) (x : ℝ) :
    ∑' k : ℤ, cexp (-(2 * π * k) ^ 2 * t) * wave k x =
      1 / (4 * π * t : ℂ) ^ (1 / 2 : ℂ) * ∑' n : ℤ, cexp (-(x + n) ^ 2 / (4 * t)) := by
  have ha : 0 < (4 * π * t : ℂ).re := by
    have : (4 * π * t : ℂ) = ((4 * π * t : ℝ) : ℂ) := by push_cast; ring
    rw [this, ofReal_re]; positivity
  have h := Complex.tsum_exp_neg_quadratic ha (I * x)
  have hπ : (π : ℂ) ≠ 0 := ofReal_ne_zero.2 Real.pi_ne_zero
  have ht' : (t : ℂ) ≠ 0 := ofReal_ne_zero.2 ht.ne'
  have L : ∑' k : ℤ, cexp (-(2 * π * k) ^ 2 * t) * wave k x =
      ∑' k : ℤ, cexp (-π * (4 * π * t) * k ^ 2 + 2 * π * (I * x) * k) := by
    refine tsum_congr fun k => ?_
    rw [wave, ← Complex.exp_add]
    refine congrArg cexp ?_
    ring
  have M : ∑' n : ℤ, cexp (-π / (4 * π * t) * (n + I * (I * x)) ^ 2) =
      ∑' n : ℤ, cexp (-(x + n) ^ 2 / (4 * t)) := by
    rw [← (Equiv.neg ℤ).tsum_eq]
    refine tsum_congr fun n => ?_
    refine congrArg cexp ?_
    have : ((Equiv.neg ℤ n : ℤ) : ℂ) + I * (I * x) = -(x + n) := by
      simp only [Equiv.neg_apply, Int.cast_neg]
      linear_combination (x : ℂ) * I_sq
    rw [this]; field_simp
  rw [L, h, M]

/-- **Residues and boundary.**  With `X = exp(2πI z)`, `z` above the real line: the sum of the poles at the characters
equals the expansion of `1/(1 - X)` in waves. -/
theorem residues_eq_waves (z : UpperHalfPlane) :
    1 / (z : ℂ) + ∑' n : ℕ+, (1 / ((z : ℂ) - n) + 1 / ((z : ℂ) + n)) =
      π * I - 2 * π * I * ∑' m : ℕ, (wave z 1) ^ m := by
  have hz : (z : ℂ) ∈ integerComplement := UpperHalfPlane.coe_mem_integerComplement z
  rw [← cot_series_rep hz, pi_mul_cot_pi_q_exp]
  simp [wave]

/-- The hand case `z = I`: both sides are 3.15335. -/
theorem hand_case :
    1 + 2 * ∑' n : ℕ+, 1 / ((n : ℂ) ^ 2 + 1) = π * (2 * ∑' m : ℕ, cexp (-(2 * π)) ^ m - 1) := by
  have h := residues_eq_waves UpperHalfPlane.I
  have e : ∀ n : ℕ+, 1 / (I - (n : ℂ)) + 1 / (I + (n : ℂ)) = -(2 * I) * (1 / ((n : ℂ) ^ 2 + 1)) := by
    intro n
    have hn : (n : ℂ) ^ 2 + 1 ≠ 0 := by
      have : ((n : ℂ) ^ 2 + 1) = (((n : ℝ) ^ 2 + 1 : ℝ) : ℂ) := by push_cast; ring
      rw [this]; exact ofReal_ne_zero.2 (by positivity)
    have hf : (I - (n : ℂ)) * (I + n) = -((n : ℂ) ^ 2 + 1) := by linear_combination I_sq
    have h1 : I - (n : ℂ) ≠ 0 := fun h0 => hn (by rw [h0, zero_mul] at hf; linear_combination hf)
    have h2 : I + (n : ℂ) ≠ 0 := fun h0 => hn (by rw [h0, mul_zero] at hf; linear_combination hf)
    rw [div_add_div _ _ h1 h2, hf]; field_simp; ring
  have hw : wave I 1 = cexp (-(2 * π)) := by
    rw [wave]; congr 1; linear_combination (2 * π : ℂ) * I_sq
  simp only [UpperHalfPlane.coe_I] at h
  simp_rw [e] at h
  rw [tsum_mul_left, hw, one_div, inv_I] at h
  linear_combination I * h + (1 + 2 * ∑' n : ℕ+, 1 / ((n : ℂ) ^ 2 + 1) + π - 2 * π * ∑' m : ℕ, cexp (-(2 * π)) ^ m) * I_sq

end Ring

#print axioms Ring.pairing
#print axioms Ring.characters_eq_cocharacters
#print axioms Ring.residues_eq_waves
#print axioms Ring.hand_case
