import EveryW

/-!
# The part of `G` is there for every `A`

`D = Σ sᵢ (pᵢ + Σ_a Aᵢₐ J_a) + M`.  The `sᵢ` are the letters of space and the `e_a` are the letters of `G`, and they all anticommute.  `M` is the one `D` of `G` from `EveryW`.
`J_a` is `G` acting on everything it turns: on the vector through `X_a`, and on its own letters through `-(i/4) Q_a`.

The `pᵢ` and the `Aᵢₐ` are any operators that commute with the letters and with the `X`'s.  For functions of any number of variables `pᵢ = -i∂ᵢ`, and `Aᵢₐ` is multiplication by
any real function.  Nothing is asked of how they commute with each other, so the curvature is arbitrary.

* `G` does not change `M`, so the two parts anticommute and `D² = (space part)² + M²`.
* `‖Dψ‖² = ‖(space part) ψ‖² + Σ ‖X_a ψ‖² + (Σ c²/24) ‖ψ‖²`, so `‖Dψ‖ ≥ m ‖ψ‖` with `m² = Σ c²/24`, for every `A`.
* `m` is 0 only when `G` commutes.
-/

open Complex Finset

namespace AnyField

variable {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ]

section Algebra

variable {R : Type*} [Ring R] [Algebra ℂ R] {f : ι → ι → ι → ℂ} {e X : ι → R} {s p : κ → R} {A : κ → ι → R}

/-- `G` acting on the vector and on its own letters. -/
noncomputable def J (f : ι → ι → ι → ℂ) (e X : ι → R) (a : ι) : R := X a + (-I / 4) • EveryW.Q f e a

/-- The derivative in the direction `i`, with `A` in it. -/
noncomputable def P (f : ι → ι → ι → ℂ) (e X : ι → R) (p : κ → R) (A : κ → ι → R) (i : κ) : R := p i + ∑ a, A i a * J f e X a

/-- The space part. -/
noncomputable def S (f : ι → ι → ι → ℂ) (e X : ι → R) (s p : κ → R) (A : κ → ι → R) : R := ∑ i, s i * P f e X p A i

/-- **`D` with a letter for each direction of space and of `G`.** -/
noncomputable def D (f : ι → ι → ι → ℂ) (e X : ι → R) (s p : κ → R) (A : κ → ι → R) : R := S f e X s p A + EveryW.D f e X

/-- The letters of space anticommute with those of `G`.  The `p`'s and the `A`'s commute with all letters and with the `X`'s, and nothing is asked of them among themselves. -/
structure Field (e X : ι → R) (s p : κ → R) (A : κ → ι → R) : Prop where
  s_e : ∀ i a, s i * e a = -(e a * s i)
  s_X : ∀ i a, Commute (s i) (X a)
  s_p : ∀ i j, Commute (s i) (p j)
  s_A : ∀ i j a, Commute (s i) (A j a)
  p_e : ∀ i a, Commute (p i) (e a)
  p_X : ∀ i a, Commute (p i) (X a)
  A_e : ∀ i a b, Commute (A i a) (e b)
  A_X : ∀ i a b, Commute (A i a) (X b)

omit [DecidableEq ι] in
theorem comm_Q {z : R} (h : ∀ a, Commute z (e a)) (a : ι) : Commute z (EveryW.Q f e a) :=
  Commute.sum_right _ _ _ fun b _ => Commute.sum_right _ _ _ fun c _ => ((h b).mul_right (h c)).smul_right _

omit [DecidableEq ι] in
theorem comm_T {z : R} (h : ∀ a, Commute z (e a)) : Commute z (EveryW.T f e) :=
  Commute.sum_right _ _ _ fun a _ => (h a).mul_right (comm_Q h a)

omit [DecidableEq ι] in
theorem comm_D {z : R} (h : ∀ a, Commute z (e a)) (hX : ∀ a, Commute z (X a)) : Commute z (EveryW.D f e X) :=
  (Commute.sum_right _ _ _ fun a _ => (h a).mul_right (hX a)).add_right ((comm_T h).smul_right _)

omit [DecidableEq ι] in
/-- A letter of space passes two letters of `G`. -/
theorem s_Q {z : R} (h : ∀ a, z * e a = -(e a * z)) (a : ι) : Commute z (EveryW.Q f e a) :=
  Commute.sum_right _ _ _ fun b _ => Commute.sum_right _ _ _ fun c _ => Commute.smul_right (by
    rw [commute_iff_eq, ← mul_assoc, h, neg_mul, mul_assoc, h, mul_neg, neg_neg, mul_assoc]) _

omit [DecidableEq ι] in
/-- A letter of space anticommutes with the part of `G`. -/
theorem s_D {z : R} (h : ∀ a, z * e a = -(e a * z)) (hX : ∀ a, Commute z (X a)) : z * EveryW.D f e X = -(EveryW.D f e X * z) := by
  have h1 : ∀ a, z * (e a * X a) = -(e a * X a * z) := fun a => by rw [← mul_assoc, h, neg_mul, mul_assoc, (hX a).eq, mul_assoc]
  have h2 : ∀ a, z * (e a * EveryW.Q f e a) = -(e a * EveryW.Q f e a * z) := fun a => by rw [← mul_assoc, h, neg_mul, mul_assoc, (s_Q h a).eq, mul_assoc]
  simp only [EveryW.D, EveryW.T, mul_add, add_mul, mul_sum, sum_mul, mul_smul_comm, smul_mul_assoc, h1, h2, sum_neg_distrib, smul_neg, neg_add]

/-- **`G` does not change its own part of `D`.** -/
theorem J_D (he : ∀ a b, e a * e b + e b * e a = EveryW.δ a b • (1 : R)) (hf : EveryW.Group f)
    (hX : ∀ a b, X a * X b - X b * X a = I • ∑ c, f a b c • X c) (hc : ∀ a b, e a * X b = X b * e a) (a : ι) : Commute (J f e X a) (EveryW.D f e X) := by
  have hXe : ∀ b, Commute (X a) (e b) := fun b => (hc b a).symm
  have hQX : ∀ b, EveryW.Q f e a * X b = X b * EveryW.Q f e a := fun b => (comm_Q (fun c => (hc c b).symm) a).eq.symm
  have h1 : X a * (∑ b, e b * X b) - (∑ b, e b * X b) * X a = I • ∑ b, ∑ c, f a b c • (e b * X c) := by
    rw [mul_sum, sum_mul, ← sum_sub_distrib, smul_sum]
    refine sum_congr rfl fun b _ => ?_
    rw [← mul_assoc, (hXe b).eq, mul_assoc, mul_assoc, ← mul_sub, hX, mul_smul_comm, mul_sum]; simp only [mul_smul_comm]
  have h2 : EveryW.Q f e a * (∑ b, e b * X b) - (∑ b, e b * X b) * EveryW.Q f e a = (4 : ℂ) • ∑ b, ∑ c, f a b c • (e b * X c) := by
    have h3 : ∑ b, ∑ c, f a b c • (e c * X b) = -∑ b, ∑ c, f a b c • (e b * X c) := by
      rw [sum_comm, ← sum_neg_distrib]
      refine sum_congr rfl fun b _ => ?_
      rw [← sum_neg_distrib]
      exact sum_congr rfl fun c _ => by rw [hf.anti' a c b, neg_smul]
    have h4 : ∀ b, EveryW.Q f e a * (e b * X b) - e b * X b * EveryW.Q f e a = -((4 : ℂ) • ∑ c, f a b c • (e c * X b)) := fun b => by
      rw [← mul_assoc, EveryW.Q_e he hf, mul_assoc (e b), ← hQX, sub_mul, mul_assoc, sub_sub_cancel_left, smul_mul_assoc, sum_mul]; simp only [smul_mul_assoc]
    rw [mul_sum, sum_mul, ← sum_sub_distrib, sum_congr rfl fun b _ => h4 b, sum_neg_distrib, ← smul_sum, h3, smul_neg, neg_neg]
  have h5 : X a * EveryW.T f e - EveryW.T f e * X a = 0 := sub_eq_zero.2 (comm_T hXe).eq
  have h6 : EveryW.Q f e a * EveryW.T f e - EveryW.T f e * EveryW.Q f e a = 0 := sub_eq_zero.2 (EveryW.Q_T he hf a)
  rw [commute_iff_eq, ← sub_eq_zero, J, EveryW.D]
  set B := ∑ b, e b * X b
  set Y := ∑ b, ∑ c, f a b c • (e b * X c)
  calc _ = (X a * B - B * X a) + (-I / 4) • (EveryW.Q f e a * B - B * EveryW.Q f e a) + (-I / 12) • (X a * EveryW.T f e - EveryW.T f e * X a)
        + ((-I / 4) * (-I / 12)) • (EveryW.Q f e a * EveryW.T f e - EveryW.T f e * EveryW.Q f e a) := by
          simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_sub]; module
    _ = 0 := by rw [h1, h2, h5, h6]; module

variable (he : ∀ a b, e a * e b + e b * e a = EveryW.δ a b • (1 : R)) (hf : EveryW.Group f)
  (hX : ∀ a b, X a * X b - X b * X a = I • ∑ c, f a b c • X c) (hc : ∀ a b, e a * X b = X b * e a) (hA : Field e X s p A)
include he hf hX hc hA

omit [Fintype κ] in
/-- The derivative with `A` in it does not change the part of `G`. -/
theorem P_D (i : κ) : Commute (P f e X p A i) (EveryW.D f e X) :=
  (comm_D (hA.p_e i) (hA.p_X i)).add_left (Commute.sum_left _ _ _ fun a _ => (comm_D (hA.A_e i a) (hA.A_X i a)).mul_left (J_D he hf hX hc a))

/-- **The two parts of `D` anticommute, for every `A`.** -/
theorem anti : S f e X s p A * EveryW.D f e X + EveryW.D f e X * S f e X s p A = 0 := by
  rw [S, sum_mul, mul_sum, ← sum_add_distrib]
  refine sum_eq_zero fun i _ => ?_
  rw [mul_assoc, (P_D he hf hX hc hA i).eq, ← mul_assoc, s_D (hA.s_e i) (hA.s_X i), neg_mul, mul_assoc, neg_add_cancel]

/-- **`D² = (space part)² + (part of G)²`, for every `A`.** -/
theorem square : D f e X s p A * D f e X s p A = S f e X s p A * S f e X s p A + EveryW.D f e X * EveryW.D f e X := by
  have h := anti he hf hX hc hA
  rw [D, add_mul, mul_add, mul_add, add_assoc, ← add_assoc (S f e X s p A * EveryW.D f e X), h, zero_add]

end Algebra

/-! ### The mass -/

section Mass

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {c : ι → ι → ι → ℝ} {e X : ι → E →ₗ[ℂ] E} {s p : κ → E →ₗ[ℂ] E} {A : κ → ι → E →ₗ[ℂ] E}

local notation "⟪" x ", " y "⟫" => inner ℂ x y

/-- The mass of `G`, from its commutators alone. -/
noncomputable def mass (c : ι → ι → ι → ℝ) : ℝ := √((∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24)

omit [DecidableEq ι] in
theorem constant_nonneg : 0 ≤ (∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24 :=
  div_nonneg (sum_nonneg fun a _ => sum_nonneg fun b _ => sum_nonneg fun d _ => sq_nonneg _) (by norm_num)

omit [DecidableEq ι] in
/-- **The mass is 0 exactly when `G` commutes.** -/
theorem mass_zero_iff : mass c = 0 ↔ ∀ a b d, c a b d = 0 := by
  rw [mass, Real.sqrt_eq_zero constant_nonneg, EveryW.constant_zero_iff]

/-- The product of two symmetric operators that commute is symmetric. -/
theorem symm_mul {B C : E →ₗ[ℂ] E} (hB : B.IsSymmetric) (hC : C.IsSymmetric) (h : Commute B C) : (B * C).IsSymmetric := fun x y => by
  rw [mul_apply_eq_comp, hB, hC, ← mul_apply_eq_comp, h.eq.symm]

theorem symm_sum {α : Type*} (t : Finset α) {B : α → E →ₗ[ℂ] E} (h : ∀ a, (B a).IsSymmetric) : (∑ a ∈ t, B a).IsSymmetric := fun x y => by
  simp only [LinearMap.sum_apply, sum_inner, inner_sum]; exact sum_congr rfl fun a _ => h a x y

omit [DecidableEq ι] in
theorem Q_anti (hf : EveryW.Group fun a b d => (c a b d : ℂ)) (hes : ∀ a, (e a).IsSymmetric) (a : ι) (x y : E) :
    ⟪EveryW.Q (fun a b d => (c a b d : ℂ)) e a x, y⟫ = -⟪x, EveryW.Q (fun a b d => (c a b d : ℂ)) e a y⟫ := by
  simp only [EveryW.Q, LinearMap.sum_apply, LinearMap.smul_apply, mul_apply_eq_comp, sum_inner, inner_sum, inner_smul_left, inner_smul_right]
  rw [sum_comm, ← sum_neg_distrib]
  refine sum_congr rfl fun b _ => ?_
  rw [← sum_neg_distrib]
  refine sum_congr rfl fun d _ => ?_
  rw [hes, hes, hf.anti' a d b]; simp

/-- The part of `G` is symmetric. -/
theorem M_symm (hf : EveryW.Group fun a b d => (c a b d : ℂ)) (he : ∀ a b, e a * e b + e b * e a = EveryW.δ a b • (1 : E →ₗ[ℂ] E))
    (hc : ∀ a b, e a * X b = X b * e a) (hes : ∀ a, (e a).IsSymmetric) (hXs : ∀ a, (X a).IsSymmetric) :
    (EveryW.D (fun a b d => (c a b d : ℂ)) e X).IsSymmetric := by
  set f : ι → ι → ι → ℂ := fun a b d => (c a b d : ℂ) with hfdef
  have hQ : ∀ a x y, ⟪EveryW.Q f e a x, y⟫ = -⟪x, EveryW.Q f e a y⟫ := Q_anti hf hes
  have hQe : ∑ a, EveryW.Q f e a * e a = EveryW.T f e := by
    rw [EveryW.T]; refine sum_congr rfl fun a _ => ?_
    have h0 : ∀ d, f a a d = 0 := fun d => by linear_combination (1 / 2 : ℂ) * hf.anti a a d
    rw [EveryW.Q_e he hf]; simp [h0]
  have hT : ∀ x y, ⟪EveryW.T f e x, y⟫ = -⟪x, EveryW.T f e y⟫ := fun x y => by
    nth_rewrite 2 [← hQe]
    simp only [EveryW.T, LinearMap.sum_apply, mul_apply_eq_comp, sum_inner, inner_sum, ← sum_neg_distrib]
    exact sum_congr rfl fun a _ => by rw [hes, hQ]
  have hI : (starRingEnd ℂ) (-I / 12) = -(-I / 12) := by
    rw [map_div₀, map_neg, conj_I, show (12 : ℂ) = ((12 : ℝ) : ℂ) by norm_num, conj_ofReal]; ring
  refine (symm_sum _ fun a => symm_mul (hes a) (hXs a) (hc a a)).add fun x y => ?_
  rw [LinearMap.smul_apply, LinearMap.smul_apply, inner_smul_left, inner_smul_right, hT, hI]; ring

omit [DecidableEq ι] in
/-- `G` acting on everything is symmetric. -/
theorem J_symm (hf : EveryW.Group fun a b d => (c a b d : ℂ)) (hes : ∀ a, (e a).IsSymmetric) (hXs : ∀ a, (X a).IsSymmetric) (a : ι) :
    (J (fun a b d => (c a b d : ℂ)) e X a).IsSymmetric := fun x y => by
  have hQ := Q_anti hf hes a x y
  have hI : (starRingEnd ℂ) (-I / 4) = -(-I / 4) := by
    rw [map_div₀, map_neg, conj_I, show (4 : ℂ) = ((4 : ℝ) : ℂ) by norm_num, conj_ofReal]; ring
  rw [J, LinearMap.add_apply, LinearMap.add_apply, inner_add_left, inner_add_right, hXs, LinearMap.smul_apply, LinearMap.smul_apply, inner_smul_left, inner_smul_right, hQ, hI]
  ring

variable (hf : EveryW.Group fun a b d => (c a b d : ℂ)) (he : ∀ a b, e a * e b + e b * e a = EveryW.δ a b • (1 : E →ₗ[ℂ] E))
  (hX : ∀ a b, X a * X b - X b * X a = I • ∑ d, (c a b d : ℂ) • X d) (hc : ∀ a b, e a * X b = X b * e a) (hA : Field e X s p A)
  (hes : ∀ a, (e a).IsSymmetric) (hXs : ∀ a, (X a).IsSymmetric) (hss : ∀ i, (s i).IsSymmetric) (hps : ∀ i, (p i).IsSymmetric) (hAs : ∀ i a, (A i a).IsSymmetric)

include hf hA hes hXs hss hps hAs in
omit [DecidableEq ι] in
/-- The space part is symmetric, for every `A`. -/
theorem S_symm : (S (fun a b d => (c a b d : ℂ)) e X s p A).IsSymmetric := by
  have hAJ : ∀ i a, Commute (A i a) (J (fun a b d => (c a b d : ℂ)) e X a) := fun i a => (hA.A_X i a a).add_right ((comm_Q (hA.A_e i a) a).smul_right _)
  have hsJ : ∀ i a, Commute (s i) (J (fun a b d => (c a b d : ℂ)) e X a) := fun i a => (hA.s_X i a).add_right ((s_Q (hA.s_e i) a).smul_right _)
  refine symm_sum _ fun i => symm_mul (hss i) ?_ ((hA.s_p i i).add_right (Commute.sum_right _ _ _ fun a _ => (hA.s_A i i a).mul_right (hsJ i a)))
  exact (hps i).add (symm_sum _ fun a => symm_mul (hAs i a) (J_symm hf hes hXs a) (hAJ i a))

include hf he hX hc hA hes hXs hss hps hAs

/-- **The length of `Dψ`, for every `A`**: `‖Dψ‖² = ‖(space part) ψ‖² + Σ ‖X_a ψ‖² + (Σ c²/24) ‖ψ‖²`. -/
theorem norm_D (ψ : E) : ‖D (fun a b d => (c a b d : ℂ)) e X s p A ψ‖ ^ 2 =
    ‖S (fun a b d => (c a b d : ℂ)) e X s p A ψ‖ ^ 2 + (∑ a, ‖X a ψ‖ ^ 2 + (∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24 * ‖ψ‖ ^ 2) := by
  have hS := S_symm hf hA hes hXs hss hps hAs
  have hcr := congrArg (fun B : E →ₗ[ℂ] E => ⟪ψ, B ψ⟫) (anti he hf hX hc hA)
  have hM : (EveryW.D (fun a b d => (c a b d : ℂ)) e X).IsSymmetric := M_symm hf he hc hes hXs
  simp only [LinearMap.add_apply, mul_apply_eq_comp, LinearMap.zero_apply, inner_zero_right, inner_add_right] at hcr
  rw [← hS ψ (EveryW.D _ e X ψ), ← hM ψ (S _ e X s p A ψ)] at hcr
  rw [← EveryW.norm_D hf he hX hc hes hXs ψ, D, LinearMap.add_apply, @norm_add_sq ℂ]
  have h0 : 2 * RCLike.re ⟪S (fun a b d => (c a b d : ℂ)) e X s p A ψ, EveryW.D (fun a b d => (c a b d : ℂ)) e X ψ⟫ = 0 := by
    have h1 := congrArg Complex.re hcr
    rw [Complex.add_re, ← inner_conj_symm (EveryW.D _ e X ψ), Complex.conj_re, Complex.zero_re] at h1
    simp only [RCLike.re_eq_complex_re]; linarith
  rw [h0, add_zero]

/-- **The mass of `G` is there for every `A`**: `‖Dψ‖ ≥ m ‖ψ‖`, with `m` from the commutators of `G` alone. -/
theorem mass_le (ψ : E) : mass c * ‖ψ‖ ≤ ‖D (fun a b d => (c a b d : ℂ)) e X s p A ψ‖ := by
  refine le_of_sq_le_sq ?_ (norm_nonneg _)
  rw [mul_pow, mass, Real.sq_sqrt constant_nonneg, norm_D hf he hX hc hA hes hXs hss hps hAs]
  nlinarith [sq_nonneg ‖S (fun a b d => (c a b d : ℂ)) e X s p A ψ‖, sum_nonneg fun a (_ : a ∈ univ) => sq_nonneg ‖X a ψ‖]

/-- `D` sends nothing but 0 to 0, for every `A`, when `G` does not commute. -/
theorem no_zero (hne : ∃ a b d, c a b d ≠ 0) {ψ : E} (h : D (fun a b d => (c a b d : ℂ)) e X s p A ψ = 0) : ψ = 0 := by
  have hm : 0 < mass c := lt_of_le_of_ne (Real.sqrt_nonneg _) fun h0 => by
    obtain ⟨a, b, d, h1⟩ := hne; exact h1 (mass_zero_iff.1 h0.symm a b d)
  have h2 := mass_le hf he hX hc hA hes hXs hss hps hAs ψ
  rw [h, norm_zero] at h2
  exact norm_le_zero_iff.1 (nonpos_of_mul_nonpos_right h2 hm)

end Mass
end AnyField
