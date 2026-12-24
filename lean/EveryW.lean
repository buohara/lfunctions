import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.InnerProductSpace.Symmetric
import Mathlib.Tactic

/-!
# One `D` for every `W`

`W` is given by its commutators alone: `[X_a, X_b] = i Σ f_abc X_c`, with `f` antisymmetric in all three places and the Jacobi identity.  There is one `e_a`
for each direction, `e_a e_b + e_b e_a = 2δ_ab`, and the `e`'s commute with the `X`'s.  Then

`D = Σ e_a X_a - (i/12) Σ f_abc e_a e_b e_c`  has the square  `D² = Σ X_a² + (Σ f_abc²)/24`.

This is Kostant's formula.  The proof is algebra: no space, no metric besides the one in `f`, and no representation is chosen.
-/

open Complex Finset

namespace EveryW

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The commutators of `W`. -/
structure Group (f : ι → ι → ι → ℂ) : Prop where
  cyc : ∀ a b c, f a b c = f b c a
  anti : ∀ a b c, f a b c = -f b a c
  jacobi : ∀ a b c d, ∑ s, (f a b s * f s c d + f b c s * f s a d + f c a s * f s b d) = 0

variable {R : Type*} [Ring R] [Algebra ℂ R]

/-- Twice the metric of the `e`'s. -/
def δ (a b : ι) : ℂ := if a = b then 2 else 0

variable {f : ι → ι → ι → ℂ} {e X : ι → R}

omit [DecidableEq ι] in
theorem Group.anti' (hf : Group f) (a b c : ι) : f a b c = -f a c b := by rw [hf.cyc a b c, hf.anti b c a, ← hf.cyc a c b]

/-- `W` acting on its own directions, up to a factor. -/
def Q (f : ι → ι → ι → ℂ) (e : ι → R) (a : ι) : R := ∑ b, ∑ c, f a b c • (e b * e c)

/-- The term in which three directions meet. -/
def T (f : ι → ι → ι → ℂ) (e : ι → R) : R := ∑ a, e a * Q f e a

/-- **The one `D` of `W`.** -/
noncomputable def D (f : ι → ι → ι → ℂ) (e X : ι → R) : R := ∑ a, e a * X a + (-I / 12) • T f e

section Directions

variable (he : ∀ a b, e a * e b + e b * e a = δ a b • (1 : R))
include he

omit [Fintype ι] in
theorem swap (a b : ι) : e a * e b = δ a b • (1 : R) - e b * e a := by rw [← he a b]; abel

theorem Q_e (hf : Group f) (a b : ι) : Q f e a * e b = e b * Q f e a - (4 : ℂ) • ∑ c, f a b c • e c := by
  have h : ∀ c d, e c * e d * e b = e b * (e c * e d) + (δ d b • e c - δ b c • e d) := fun c d => by
    rw [mul_assoc, swap he d b, mul_sub, ← mul_assoc, ← mul_assoc (e b), swap he b c, sub_mul]
    simp only [mul_smul_comm, smul_mul_assoc, mul_one, one_mul]; abel
  have h1 : Q f e a * e b = e b * Q f e a + ∑ c, ∑ d, f a c d • (δ d b • e c - δ b c • e d) := by
    simp only [Q, sum_mul, mul_sum, smul_mul_assoc, mul_smul_comm, h, smul_add, sum_add_distrib]
  rw [h1, sub_eq_add_neg]; congr 1
  simp only [smul_sub, sum_sub_distrib, δ, ite_smul, zero_smul, smul_ite, smul_zero, sum_ite_eq', mem_univ, ite_true]
  rw [sum_comm (f := fun c d => if b = c then f a c d • (2 : ℂ) • e d else 0)]
  simp only [sum_ite_eq, mem_univ, ite_true, ← sum_sub_distrib, smul_sum, ← sum_neg_distrib]
  exact sum_congr rfl fun c _ => by rw [hf.anti' a c b]; module

theorem e_T (hf : Group f) (d : ι) : T f e * e d = (6 : ℂ) • Q f e d - e d * T f e := by
  have h1 : T f e * e d = ∑ a, (δ a d • Q f e a - e d * (e a * Q f e a)) - (4 : ℂ) • ∑ a, ∑ c, f a d c • (e a * e c) := by
    rw [T, sum_mul, smul_sum, ← sum_sub_distrib]
    refine sum_congr rfl fun a _ => ?_
    rw [mul_assoc, Q_e he hf, mul_sub, ← mul_assoc, swap he a d, sub_mul, smul_mul_assoc, one_mul, mul_assoc, mul_smul_comm, mul_sum]
    simp only [mul_smul_comm]
  have h2 : ∑ a, ∑ c, f a d c • (e a * e c) = -Q f e d := by
    simp only [Q, ← sum_neg_distrib]
    exact sum_congr rfl fun a _ => sum_congr rfl fun c _ => by rw [hf.anti a d c, neg_smul]
  rw [h1, h2, sum_sub_distrib, T, mul_sum]
  simp only [δ, ite_smul, zero_smul, sum_ite_eq', mem_univ, ite_true]
  module

theorem Q_Q (hf : Group f) (d a : ι) : Q f e d * Q f e a = Q f e a * Q f e d - (4 : ℂ) • ∑ c, f d a c • Q f e c := by
  have h1 : ∀ b c, Q f e d * (e b * e c) = e b * e c * Q f e d - (4 : ℂ) • ∑ s, (f d b s • (e s * e c) + f d c s • (e b * e s)) := fun b c => by
    rw [← mul_assoc, Q_e he hf, sub_mul, mul_assoc, Q_e he hf, mul_sub, ← mul_assoc, sum_add_distrib, smul_mul_assoc, sum_mul, mul_smul_comm, mul_sum]
    simp only [smul_mul_assoc, mul_smul_comm]; module
  have h2 : Q f e d * Q f e a = Q f e a * Q f e d - (4 : ℂ) • ∑ b, ∑ c, ∑ s, f a b c • (f d b s • (e s * e c) + f d c s • (e b * e s)) := by
    conv_lhs => rw [Q.eq_def f e a]
    conv_rhs => rw [Q.eq_def f e a]
    simp only [sum_mul, mul_sum, smul_mul_assoc, mul_smul_comm, h1, smul_sub, sum_sub_distrib, smul_sum]
    congr 1
    exact sum_congr rfl fun b _ => sum_congr rfl fun c _ => sum_congr rfl fun s _ => smul_comm _ _ _
  rw [h2]; congr 2
  have h3 : ∑ b, ∑ c, ∑ s, f a b c • f d b s • (e s * e c) = ∑ x, ∑ y, (∑ s, f a s y * f d s x) • (e x * e y) := by
    simp only [sum_smul, smul_smul]
    rw [sum_comm' (t' := univ) (s' := fun _ => univ) (by simp)]
    rw [sum_comm]
    calc _ = ∑ b, ∑ c, ∑ s, (f a b c * f d b s) • (e s * e c) := by rw [sum_comm]
      _ = ∑ b, ∑ s, ∑ c, (f a b c * f d b s) • (e s * e c) := sum_congr rfl fun b _ => sum_comm
      _ = ∑ s, ∑ b, ∑ c, (f a b c * f d b s) • (e s * e c) := sum_comm
      _ = _ := sum_congr rfl fun s _ => sum_comm
  have h4 : ∑ b, ∑ c, ∑ s, f a b c • f d c s • (e b * e s) = ∑ x, ∑ y, (∑ s, f a x s * f d s y) • (e x * e y) := by
    simp only [sum_smul, smul_smul]
    exact sum_congr rfl fun b _ => sum_comm
  have h5 : ∑ c, f d a c • Q f e c = ∑ x, ∑ y, (∑ s, f d a s * f s x y) • (e x * e y) := by
    simp only [Q, smul_sum, smul_smul, sum_smul]
    rw [sum_comm]
    exact sum_congr rfl fun x _ => sum_comm
  simp only [smul_add, sum_add_distrib, h3, h4]
  rw [h5]; simp only [← sum_add_distrib, ← add_smul]
  refine sum_congr rfl fun x _ => sum_congr rfl fun y _ => ?_
  congr 1
  have hj := hf.jacobi d a x y
  rw [← sub_eq_zero, ← sum_sub_distrib, ← neg_eq_zero, ← sum_neg_distrib, ← hj]
  refine sum_congr rfl fun s _ => ?_
  rw [show f s d y = -f d s y from hf.anti s d y, show f x d s = f d s x from hf.cyc x d s, show f s a y = -f a s y from hf.anti s a y]; ring

/-- The three-direction term does not change when `W` acts on it. -/
theorem Q_T (hf : Group f) (d : ι) : Q f e d * T f e = T f e * Q f e d := by
  have h : ∀ a, Q f e d * (e a * Q f e a) = e a * Q f e a * Q f e d - (4 : ℂ) • ∑ c, (f d a c • (e c * Q f e a) + f d a c • (e a * Q f e c)) := fun a => by
    rw [← mul_assoc, Q_e he hf, sub_mul, mul_assoc, Q_Q he hf, mul_sub, ← mul_assoc, sum_add_distrib, smul_mul_assoc, sum_mul, mul_smul_comm, mul_sum]
    simp only [smul_mul_assoc, mul_smul_comm]; module
  have h0 : ∑ a, ∑ c, (f d a c • (e c * Q f e a) + f d a c • (e a * Q f e c)) = 0 := by
    simp only [sum_add_distrib]
    rw [sum_comm, ← sum_add_distrib]
    refine sum_eq_zero fun c _ => ?_
    rw [← sum_add_distrib]
    exact sum_eq_zero fun a _ => by rw [hf.anti' d a c]; module
  rw [T, mul_sum, sum_mul]
  simp only [h, sum_sub_distrib, ← smul_sum]
  rw [h0, smul_zero, sub_zero]

theorem T_T (hf : Group f) : T f e * T f e = (3 : ℂ) • ∑ a, Q f e a * Q f e a := by
  have h : T f e * T f e = (6 : ℂ) • ∑ a, Q f e a * Q f e a - T f e * T f e := by
    calc T f e * T f e = ∑ a, T f e * e a * Q f e a := by nth_rewrite 2 [T]; rw [mul_sum]; exact sum_congr rfl fun a _ => (mul_assoc _ _ _).symm
      _ = ∑ a, ((6 : ℂ) • (Q f e a * Q f e a) - e a * Q f e a * T f e) := sum_congr rfl fun a _ => by
          rw [e_T he hf, sub_mul, smul_mul_assoc, mul_assoc, ← Q_T he hf, mul_assoc]
      _ = _ := by rw [sum_sub_distrib, ← smul_sum, ← sum_mul, ← T]
  have h2 : (2 : ℂ) • (T f e * T f e) = (2 : ℂ) • ((3 : ℂ) • ∑ a, Q f e a * Q f e a) := by
    rw [two_smul]; nth_rewrite 1 [h]; module
  have := congrArg (fun x => (2 : ℂ)⁻¹ • x) h2
  simpa only [smul_smul, inv_mul_cancel₀ (two_ne_zero' ℂ), one_smul, ← mul_assoc, one_mul] using this

/-- The sum of the squares of `W` acting on its own directions is a number. -/
theorem Q_square (hf : Group f) : ∑ a, Q f e a * Q f e a = (-2 * ∑ a, ∑ b, ∑ c, f a b c ^ 2) • (1 : R) := by
  set G : ι → ι → ι → ι → ℂ := fun b c d x => ∑ a, f b c a * f a d x with hG
  have h0 : ∑ a, Q f e a * Q f e a = ∑ b, ∑ c, ∑ d, ∑ x, G b c d x • (e b * e c * e d * e x) := by
    have h : ∀ F : ι → ι → ι → ι → ι → R, ∑ a, ∑ b, ∑ c, ∑ d, ∑ x, F a b c d x = ∑ b, ∑ c, ∑ d, ∑ x, ∑ a, F a b c d x := fun F => by
      rw [sum_comm]; refine sum_congr rfl fun b _ => ?_
      rw [sum_comm]; refine sum_congr rfl fun c _ => ?_
      rw [sum_comm]; refine sum_congr rfl fun d _ => ?_
      rw [sum_comm]
    simp only [hG, sum_smul]
    rw [← h]
    refine sum_congr rfl fun a _ => ?_
    simp only [Q, sum_mul]
    refine sum_congr rfl fun b _ => sum_congr rfl fun c _ => ?_
    simp only [mul_sum, smul_mul_assoc, mul_smul_comm, smul_smul]
    refine sum_congr rfl fun d _ => sum_congr rfl fun x _ => ?_
    rw [← hf.cyc a b c, mul_assoc (e b * e c), mul_comm]
  -- two ways of turning the first three directions
  have r1 : ∀ b c d x, e d * e b * e c * e x = e b * e c * e d * e x + (δ d b • (e c * e x) - δ d c • (e b * e x)) := fun b c d x => by
    rw [swap he d b, sub_mul, sub_mul, mul_assoc (e b), swap he d c]
    simp only [smul_mul_assoc, one_mul, mul_sub, mul_smul_comm, mul_one, sub_mul, mul_assoc]; abel
  have r2 : ∀ b c d x, e c * e d * e b * e x = e b * e c * e d * e x + (δ d b • (e c * e x) - δ b c • (e d * e x)) := fun b c d x => by
    rw [mul_assoc (e c), swap he d b, mul_sub, sub_mul, ← mul_assoc, swap he c b]
    simp only [smul_mul_assoc, one_mul, mul_smul_comm, mul_one, sub_mul, mul_assoc, δ, eq_comm (a := c)]; abel
  have turn : ∀ H : ι → ι → ι → R, ∑ b, ∑ c, ∑ d, H b c d = ∑ b, ∑ c, ∑ d, H d b c := fun H => by
    calc _ = ∑ b, ∑ c, ∑ a, H a b c := by
          rw [sum_comm]; refine sum_congr rfl fun c _ => ?_
          rw [sum_comm]
      _ = _ := rfl
  have hj : ∀ b c d x, G b c d x + G c d b x + G d b c x = 0 := fun b c d x => by
    simp only [hG, ← sum_add_distrib]; exact hf.jacobi b c d x
  -- the metric that `W` makes on its own directions
  set g : ι → ι → ℂ := fun c x => ∑ b, G b c b x with hg
  have hgs : ∀ c x, g c x = ∑ b, ∑ a, f a b c * f a b x := fun c x =>
    sum_congr rfl fun b _ => sum_congr rfl fun a _ => by rw [← hf.cyc a b c]
  have hsym : ∀ c x, g c x = g x c := fun c x => by
    rw [hgs, hgs]; exact sum_congr rfl fun b _ => sum_congr rfl fun a _ => mul_comm _ _
  have hg2 : ∀ b x, ∑ c, G b c c x = -g b x := fun b x => by
    rw [hgs, ← sum_neg_distrib]
    refine sum_congr rfl fun c _ => ?_
    rw [← sum_neg_distrib]
    refine sum_congr rfl fun a _ => ?_
    rw [hf.anti b c a, hf.cyc c b a, hf.cyc b a c]; ring
  have hg3 : ∀ b d x, G b b d x = 0 := fun b d x => sum_eq_zero fun a _ => by
    have : f b b a = 0 := by linear_combination (1 / 2 : ℂ) * hf.anti b b a
    rw [this, zero_mul]
  have hgg : ∑ c, ∑ x, g c x • (e c * e x) = (∑ c, g c c) • (1 : R) := by
    have h2 : (2 : ℂ) • ∑ c, ∑ x, g c x • (e c * e x) = (2 : ℂ) • ((∑ c, g c c) • (1 : R)) := by
      rw [two_smul]; nth_rewrite 2 [sum_comm]
      rw [← sum_add_distrib, sum_smul, smul_sum]
      refine sum_congr rfl fun c _ => ?_
      rw [← sum_add_distrib]
      calc _ = ∑ x, (g c x * δ c x) • (1 : R) := sum_congr rfl fun x _ => by rw [hsym x c, ← smul_add, he, smul_smul]
        _ = _ := by simp only [δ, mul_ite, mul_zero, ite_smul, zero_smul, sum_ite_eq, mem_univ, ite_true]; rw [smul_smul, mul_comm]
    have := congrArg (fun x => (2 : ℂ)⁻¹ • x) h2
    simpa only [smul_smul, inv_mul_cancel₀ (two_ne_zero' ℂ), one_smul, ← mul_assoc, one_mul] using this
  have htot : ∑ c, g c c = ∑ a, ∑ b, ∑ c, f a b c ^ 2 := by
    simp only [hgs]
    rw [sum_comm]
    calc _ = ∑ b, ∑ a, ∑ c, f a b c * f a b c := sum_congr rfl fun b _ => sum_comm
      _ = ∑ a, ∑ b, ∑ c, f a b c * f a b c := sum_comm
      _ = _ := by simp only [pow_two]
  set S := ∑ b, ∑ c, ∑ d, ∑ x, G b c d x • (e b * e c * e d * e x) with hS
  have s1 : ∑ b, ∑ c, ∑ d, ∑ x, G c d b x • (e b * e c * e d * e x) = ∑ b, ∑ c, ∑ d, ∑ x, G b c d x • (e d * e b * e c * e x) :=
    turn fun b c d => ∑ x, G c d b x • (e b * e c * e d * e x)
  have s2 : ∑ b, ∑ c, ∑ d, ∑ x, G d b c x • (e b * e c * e d * e x) = ∑ b, ∑ c, ∑ d, ∑ x, G b c d x • (e c * e d * e b * e x) :=
    (turn fun b c d => ∑ x, G d b c x • (e b * e c * e d * e x)).trans (turn fun b c d => ∑ x, G c d b x • (e d * e b * e c * e x))
  have s0 : S + ∑ b, ∑ c, ∑ d, ∑ x, G c d b x • (e b * e c * e d * e x) + ∑ b, ∑ c, ∑ d, ∑ x, G d b c x • (e b * e c * e d * e x) = 0 := by
    simp only [hS, ← sum_add_distrib, ← add_smul, hj, zero_smul, sum_const_zero]
  have a1 : ∑ b, ∑ c, ∑ d, ∑ x, (G b c d x * δ d b) • (e c * e x) = (2 : ℂ) • ∑ c, ∑ x, g c x • (e c * e x) := by
    rw [sum_comm, smul_sum]; refine sum_congr rfl fun c _ => ?_
    calc _ = ∑ b, ∑ x, ∑ d, (G b c d x * δ d b) • (e c * e x) := sum_congr rfl fun b _ => sum_comm
      _ = ∑ b, ∑ x, (2 : ℂ) • G b c b x • (e c * e x) := sum_congr rfl fun b _ => sum_congr rfl fun x _ => by
          simp only [δ, mul_ite, mul_zero, ite_smul, zero_smul, sum_ite_eq', mem_univ, ite_true]; rw [smul_smul, mul_comm]
      _ = _ := by rw [sum_comm, smul_sum]; exact sum_congr rfl fun x _ => by rw [hg, sum_smul, smul_sum]
  have a2 : ∑ b, ∑ c, ∑ d, ∑ x, (G b c d x * δ d c) • (e b * e x) = -((2 : ℂ) • ∑ c, ∑ x, g c x • (e c * e x)) := by
    rw [smul_sum, ← sum_neg_distrib]; refine sum_congr rfl fun b _ => ?_
    calc _ = ∑ c, ∑ x, ∑ d, (G b c d x * δ d c) • (e b * e x) := sum_congr rfl fun c _ => sum_comm
      _ = ∑ c, ∑ x, (2 : ℂ) • G b c c x • (e b * e x) := sum_congr rfl fun c _ => sum_congr rfl fun x _ => by
          simp only [δ, mul_ite, mul_zero, ite_smul, zero_smul, sum_ite_eq', mem_univ, ite_true]; rw [smul_smul, mul_comm]
      _ = _ := by
          rw [sum_comm, smul_sum, ← sum_neg_distrib]
          exact sum_congr rfl fun x _ => by rw [← smul_sum, ← sum_smul, hg2, neg_smul, smul_neg]
  have a3 : ∑ b, ∑ c, ∑ d, ∑ x, (G b c d x * δ b c) • (e d * e x) = 0 := by
    refine sum_eq_zero fun b _ => sum_eq_zero fun c _ => sum_eq_zero fun d _ => sum_eq_zero fun x _ => ?_
    by_cases h : b = c
    · subst h; rw [hg3, zero_mul, zero_smul]
    · rw [δ, ite_eq_right h, mul_zero, zero_smul]
  have hfin : (3 : ℂ) • S + (6 : ℂ) • ((∑ c, g c c) • (1 : R)) = 0 := by
    have t1 : ∑ b, ∑ c, ∑ d, ∑ x, G b c d x • (e d * e b * e c * e x) = S + ((2 : ℂ) • ∑ c, ∑ x, g c x • (e c * e x) + (2 : ℂ) • ∑ c, ∑ x, g c x • (e c * e x)) := by
      rw [← sub_neg_eq_add ((2 : ℂ) • _), ← a2]; nth_rewrite 1 [← a1]
      rw [hS]; simp only [← sum_add_distrib, ← sum_sub_distrib]
      refine sum_congr rfl fun b _ => sum_congr rfl fun c _ => sum_congr rfl fun d _ => sum_congr rfl fun x _ => ?_
      rw [r1, smul_add, smul_sub, smul_smul, smul_smul]
    have t2 : ∑ b, ∑ c, ∑ d, ∑ x, G b c d x • (e c * e d * e b * e x) = S + ((2 : ℂ) • ∑ c, ∑ x, g c x • (e c * e x) - 0) := by
      rw [← a1, ← a3, hS]; simp only [← sum_add_distrib, ← sum_sub_distrib]
      refine sum_congr rfl fun b _ => sum_congr rfl fun c _ => sum_congr rfl fun d _ => sum_congr rfl fun x _ => ?_
      rw [r2, smul_add, smul_sub, smul_smul, smul_smul]
    rw [s1, s2, t1, t2, hgg] at s0
    rw [← s0]; module
  rw [h0, ← htot]
  have := congrArg (fun x => (3 : ℂ)⁻¹ • x) (eq_neg_of_add_eq_zero_left hfin)
  simp only [smul_smul, inv_mul_cancel₀ (three_ne_zero' ℂ), one_smul] at this
  rw [this]; module


theorem square (hf : Group f) (hX : ∀ a b, X a * X b - X b * X a = I • ∑ c, f a b c • X c) (hc : ∀ a b, e a * X b = X b * e a) :
    D f e X * D f e X = ∑ a, X a * X a + ((∑ a, ∑ b, ∑ c, f a b c ^ 2) / 24) • (1 : R) := by
  set L := ∑ a, e a * X a with hL
  have hQX : ∀ a b, Q f e a * X b = X b * Q f e a := fun a b => by
    simp only [Q, sum_mul, mul_sum, smul_mul_assoc, mul_smul_comm]
    exact sum_congr rfl fun c _ => sum_congr rfl fun d _ => by rw [mul_assoc, hc, ← mul_assoc, hc, mul_assoc]
  have hTX : ∀ b, T f e * X b = X b * T f e := fun b => by
    rw [T, sum_mul, mul_sum]
    exact sum_congr rfl fun a _ => by rw [mul_assoc, hQX, ← mul_assoc, hc, mul_assoc]
  -- the cross term
  have hcross : L * T f e + T f e * L = (6 : ℂ) • ∑ a, Q f e a * X a := by
    rw [hL, sum_mul, mul_sum, ← sum_add_distrib, smul_sum]
    refine sum_congr rfl fun a _ => ?_
    rw [mul_assoc, ← hTX, ← mul_assoc, ← mul_assoc, e_T he hf, sub_mul, smul_mul_assoc]; abel
  -- the square of the linear term
  have hLL : (2 : ℂ) • (L * L) = (2 : ℂ) • ∑ a, X a * X a + I • ∑ a, Q f e a * X a := by
    have h1 : L * L = ∑ a, ∑ b, e a * e b * (X a * X b) := by
      rw [hL, sum_mul]; refine sum_congr rfl fun a _ => ?_
      rw [mul_sum]; refine sum_congr rfl fun b _ => ?_
      rw [mul_assoc, ← mul_assoc (X a), ← hc, mul_assoc, mul_assoc]
    have h2 : L * L = ∑ a, ∑ b, e b * e a * (X b * X a) := by rw [h1, sum_comm]
    have h3 : ∀ a b, e a * e b * (X a * X b) + e b * e a * (X b * X a) = e a * e b * (I • ∑ c, f a b c • X c) + δ b a • (X b * X a) := fun a b => by
      rw [← hX, swap he b a, sub_mul, smul_mul_assoc, one_mul, mul_sub]; abel
    have h4 : ∑ a, ∑ b, e a * e b * (I • ∑ c, f a b c • X c) = I • ∑ a, Q f e a * X a := by
      simp only [Q, mul_smul_comm, mul_sum, sum_mul, smul_mul_assoc, ← smul_sum]
      congr 1
      calc _ = ∑ a, ∑ c, ∑ b, f a b c • (e a * e b * X c) := sum_congr rfl fun a _ => sum_comm
        _ = ∑ c, ∑ a, ∑ b, f a b c • (e a * e b * X c) := sum_comm
        _ = _ := sum_congr rfl fun c _ => sum_congr rfl fun a _ => sum_congr rfl fun b _ => by rw [← hf.cyc c a b]
    rw [two_smul]; nth_rewrite 1 [h1]; rw [h2]
    simp only [← sum_add_distrib, h3]
    simp only [sum_add_distrib, h4, δ, ite_smul, zero_smul, sum_ite_eq', mem_univ, ite_true, ← smul_sum]
    abel
  have hD : D f e X * D f e X = L * L + (-I / 12) • (L * T f e + T f e * L) + ((-I / 12) * (-I / 12)) • (T f e * T f e) := by
    rw [D, ← hL]; simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_add, smul_smul]; abel
  have hLL' : L * L = ∑ a, X a * X a + (I / 2) • ∑ a, Q f e a * X a := by
    have := congrArg (fun x => (1 / 2 : ℂ) • x) hLL
    simp only [smul_smul, smul_add] at this
    norm_num at this; rw [this]; congr 2; ring
  rw [hD, hcross, T_T he hf, Q_square he hf, hLL', smul_smul, smul_smul, smul_smul, add_assoc, add_assoc]
  congr 1
  rw [← add_assoc, ← add_smul, show I / 2 + -I / 12 * 6 = 0 by ring, zero_smul, zero_add]
  congr 1
  rw [show -I / 12 * (-I / 12) = I * I / 144 by ring, I_mul_I]; ring

omit [DecidableEq ι] he in
/-- The sum of the squares commutes with every element of `W`. -/
theorem casimir_comm (hf : Group f) (hX : ∀ a b, X a * X b - X b * X a = I • ∑ c, f a b c • X c) (b : ι) :
    (∑ a, X a * X a) * X b = X b * ∑ a, X a * X a := by
  have h : ∀ a, X a * X a * X b = X b * (X a * X a) + I • ∑ c, (f a b c • (X a * X c) + f a b c • (X c * X a)) := fun a => by
    have h1 : X a * X b = X b * X a + I • ∑ c, f a b c • X c := by rw [← hX]; abel
    rw [mul_assoc, h1, mul_add, ← mul_assoc, h1, add_mul, mul_assoc, sum_add_distrib, smul_add, mul_smul_comm, smul_mul_assoc, mul_sum, sum_mul]
    simp only [mul_smul_comm, smul_mul_assoc]; abel
  have h0 : ∑ a, ∑ c, (f a b c • (X a * X c) + f a b c • (X c * X a)) = 0 := by
    simp only [sum_add_distrib]
    rw [sum_comm, ← sum_add_distrib]
    refine sum_eq_zero fun c _ => ?_
    rw [← sum_add_distrib]
    exact sum_eq_zero fun a _ => by rw [show f c b a = -f a b c by rw [hf.anti c b a, hf.cyc b c a, hf.cyc c a b]]; module
  have h1 : ∑ a, X a * X a * X b = ∑ a, X b * (X a * X a) + I • ∑ a, ∑ c, (f a b c • (X a * X c) + f a b c • (X c * X a)) := by
    rw [smul_sum, ← sum_add_distrib]; exact sum_congr rfl fun a _ => h a
  rw [sum_mul, mul_sum, h1, h0, smul_zero, add_zero]

end Directions

/-! ### Every compact `W` -/

section Compact

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {c : ι → ι → ι → ℝ} {e X : ι → E →ₗ[ℂ] E}

local notation "⟪" x ", " y "⟫" => inner ℂ x y

/-- **The length of `Dψ`**, for real commutators and symmetric `e`'s and `X`'s: `‖Dψ‖² = Σ ‖X_a ψ‖² + (Σ c²/24) ‖ψ‖²`. -/
theorem norm_D (hf : Group fun a b d => (c a b d : ℂ)) (he : ∀ a b, e a * e b + e b * e a = δ a b • (1 : E →ₗ[ℂ] E))
    (hX : ∀ a b, X a * X b - X b * X a = I • ∑ d, (c a b d : ℂ) • X d) (hc : ∀ a b, e a * X b = X b * e a)
    (hes : ∀ a, (e a).IsSymmetric) (hXs : ∀ a, (X a).IsSymmetric) (p : E) :
    ‖D (fun a b d => (c a b d : ℂ)) e X p‖ ^ 2 = ∑ a, ‖X a p‖ ^ 2 + (∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24 * ‖p‖ ^ 2 := by
  set f : ι → ι → ι → ℂ := fun a b d => (c a b d : ℂ) with hfdef
  have hQ : ∀ a x y, ⟪Q f e a x, y⟫ = -⟪x, Q f e a y⟫ := fun a x y => by
    simp only [Q, LinearMap.sum_apply, LinearMap.smul_apply, mul_apply_eq_comp, sum_inner, inner_sum, inner_smul_left, inner_smul_right]
    rw [sum_comm, ← sum_neg_distrib]
    refine sum_congr rfl fun b _ => ?_
    rw [← sum_neg_distrib]
    refine sum_congr rfl fun d _ => ?_
    rw [hes, hes, hf.anti' a d b, hfdef]; simp
  have hQe : ∑ a, Q f e a * e a = T f e := by
    rw [T]; refine sum_congr rfl fun a _ => ?_
    have h0 : ∀ d, f a a d = 0 := fun d => by linear_combination (1 / 2 : ℂ) * hf.anti a a d
    rw [Q_e he hf]; simp [h0]
  have hT : ∀ x y, ⟪T f e x, y⟫ = -⟪x, T f e y⟫ := fun x y => by
    nth_rewrite 2 [← hQe]
    simp only [T, LinearMap.sum_apply, mul_apply_eq_comp, sum_inner, inner_sum, ← sum_neg_distrib]
    exact sum_congr rfl fun a _ => by rw [hes, hQ]
  have hD : (D f e X).IsSymmetric := fun x y => by
    simp only [D, LinearMap.add_apply, LinearMap.smul_apply, inner_add_left, inner_add_right, inner_smul_left, inner_smul_right, hT]
    congr 1
    · simp only [LinearMap.sum_apply, mul_apply_eq_comp, sum_inner, inner_sum]
      refine sum_congr rfl fun a _ => ?_
      rw [hes, hXs, ← mul_apply_eq_comp, ← mul_apply_eq_comp, hc]
    · rw [show (starRingEnd ℂ) (-I / 12) = -(-I / 12) by rw [map_div₀, map_neg, conj_I, show (12 : ℂ) = ((12 : ℝ) : ℂ) by norm_num, conj_ofReal]; ring]; ring
  have re : ∀ x : E, (⟪x, x⟫).re = ‖x‖ ^ 2 := fun x => by rw [inner_self_eq_norm_sq_to_K]; norm_cast
  have h : ⟪D f e X p, D f e X p⟫ = ⟪p, (D f e X * D f e X) p⟫ := hD _ _
  have hF : (∑ a, ∑ b, ∑ d, f a b d ^ 2) / 24 = (((∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24 : ℝ) : ℂ) := by push_cast; rfl
  rw [← re, h, square he hf hX hc, LinearMap.add_apply, inner_add_right, Complex.add_re, LinearMap.smul_apply, one_apply_eq_self, inner_smul_right, hF,
    Complex.re_ofReal_mul, re]
  congr 1
  simp only [LinearMap.sum_apply, mul_apply_eq_comp, inner_sum, Complex.re_sum]
  exact sum_congr rfl fun a _ => by rw [← hXs a, re]

omit [DecidableEq ι] in
/-- The constant is 0 only when `W` commutes. -/
theorem constant_zero_iff : (∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24 = 0 ↔ ∀ a b d, c a b d = 0 := by
  rw [div_eq_zero_iff, or_iff_left (by norm_num), sum_eq_zero_iff_of_nonneg fun a _ => sum_nonneg fun b _ => sum_nonneg fun d _ => sq_nonneg _]
  constructor
  · intro h a b d
    have h1 := (sum_eq_zero_iff_of_nonneg fun b _ => sum_nonneg fun d _ => sq_nonneg _).1 (h a (mem_univ a)) b (mem_univ b)
    exact pow_eq_zero_iff two_ne_zero |>.1 ((sum_eq_zero_iff_of_nonneg fun d _ => sq_nonneg _).1 h1 d (mem_univ d))
  · intro h a _; simp [h]

/-- **The gap for every compact `W` that does not commute**: one number `m > 0` with `‖Dψ‖ ≥ m‖ψ‖` on every character. -/
theorem gap (hne : ∃ a b d, c a b d ≠ 0) : ∃ m : ℝ, 0 < m ∧ ∀ (e X : ι → E →ₗ[ℂ] E), (Group fun a b d => (c a b d : ℂ)) →
    (∀ a b, e a * e b + e b * e a = δ a b • (1 : E →ₗ[ℂ] E)) → (∀ a b, X a * X b - X b * X a = I • ∑ d, (c a b d : ℂ) • X d) →
    (∀ a b, e a * X b = X b * e a) → (∀ a, (e a).IsSymmetric) → (∀ a, (X a).IsSymmetric) →
    ∀ p, m * ‖p‖ ≤ ‖D (fun a b d => (c a b d : ℂ)) e X p‖ := by
  have hpos : 0 < (∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24 := by
    refine lt_of_le_of_ne (div_nonneg (sum_nonneg fun a _ => sum_nonneg fun b _ => sum_nonneg fun d _ => sq_nonneg _) (by norm_num)) fun h => ?_
    obtain ⟨a, b, d, h1⟩ := hne
    exact h1 (constant_zero_iff.1 h.symm a b d)
  refine ⟨√((∑ a, ∑ b, ∑ d, c a b d ^ 2) / 24), Real.sqrt_pos.2 hpos, fun e X hf he hX hc hes hXs p => ?_⟩
  refine le_of_sq_le_sq ?_ (norm_nonneg _)
  rw [mul_pow, Real.sq_sqrt hpos.le, norm_D hf he hX hc hes hXs]
  exact le_add_of_nonneg_left (sum_nonneg fun a _ => sq_nonneg _)

end Compact

end EveryW
