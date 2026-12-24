import Mathlib.FieldTheory.RatFunc.Basic
import Mathlib.FieldTheory.Separable
import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.NumberTheory.LegendreSymbol.Basic
import Mathlib.RingTheory.Polynomial.Eisenstein.Criterion
import Mathlib.RingTheory.Polynomial.GaussLemma
import Mathlib.Tactic

/-!
# Mass as ramification

`D = Σ eᵢ (∂ᵢ + Aᵢ)` in space, on a wave with the numbers `k = (k₁, k₂, k₃)`, with the constant field `Aᵢ = a σᵢ` of
SU(2).  The parts of `A` do not commute when `a ≠ 0`.  The numbers of `D` are the roots of
`((X - a)² - k²) ((X + a)² - (k² + m²))` with `m = 2a`.  The second factor is an extension of degree two of the field of
`k²`, and it ramifies at `k² = -m²` alone.
-/

open Matrix Polynomial
open scoped Kronecker

namespace Ramification

variable {F : Type*} [Field F]

/-! ### The derivative and its characteristic equation -/

/-- The three directions, with `i` a root of -1. They serve for space and for the group. -/
def s (i : F) : Fin 3 → Matrix (Fin 2) (Fin 2) F := ![!![0, 1; 1, 0], !![0, -i; i, 0], !![1, 0; 0, -1]]

/-- `Σ eᵢ (kᵢ + Aᵢ)` with `Aᵢ = a σᵢ`: space on the left of `⊗`, the group on the right. -/
def D (i a : F) (k : Fin 3 → F) : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) F :=
  ∑ j, s i j ⊗ₖ (k j • (1 : Matrix (Fin 2) (Fin 2) F) + a • s i j)

/-- The square of the wave's number. -/
def sq (k : Fin 3 → F) : F := k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2

/-- **The characteristic equation of `D`**, for a wave in any direction. -/
theorem det_D {i : F} (hi : i ^ 2 = -1) (a l : F) (k : Fin 3 → F) :
    (Matrix.scalar _ l - D i a k).det = ((l - a) ^ 2 - sq k) * ((l + a) ^ 2 - (sq k + (2 * a) ^ 2)) := by
  let e : Fin 4 ≃ Fin 2 × Fin 2 := (finProdFinEquiv (m := 2) (n := 2)).symm
  have h4 : (Matrix.scalar _ l - D i a k).submatrix e e =
      !![l - k 2 - a, 0, -(k 0 - i * k 1), 0;
         0, l - k 2 + a, -(2 * a), -(k 0 - i * k 1);
         -(k 0 + i * k 1), -(2 * a), l + k 2 + a, 0;
         0, -(k 0 + i * k 1), 0, l + k 2 - a] := by
    ext x y
    fin_cases x <;> fin_cases y <;>
      simp [e, D, s, Fin.sum_univ_three, finProdFinEquiv, Fin.divNat, Fin.modNat, Matrix.scalar_apply] <;>
      first | ring1 | linear_combination (-a) * hi | linear_combination a * hi
  rw [← Matrix.det_submatrix_equiv_self e, h4]
  simp [Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove, sq]
  linear_combination ((k 1) ^ 4 * i ^ 2 - 2 * a ^ 2 * (k 1) ^ 2 + 2 * l ^ 2 * (k 1) ^ 2 - 2 * (k 0) ^ 2 * (k 1) ^ 2
    - (k 1) ^ 4 - 2 * (k 1) ^ 2 * (k 2) ^ 2) * hi

/-- The parts of `A` commute exactly when the mass `2a` is 0. -/
theorem commute_iff (h2 : (2 : F) ≠ 0) {i : F} (hi : i ^ 2 = -1) (a : F) :
    (a • s i 0) * (a • s i 1) = (a • s i 1) * (a • s i 0) ↔ 2 * a = 0 := by
  have hi0 : i ≠ 0 := by rintro rfl; norm_num at hi
  constructor
  · intro h
    have h00 := congrFun (congrFun h 0) 0
    simp [s, Matrix.mul_apply, Fin.sum_univ_two] at h00
    have : i * (2 * a) * a = 0 := by linear_combination h00
    rcases mul_eq_zero.1 this with h | h
    · exact (mul_eq_zero.1 h).resolve_left hi0
    · simp [h]
  · intro h
    simp [(mul_eq_zero.1 h).resolve_left h2]

/-- Light: the parts `cᵢ` of `A` are numbers.  Then `D² = |k + c|²`, with no mass term. -/
theorem light {i : F} (hi : i ^ 2 = -1) (k c : Fin 3 → F) :
    (∑ j, (k j + c j) • s i j) * (∑ j, (k j + c j) • s i j) = sq (k + c) • (1 : Matrix (Fin 2) (Fin 2) F) := by
  ext x y
  fin_cases x <;> fin_cases y <;> simp [s, Fin.sum_univ_three, Matrix.mul_apply, Fin.sum_univ_two, sq]
  · linear_combination (-(k 1 + c 1) ^ 2) * hi
  · ring
  · ring
  · linear_combination (-(k 1 + c 1) ^ 2) * hi

/-! ### The extension and its ramification -/

/-- The equation of the mixed numbers, counted from the centre of the pair, at the value `t` of `k²`. -/
noncomputable def E (m t : F) : F[X] := X ^ 2 - C (t + m ^ 2)

/-- **Mass is where the extension ramifies**: the two roots meet at `k² = -m²` and nowhere else. -/
theorem ramified_iff (h2 : (2 : F) ≠ 0) (m t : F) : ¬ (E m t).Separable ↔ t = -m ^ 2 := by
  constructor
  · intro h
    by_contra ht
    refine h (separable_X_pow_sub_C _ (by exact_mod_cast h2) fun h0 => ht ?_)
    linear_combination h0
  · rintro rfl h
    have hs := h.squarefree X ⟨1, by simp [E, pow_two]⟩
    exact not_isUnit_X hs

/-- The extension ramifies at `k² = 0` exactly when there is no mass. -/
theorem ramified_at_zero_iff (h2 : (2 : F) ≠ 0) (m : F) : ¬ (E m 0).Separable ↔ m = 0 := by
  rw [ramified_iff h2, eq_comm, neg_eq_zero, pow_eq_zero_iff two_ne_zero]

/-- **For the field above: the extension ramifies at `k² = 0` exactly when the parts of `A` commute.** -/
theorem ramified_at_zero_iff_commute (h2 : (2 : F) ≠ 0) {i : F} (hi : i ^ 2 = -1) (a : F) :
    ¬ (E (2 * a) 0).Separable ↔ (a • s i 0) * (a • s i 1) = (a • s i 1) * (a • s i 0) := by
  rw [ramified_at_zero_iff h2, commute_iff h2 hi]

/-- A root of a prime number `u` has to be adjoined (Eisenstein). -/
theorem irreducible_root {R : Type*} [CommRing R] [IsDomain R] {u : R} (hp : Prime u) :
    Irreducible (X ^ 2 - C u : R[X]) := by
  have hm : (X ^ 2 - C u : R[X]).Monic := monic_X_pow_sub_C _ two_ne_zero
  have hd : (X ^ 2 - C u : R[X]).degree = 2 := degree_X_pow_sub_C two_pos _
  refine irreducible_of_eisenstein_criterion (P := Ideal.span {u})
    ((Ideal.span_singleton_prime hp.ne_zero).2 hp) ?_ ?_ (by rw [hd]; norm_num) ?_ hm.isPrimitive
  · rw [hm.leadingCoeff, Ideal.mem_span_singleton]
    exact fun h => hp.not_isUnit (isUnit_of_dvd_one h)
  · intro n hn
    rw [hd] at hn
    have hn2 : n < 2 := by exact_mod_cast hn
    rw [Ideal.mem_span_singleton]
    interval_cases n
    · simp [coeff_X_pow]
    · simp [coeff_X_pow]
  · rw [Ideal.span_singleton_pow, Ideal.mem_span_singleton]
    rintro ⟨q, hq⟩
    have h0 : -u = u ^ 2 * q := by simpa [coeff_X_pow] using hq
    have h2 := (mul_eq_zero.1 (show u * (u * q + 1) = 0 by linear_combination -h0)).resolve_left hp.ne_zero
    exact hp.not_isUnit (isUnit_of_dvd_one ⟨-q, by linear_combination h2⟩)

/-- **It is a true extension**: over the field of rational functions of `t = k²`, no root of `t + m²` is present. -/
theorem irreducible_E (m : F) :
    Irreducible (X ^ 2 - C (algebraMap F[X] (RatFunc F) (X + C (m ^ 2))) : (RatFunc F)[X]) := by
  have hp : Prime (X + C (m ^ 2) : F[X]) := by
    have := prime_X_sub_C (R := F) (-(m ^ 2))
    rwa [C_neg, sub_neg_eq_add] at this
  generalize (X + C (m ^ 2) : F[X]) = u at hp ⊢
  have h := ((monic_X_pow_sub_C u two_ne_zero).irreducible_iff_irreducible_map_fraction_map
    (K := RatFunc F)).1 (irreducible_root hp)
  rwa [Polynomial.map_sub, Polynomial.map_pow, map_X, map_C] at h

/-! ### The part with no rotation -/

/-- The mixed block of `D` along the wave, counted from its centre. -/
def B (k a : F) : Matrix (Fin 2) (Fin 2) F := !![k, 2 * a; 2 * a, -k]

theorem B_sq (k a : F) : B k a * B k a = (k ^ 2 + (2 * a) ^ 2) • (1 : Matrix (Fin 2) (Fin 2) F) := by
  ext x y; fin_cases x <;> fin_cases y <;> simp [B, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

/-- At the ramified point the block is not 0 and its square is 0. -/
theorem no_rotation {k a : F} (ha : 2 * a ≠ 0) (hk : k ^ 2 = -(2 * a) ^ 2) : B k a ≠ 0 ∧ B k a * B k a = 0 := by
  refine ⟨fun h => ha (by simpa [B] using congrFun (congrFun h 0) 1), ?_⟩
  rw [B_sq, hk]; simp

/-! ### Frobenius -/

/-- **Frobenius at an odd prime `p`** multiplies a root of `c = k² + m²` by the sign of `c` at `p`: 1 when the root is
in the field of `p`, -1 when it has to be adjoined, 0 when `p` divides `c`. -/
theorem frobenius_root (p : ℕ) [Fact p.Prime] (hp : p ≠ 2) [CharP F p] (c : ℤ) {r : F} (hr : r ^ 2 = c) :
    r ^ p = (legendreSym p c : F) * r := by
  have hodd := (Fact.out : p.Prime).eq_two_or_odd.resolve_left hp
  have h1 : r ^ p = (c : F) ^ (p / 2) * r := by
    conv_lhs => rw [← Nat.div_add_mod p 2, hodd, pow_succ, pow_mul, hr]
  have h3 := congrArg (ZMod.castHom (dvd_refl p) F) (legendreSym.eq_pow p c)
  simp only [map_intCast, map_pow] at h3
  rw [h1, h3]

/-! ### Over the real numbers -/

/-- The mixed numbers are never 0 when `a ≠ 0`. -/
theorem mixed_ne_zero {a t l : ℝ} (ha : a ≠ 0) (ht : 0 ≤ t) (h : (l + a) ^ 2 = t + (2 * a) ^ 2) : l ≠ 0 := by
  rintro rfl
  have := pow_pos (abs_pos.2 ha) 2
  rw [sq_abs] at this
  nlinarith

/-- What is left: the other two numbers of `D` are `a ± |k|`, and one of them is 0 exactly at `k² = a²`. -/
theorem zero_iff {a t : ℝ} (ha : a ≠ 0) (ht : 0 ≤ t) :
    ((0 - a) ^ 2 - t) * ((0 + a) ^ 2 - (t + (2 * a) ^ 2)) = 0 ↔ t = a ^ 2 := by
  constructor
  · intro h
    rcases mul_eq_zero.1 h with h | h
    · linarith [h]
    · exact absurd rfl (mixed_ne_zero (l := 0) ha ht (by linarith))
  · rintro rfl; ring

end Ramification
