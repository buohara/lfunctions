import Mathlib.FieldTheory.AlgebraicClosure
import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
import Mathlib.LinearAlgebra.Matrix.ToLin
import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.NumberTheory.LegendreSymbol.QuadraticReciprocity
import Mathlib.Algebra.CharP.Frobenius
import Mathlib.Tactic

/-!
# One derivative gives waves and algebraic numbers together

`D = ∇ + A` over a space with any finite set `ι` of directions, with `A` in any group `G`.
`P` is the set of points, `τ i` the step in the direction `i`, `e i` the matrix of the direction `i`, `U i x` in `G` the
field on the step from `x`, and `ρ` a matrix form of `G`.  The field may change from point to point and its curvature is free.
A solution of `D ψ = lam ψ` is a pair: a wave `ψ` and a number `lam`.
-/

open Matrix

namespace WaveNumber

variable {P ι s n G Ω Ω' : Type*} [Fintype ι] [Fintype s] [Fintype n] [DecidableEq n] [Group G] [Field Ω] [Field Ω']

/-- The derivative, with the field on the steps. -/
def D (τ : ι → P → P) (e : ι → Matrix s s Ω) (ρ : G →* Matrix n n Ω) (U : ι → P → G) :
    (P × s × n → Ω) →ₗ[Ω] (P × s × n → Ω) where
  toFun ψ k := ∑ i, ∑ b, e i k.2.1 b * (∑ d, ρ (U i k.1) k.2.2 d * ψ (τ i k.1, b, d) - ψ (k.1, b, k.2.2))
  map_add' ψ φ := by
    funext k
    simp only [Pi.add_apply, ← Finset.sum_add_distrib, mul_add]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.sum_add_distrib]; ring
  map_smul' c ψ := by
    funext k
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun b _ => ?_
    have : ∑ d, ρ (U i k.1) k.2.2 d * (c * ψ (τ i k.1, b, d)) = c * ∑ d, ρ (U i k.1) k.2.2 d * ψ (τ i k.1, b, d) := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => by ring
    rw [this]; ring

/-- `D = ∇ + A`, with `∇` the difference along each step and `A = ρ(U) - 1`. -/
theorem D_eq_nabla_add_A (τ : ι → P → P) (e : ι → Matrix s s Ω) (ρ : G →* Matrix n n Ω) (U : ι → P → G)
    (ψ : P × s × n → Ω) (x : P) (a : s) (c : n) :
    D τ e ρ U ψ (x, a, c) = ∑ i, ∑ b, e i a b * ((ψ (τ i x, b, c) - ψ (x, b, c)) +
      ∑ d, (ρ (U i x) - 1) c d * ψ (τ i x, b, d)) := by
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun b _ => ?_
  have : ∑ d, (1 : Matrix n n Ω) c d * ψ (τ i x, b, d) = ψ (τ i x, b, c) := by simp [Matrix.one_apply]
  simp only [Matrix.sub_apply, sub_mul, Finset.sum_sub_distrib, this]
  ring

/-- A wave together with its number. -/
def IsPair (T : (P × s × n → Ω) →ₗ[Ω] (P × s × n → Ω)) (lam : Ω) (ψ : P × s × n → Ω) : Prop :=
  ψ ≠ 0 ∧ T ψ = lam • ψ

/-- A map of numbers applied to the matrix form of `G`. -/
def move (σ : Ω →+* Ω') (ρ : G →* Matrix n n Ω) : G →* Matrix n n Ω' := (σ.mapMatrix (m := n)).toMonoidHom.comp ρ

/-- **Galois moves the wave and the number together.**  Any number of directions, any group, any field `U`, any
curvature, and any set of points, finite or not. -/
theorem galois_pair (σ : Ω →+* Ω') {τ : ι → P → P} {e : ι → Matrix s s Ω} {ρ : G →* Matrix n n Ω} {U : ι → P → G}
    {lam : Ω} {ψ : P × s × n → Ω} (h : IsPair (D τ e ρ U) lam ψ) :
    IsPair (D τ (fun i => (e i).map σ) (move σ ρ) U) (σ lam) (σ ∘ ψ) := by
  refine ⟨fun h0 => h.1 (funext fun k => σ.injective (by simpa using congrFun h0 k)), funext fun k => ?_⟩
  have hk := congrArg σ (congrFun h.2 k)
  simpa [D, move, map_sum, map_mul, map_sub] using hk

/-- When `σ` keeps the entries of `D`, it carries the solutions of `D` to solutions of the same `D`. -/
theorem galois_pair_same (σ : Ω →+* Ω) {τ : ι → P → P} {e : ι → Matrix s s Ω} {ρ : G →* Matrix n n Ω} {U : ι → P → G}
    (he : ∀ i a b, σ (e i a b) = e i a b) (hρ : ∀ g c d, σ (ρ g c d) = ρ g c d)
    {lam : Ω} {ψ : P × s × n → Ω} (h : IsPair (D τ e ρ U) lam ψ) : IsPair (D τ e ρ U) (σ lam) (σ ∘ ψ) := by
  have h' := galois_pair σ h
  have h1 : (fun i => (e i).map σ) = e := by funext i; ext a b; exact he i a b
  have h2 : move σ ρ = ρ := by ext g c d; exact hρ g c d
  rwa [h1, h2] at h'

/-- **The number is algebraic**, on a finite set of points, when the entries of `D` are. -/
theorem number_algebraic (K : Type*) [Field K] [Algebra K Ω] [Finite P] {τ : ι → P → P} {e : ι → Matrix s s Ω}
    {ρ : G →* Matrix n n Ω} {U : ι → P → G} (he : ∀ i a b, IsAlgebraic K (e i a b))
    (hρ : ∀ g c d, IsAlgebraic K (ρ g c d)) {lam : Ω} {ψ : P × s × n → Ω} (h : IsPair (D τ e ρ U) lam ψ) :
    IsAlgebraic K lam := by
  classical
  have := Fintype.ofFinite P
  let E := algebraicClosure K Ω
  let M := LinearMap.toMatrix' (D τ e ρ U)
  have hM : ∀ j k, M j k ∈ E := by
    intro j k
    change LinearMap.toMatrix' (D τ e ρ U) j k ∈ E
    rw [LinearMap.toMatrix'_apply]
    have hs : ∀ l, (Pi.single k (1 : Ω) : P × s × n → Ω) l ∈ E := by
      intro l; rw [Pi.single_apply]; split_ifs; exacts [E.one_mem, E.zero_mem]
    refine sum_mem fun i _ => sum_mem fun b _ => mul_mem (mem_algebraicClosure_iff.2 (he _ _ _)) (sub_mem ?_ (hs _))
    exact sum_mem fun d _ => mul_mem (mem_algebraicClosure_iff.2 (hρ _ _ _)) (hs _)
  let M' : Matrix (P × s × n) (P × s × n) E := fun j k => ⟨M j k, hM j k⟩
  have hMM : M'.map (algebraMap E Ω) = M := rfl
  have hv : M *ᵥ ψ = lam • ψ := by rw [LinearMap.toMatrix'_mulVec]; exact h.2
  have hdet : (Matrix.scalar _ lam - M).det = 0 := by
    refine Matrix.exists_mulVec_eq_zero_iff.1 ⟨ψ, h.1, ?_⟩
    rw [Matrix.sub_mulVec, hv]
    funext k; simp [Matrix.scalar_apply]
  have hint : IsIntegral E lam := by
    refine ⟨M'.charpoly, M'.charpoly_monic, ?_⟩
    rw [← Polynomial.eval_map, ← Matrix.charpoly_map, hMM, Matrix.eval_charpoly, hdet]
  have : Algebra.IsAlgebraic K E := algebraicClosure.isAlgebraic K Ω
  exact hint.isAlgebraic.restrictScalars K

/-! ### Two steps that do not commute -/

/-- `X = (1, 0; 0, -1)`. -/
def X (F : Type*) [Field F] : Matrix (Fin 2) (Fin 2) F := !![1, 0; 0, -1]
/-- `Y = (0, 1; 1, 0)`. -/
def Y (F : Type*) [Field F] : Matrix (Fin 2) (Fin 2) F := !![0, 1; 1, 0]

variable {F : Type*} [Field F]

/-- The closed word is `-1`. -/
theorem word : X F * Y F = -(Y F * X F) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [X, Y]

theorem square : (X F + Y F) * (X F + Y F) = 2 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [X, Y, Matrix.mul_apply, Fin.sum_univ_two, Matrix.ofNat_apply] <;> norm_num

/-- A root `r` of 2 and its wave `(1, r - 1)`. -/
theorem pair {r : F} (hr : r ^ 2 = 2) : (X F + Y F) *ᵥ ![1, r - 1] = r • ![1, r - 1] := by
  ext i; fin_cases i
  · simp [X, Y, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  · simp [X, Y, Matrix.mulVec, dotProduct, Fin.sum_univ_two]; linear_combination -hr

/-- **Frobenius at `p`** keeps the number and its wave when `p = ±1` modulo 8, and otherwise carries them to `-r` and
the wave of `-r`. -/
theorem frobenius_pair (p : ℕ) [Fact p.Prime] (hp : p ≠ 2) [CharP F p] {r : F} (hr : r ^ 2 = 2) :
    if p % 8 = 1 ∨ p % 8 = 7 then (r ^ p = r ∧ (fun i => (![1, r - 1] : Fin 2 → F) i ^ p) = ![1, r - 1])
    else (r ^ p = -r ∧ (fun i => (![1, r - 1] : Fin 2 → F) i ^ p) = ![1, -r - 1]) := by
  have hF : (r - 1) ^ p = r ^ p - 1 := by rw [sub_pow_char, one_pow]
  have key : r ^ p = if p % 8 = 1 ∨ p % 8 = 7 then r else -r := by
    have hodd := (Fact.out : p.Prime).eq_two_or_odd.resolve_left hp
    have h1 : r ^ p = 2 ^ (p / 2) * r := by
      conv_lhs => rw [← Nat.div_add_mod p 2, hodd, pow_succ, pow_mul, hr]
    have h2ne : (2 : ZMod p) ≠ 0 := by
      intro h
      have := (ZMod.natCast_eq_zero_iff 2 p).1 (by exact_mod_cast h)
      exact hp ((Nat.prime_dvd_prime_iff_eq Fact.out Nat.prime_two).1 this)
    have hcast : (2 : F) ^ (p / 2) = ZMod.castHom dvd_rfl F ((2 : ZMod p) ^ (p / 2)) := by
      rw [map_pow, map_ofNat]
    rw [h1, hcast]
    split_ifs with h
    · rw [(ZMod.euler_criterion p h2ne).1 ((ZMod.exists_sq_eq_two_iff hp).2 h)]; simp
    · have := (ZMod.pow_div_two_eq_neg_one_or_one p h2ne).resolve_left
        fun h' => h ((ZMod.exists_sq_eq_two_iff hp).1 ((ZMod.euler_criterion p h2ne).2 h'))
      rw [this]; simp
  split_ifs at key ⊢ with h <;> refine ⟨key, ?_⟩ <;> ext i <;> fin_cases i <;> simp [hF, key]

end WaveNumber
