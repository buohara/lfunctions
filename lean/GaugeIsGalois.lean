import Mathlib.FieldTheory.Galois.Basic
import Mathlib.FieldTheory.PrimitiveElement
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Vandermonde
import Mathlib.RingTheory.Derivation.Basic
import Mathlib.RingTheory.Unramified.Field
import Mathlib.RingTheory.Kaehler.Basic
import Mathlib.Tactic

/-!
# Gauge is Galois

`D i = d i + A i`, with `d i` derivatives of a field `L` in any number of directions and `A i` a matrix over a smaller field `K`.
A solution is a `ψ` over `L` with `D i ψ = 0` for every `i`.  The solutions are the roots, the changes of frame by constants
are the gauge, and the permutations are the Galois group of `L` over `K`.
-/

open Matrix

namespace GaugeIsGalois

variable {K L ι n m : Type*} [Field K] [Field L] [Algebra K L] [Fintype n] [DecidableEq n]

/-- The derivative `D i = d i + A i` on the columns of `Ψ`. -/
def D (d : ι → Derivation ℤ L L) (A : ι → Matrix n n K) (i : ι) (Ψ : Matrix n m L) : Matrix n m L :=
  Ψ.map (d i) + (A i).map (algebraMap K L) * Ψ

omit [DecidableEq n] in
/-- The product rule on matrices. -/
theorem map_mul_d {l : Type*} (δ : Derivation ℤ L L) (M : Matrix l n L) (N : Matrix n m L) :
    (M * N).map δ = M.map δ * N + M * N.map δ := by
  ext a b
  rw [Matrix.add_apply, Matrix.map_apply, Matrix.mul_apply, Matrix.mul_apply, Matrix.mul_apply, map_sum,
    ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [Derivation.leibniz, smul_eq_mul, smul_eq_mul, Matrix.map_apply, Matrix.map_apply]
  ring

/-! ### The derivatives commute with Galois -/

/-- A derivative of `L` that keeps `K` commutes with every permutation of `L` over `K`. -/
theorem d_comm [Algebra.IsSeparable K L] (δ : Derivation ℤ L L)
    (hK : ∀ a : K, ∃ b : K, δ (algebraMap K L a) = algebraMap K L b) (σ : L ≃ₐ[K] L) (x : L) :
    δ (σ x) = σ (δ x) := by
  let ε : Derivation K L L := Derivation.mk'
    { toFun := fun x => σ.symm (δ (σ x)) - δ x
      map_add' := fun x y => by simp only [map_add]; ring
      map_smul' := fun a x => by
        obtain ⟨b, hb⟩ := hK a
        have hs : ∀ y : L, a • y = algebraMap K L a * y := fun y => Algebra.smul_def a y
        simp only [hs, map_mul, AlgEquiv.commutes, Derivation.leibniz, smul_eq_mul, hb, map_add,
          AlgEquiv.symm_apply_apply, RingHom.id_apply]
        ring }
    (fun x y => by
      simp only [LinearMap.coe_mk, AddHom.coe_mk, map_mul, Derivation.leibniz, smul_eq_mul, map_add,
        AlgEquiv.symm_apply_apply]
      ring)
  have h0 : ε = 0 := by
    have : Algebra.FormallyUnramified K L := Algebra.FormallyUnramified.of_isSeparable K L
    have : Subsingleton (Derivation K L L) := (KaehlerDifferential.linearMapEquivDerivation K L).symm.injective.subsingleton
    exact Subsingleton.elim _ _
  have h1 : σ.symm (δ (σ x)) - δ x = 0 := congrArg (fun e : Derivation K L L => e x) h0
  rw [sub_eq_zero] at h1
  rw [← h1, AlgEquiv.apply_symm_apply]

/-! ### From the derivative to the group -/

section Gauge

variable {d : ι → Derivation ℤ L L} (hd : ∀ i (σ : L ≃ₐ[K] L) x, d i (σ x) = σ (d i x))
include hd

omit [DecidableEq n] in
/-- Galois carries solutions to solutions of the same `D`. -/
theorem solution_moved {A : ι → Matrix n n K} {i : ι} {Ψ : Matrix n m L} (h : D d A i Ψ = 0) (σ : L ≃ₐ[K] L) :
    D d A i (Ψ.map σ) = 0 := by
  ext a b
  have := congrArg σ (congrFun (congrFun h a) b)
  simpa [D, Matrix.mul_apply, map_sum, map_mul, hd] using this

/-- **Gauge is Galois.**  Any number of directions, any size of `A`.  For a full set of solutions `Ψ`, each permutation `σ`
is a change of frame `C σ` that all the derivatives send to 0: `σ Ψ = Ψ C(σ)`.  When every constant lies in `K`, products go to
products, and when `Ψ` generates `L`, different permutations have different `C`. -/
theorem gauge_is_galois {A : ι → Matrix n n K} {Ψ : Matrix n n L} (hu : IsUnit Ψ) (h : ∀ i, D d A i Ψ = 0)
    (hc : ∀ x : L, (∀ i, d i x = 0) → x ∈ (algebraMap K L).range)
    (hg : IntermediateField.adjoin K (Set.range fun p : n × n => Ψ p.1 p.2) = ⊤) :
    ∃ C : (L ≃ₐ[K] L) →* GL n L, (∀ σ : L ≃ₐ[K] L, Ψ.map σ = Ψ * (C σ : Matrix n n L)) ∧
      (∀ σ i a b, d i ((C σ : Matrix n n L) a b) = 0) ∧ Function.Injective C := by
  have hdet := (Matrix.isUnit_iff_isUnit_det Ψ).1 hu
  obtain ⟨c, c_def⟩ : ∃ c : (L ≃ₐ[K] L) → Matrix n n L, ∀ σ : L ≃ₐ[K] L, c σ = Ψ⁻¹ * Ψ.map σ := ⟨_, fun _ => rfl⟩
  have hcΨ : ∀ σ : L ≃ₐ[K] L, Ψ.map σ = Ψ * c σ := fun σ => by
    rw [c_def, ← Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hdet, Matrix.one_mul]
  have hconst : ∀ σ i, (c σ).map (d i) = 0 := by
    intro σ i
    have h1 := solution_moved hd (h i) σ
    have h2 := h i
    rw [D, hcΨ, map_mul_d, ← Matrix.mul_assoc ((A i).map _)] at h1
    rw [D] at h2
    have h3 : Ψ * (c σ).map (d i) = 0 := by
      have : Ψ.map (d i) * c σ + (A i).map (algebraMap K L) * Ψ * c σ = 0 := by
        rw [← Matrix.add_mul, h2, Matrix.zero_mul]
      calc Ψ * (c σ).map (d i) = (Ψ.map (d i) * c σ + Ψ * (c σ).map (d i) + (A i).map (algebraMap K L) * Ψ * c σ)
            - (Ψ.map (d i) * c σ + (A i).map (algebraMap K L) * Ψ * c σ) := by abel
        _ = 0 := by rw [h1, this, sub_zero]
    calc (c σ).map (d i) = Ψ⁻¹ * (Ψ * (c σ).map (d i)) := by
          rw [← Matrix.mul_assoc, Matrix.nonsing_inv_mul _ hdet, Matrix.one_mul]
      _ = 0 := by rw [h3, Matrix.mul_zero]
  have hfix : ∀ σ τ : L ≃ₐ[K] L, (c τ).map σ = c τ := by
    intro σ τ; ext a b
    obtain ⟨k, hk⟩ := hc (c τ a b) fun i => congrFun (congrFun (hconst τ i) a) b
    rw [map_apply, ← hk, AlgEquiv.commutes]
  have hmul : ∀ σ τ, c (σ * τ) = c σ * c τ := by
    intro σ τ
    have e : Ψ.map (σ * τ) = (Ψ.map τ).map σ := by ext; simp
    have e2 : (Ψ * c τ).map σ = Ψ.map σ * (c τ).map σ := by ext; simp [Matrix.mul_apply, map_sum]
    calc c (σ * τ) = Ψ⁻¹ * (Ψ.map σ * (c τ).map σ) := by rw [c_def, e, ← e2, ← hcΨ]
      _ = c σ * c τ := by rw [hfix, c_def σ, Matrix.mul_assoc]
  have hone : c 1 = 1 := by
    have : Ψ.map (1 : L ≃ₐ[K] L) = Ψ := by ext; simp
    rw [c_def, this, Matrix.nonsing_inv_mul _ hdet]
  let C : (L ≃ₐ[K] L) →* GL n L := MonoidHom.toHomUnits ⟨⟨c, hone⟩, hmul⟩
  have hC : ∀ σ, (C σ : Matrix n n L) = c σ := fun σ => rfl
  refine ⟨C, fun σ => by rw [hC]; exact hcΨ σ, fun σ i a b => ?_, ?_⟩
  · rw [hC]; exact congrFun (congrFun (hconst σ i) a) b
  · rw [injective_iff_map_eq_one]
    intro σ hσ
    have h1 : Ψ.map σ = Ψ := by rw [hcΨ, ← hC, hσ]; simp
    ext x
    have hx : x ∈ IntermediateField.adjoin K (Set.range fun p : n × n => Ψ p.1 p.2) := by rw [hg]; trivial
    induction hx using IntermediateField.adjoin_induction with
    | mem x hx => obtain ⟨p, rfl⟩ := hx; exact congrFun (congrFun h1 p.1) p.2
    | algebraMap x => simp
    | add x y _ _ hx hy => simpa using congrArg₂ (· + ·) hx hy
    | inv x _ hx => simpa using congrArg (·⁻¹) hx
    | mul x y _ _ hx hy => simpa using congrArg₂ (· * ·) hx hy

end Gauge

/-! ### From the group to the derivative -/

/-- **Every Galois extension comes from a `D`, with the roots as its solutions.**  `θ` generates `L` over `K`.  There is one `A` over
`K` for which each root `σ θ` gives a solution `(1, σθ, (σθ)², …)`.  The solutions are independent, and `τ` carries the solution
of the root `σ θ` to the solution of the root `τ σ θ`. -/
theorem roots_are_solutions [FiniteDimensional K L] [IsGalois K L] {d : ι → Derivation ℤ L L}
    (hd : ∀ i (σ : L ≃ₐ[K] L) x, d i (σ x) = σ (d i x)) {θ : L} (hθ : IntermediateField.adjoin K {θ} = ⊤)
    {N : ℕ} (e : Fin N ≃ (L ≃ₐ[K] L)) :
    let ψ : (L ≃ₐ[K] L) → Fin N → L := fun σ j => σ θ ^ (j : ℕ)
    ∃ A : ι → Matrix (Fin N) (Fin N) K,
      (∀ i, D d A i (Matrix.of fun j σ => ψ σ j) = 0) ∧ LinearIndependent L ψ ∧ ∀ τ σ, (fun j => τ (ψ σ j)) = ψ (τ * σ) := by
  intro ψ
  have hinj : Function.Injective fun σ : L ≃ₐ[K] L => σ θ := by
    intro σ τ h
    ext x
    have hx : x ∈ IntermediateField.adjoin K {θ} := by rw [hθ]; trivial
    induction hx using IntermediateField.adjoin_induction with
    | mem x hx => rw [Set.mem_singleton_iff.1 hx]; exact h
    | algebraMap x => simp
    | add x y _ _ hx hy => simpa using congrArg₂ (· + ·) hx hy
    | inv x _ hx => simpa using congrArg (·⁻¹) hx
    | mul x y _ _ hx hy => simpa using congrArg₂ (· * ·) hx hy
  let M : Matrix (Fin N) (Fin N) L := Matrix.of fun j k => ψ (e k) j
  have hMv : M = (vandermonde fun k => e k θ)ᵀ := by ext j k; simp [M, ψ, vandermonde]
  have hdet : IsUnit M.det := by
    rw [hMv, det_transpose, isUnit_iff_ne_zero, det_vandermonde_ne_zero_iff]
    exact hinj.comp e.injective
  have hmove : ∀ τ : L ≃ₐ[K] L, ∃ π : Fin N ≃ Fin N, M.map τ = M.submatrix id π := fun τ =>
    ⟨(e.trans (Equiv.mulLeft τ)).trans e.symm, by ext j k; simp [M, ψ]⟩
  let B : ι → Matrix (Fin N) (Fin N) L := fun i => -(M.map (d i) * M⁻¹)
  have hB : ∀ i a b, B i a b ∈ Set.range (algebraMap K L) := by
    intro i a b
    rw [IsGalois.mem_range_algebraMap_iff_fixed]
    intro τ
    obtain ⟨π, hπ⟩ := hmove τ
    have h1 : (M.map (d i)).map τ = (M.map (d i)).submatrix id π := by
      ext j k
      have := congrFun (congrFun hπ j) k
      simp only [map_apply, submatrix_apply, id] at this ⊢
      rw [← hd, this]
    have h2 : (M⁻¹).map τ = (M⁻¹).submatrix π id := by
      have h3 : (M⁻¹).map τ = (M.map τ)⁻¹ := by
        symm; apply Matrix.inv_eq_right_inv
        have : M.map τ * (M⁻¹).map τ = (M * M⁻¹).map τ := by ext; simp [Matrix.mul_apply, map_sum]
        rw [this, Matrix.mul_nonsing_inv _ hdet]
        ext i j; simp [Matrix.one_apply, apply_ite τ]
      rw [h3, hπ]
      have := Matrix.inv_submatrix_equiv M (Equiv.refl _) π
      simpa using this
    have h4 : (M.map (d i) * M⁻¹).map τ = M.map (d i) * M⁻¹ := by
      have : (M.map (d i) * M⁻¹).map τ = (M.map (d i)).map τ * (M⁻¹).map τ := by ext; simp [Matrix.mul_apply, map_sum]
      rw [this, h1, h2, Matrix.submatrix_mul_equiv, Matrix.submatrix_id_id]
    have := congrFun (congrFun h4 a) b
    simpa [B] using this
  choose A hA using hB
  have hsol : ∀ i, M.map (d i) + (Matrix.of (A i)).map (algebraMap K L) * M = 0 := by
    intro i
    have : (Matrix.of (A i)).map (algebraMap K L) = B i := by ext a b; exact hA i a b
    rw [this]
    simp only [B]
    rw [Matrix.neg_mul, Matrix.mul_assoc, Matrix.nonsing_inv_mul _ hdet, Matrix.mul_one, add_neg_cancel]
  refine ⟨fun i => Matrix.of (A i), fun i => ?_, ?_, fun τ σ => ?_⟩
  · ext j σ
    have := congrFun (congrFun (hsol i) j) (e.symm σ)
    simpa [D, M, Matrix.mul_apply] using this
  · have h0 : IsUnit Mᵀ := by rw [Matrix.isUnit_iff_isUnit_det, det_transpose]; exact hdet
    have h1 : LinearIndependent L Mᵀ.row := Matrix.linearIndependent_row_iff_isUnit.2 h0
    have h2 : Mᵀ.row = ψ ∘ e := by ext k j; simp [M, Matrix.row]
    rw [h2] at h1
    exact (linearIndependent_equiv e).1 h1
  · ext j; simp [ψ]

/-! ### Curvature -/

/-- **A full set of solutions leaves no curvature**: `F = dA + A∧A = 0`, in any number of directions. -/
theorem flat {d : ι → Derivation ℤ L L} (hdd : ∀ i j x, d i (d j x) = d j (d i x)) {A : ι → Matrix n n K}
    {Ψ : Matrix n n L} (hu : IsUnit Ψ) (h : ∀ i, D d A i Ψ = 0) (i j : ι) :
    let B : ι → Matrix n n L := fun i => (A i).map (algebraMap K L)
    (B j).map (d i) - (B i).map (d j) + (B i * B j - B j * B i) = 0 := by
  intro B
  have hs : ∀ i, Ψ.map (d i) = -(B i * Ψ) := fun i => eq_neg_of_add_eq_zero_left (h i)
  have key : ∀ i j, (Ψ.map (d j)).map (d i) = -((B j).map (d i) * Ψ) + B j * B i * Ψ := by
    intro i j
    have : (-(B j * Ψ)).map (d i) = -((B j * Ψ).map (d i)) := by ext; simp
    rw [hs j, this, map_mul_d, hs i, Matrix.mul_neg, Matrix.mul_assoc]; abel
  have hsym : (Ψ.map (d j)).map (d i) = (Ψ.map (d i)).map (d j) := by ext; simp [hdd i j]
  rw [key i j, key j i] at hsym
  have h0 : ((B j).map (d i) - (B i).map (d j) + (B i * B j - B j * B i)) * Ψ = 0 := by
    simp only [Matrix.add_mul, Matrix.sub_mul]
    have := sub_eq_zero.2 hsym
    rw [← neg_eq_zero, ← this]; abel
  exact (hu.mul_left_eq_zero).1 h0

end GaugeIsGalois
