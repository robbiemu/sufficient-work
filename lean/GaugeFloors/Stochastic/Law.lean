module

public import FixedGridQuantization.Ternary
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite adjacent-rounding laws. An outcome records both code factors, including when
distinct pairs have the same product. The risk always uses the original real target. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open FixedGridQuantization Matrix
open scoped BigOperators

abbrev Plane (R : Type*) := Matrix (Fin 2) (Fin 2) R

noncomputable def ray (t : ℝ) : Plane ℝ := !![1-t,t;t,1-t]

noncomputable def clip (x : ℝ) : ℝ := min 1 (max (-1) x)

/-- Only zero and the endpoint with the sign of the raw coefficient may have mass. -/
def Adjacent (x : ℝ) (u : ℤ) : Prop :=
  u = 0 ∨ (u = 1 ∧ 0 < x) ∨ (u = -1 ∧ x < 0)

structure Law (Ω : Type*) [Fintype Ω] where
  mass : Ω → ℝ
  nonneg : ∀ a, 0 ≤ mass a
  total : ∑ a, mass a = 1

namespace Law

variable {Ω : Type*} [Fintype Ω] (μ : Law Ω)

noncomputable def expect (f : Ω → ℝ) : ℝ := ∑ a, μ.mass a * f a

theorem expect_const (c : ℝ) : μ.expect (fun _ ↦ c) = c := by
  simp [expect, ← Finset.sum_mul, μ.total]

theorem expect_add (f g : Ω → ℝ) :
    μ.expect (fun a ↦ f a + g a) = μ.expect f + μ.expect g := by
  simp [expect, mul_add, Finset.sum_add_distrib]

theorem expect_sub (f g : Ω → ℝ) :
    μ.expect (fun a ↦ f a - g a) = μ.expect f - μ.expect g := by
  simp [expect, mul_sub, Finset.sum_sub_distrib]

theorem expect_smul (c : ℝ) (f : Ω → ℝ) :
    μ.expect (fun a ↦ c * f a) = c * μ.expect f := by
  simp only [expect, Finset.mul_sum]
  exact Finset.sum_congr rfl (fun _ _ ↦ by ring)

theorem expect_sum {I : Type*} [Fintype I] (f : I → Ω → ℝ) :
    μ.expect (fun a ↦ ∑ i, f i a) = ∑ i, μ.expect (f i) := by
  simp only [expect, Finset.mul_sum]
  rw [Finset.sum_comm]

theorem expect_mono_of_pos {f g : Ω → ℝ}
    (h : ∀ a, 0 < μ.mass a → f a ≤ g a) : μ.expect f ≤ μ.expect g := by
  refine Finset.sum_le_sum fun a _ ↦ ?_
  by_cases ha : 0 < μ.mass a
  · exact mul_le_mul_of_nonneg_left (h a ha) (μ.nonneg a)
  · have hz : μ.mass a = 0 := le_antisymm (le_of_not_gt ha) (μ.nonneg a)
    simp [hz]

theorem expect_mono {f g : Ω → ℝ} (h : ∀ a, f a ≤ g a) : μ.expect f ≤ μ.expect g :=
  μ.expect_mono_of_pos (fun a _ ↦ h a)

end Law

/-- An arbitrary joint law can reuse one atom index for its two factor codes. -/
structure Rounding {Ω m n : Type*} [Fintype Ω] (μ : Law Ω) (X : Matrix m n ℝ) where
  code : Ω → Matrix m n ℤ
  adjacent : ∀ a i j, Adjacent (X i j) (code a i j)
  marginal : ∀ i j, μ.expect (fun a ↦ (code a i j : ℝ)) = clip (X i j)

noncomputable def cost {m k n : Type*} [Fintype m] [Fintype k] [Fintype n]
    (K : Matrix m n ℝ) (U : Matrix m k ℤ) (V : Matrix k n ℤ) : ℝ :=
  matrixLoss K ((U * V).map Int.cast)

noncomputable def coupledRisk {Ω m k n : Type*} [Fintype Ω] [Fintype m] [Fintype k] [Fintype n]
    {μ : Law Ω} {X : Matrix m k ℝ} {Y : Matrix k n ℝ}
    (K : Matrix m n ℝ) (U : Rounding μ X) (V : Rounding μ Y) : ℝ :=
  μ.expect fun a ↦ cost K (U.code a) (V.code a)

/-- The product law leaves the dependence among entries of each factor unrestricted. -/
noncomputable def independentRisk {Ω Λ : Type*} [Fintype Ω] [Fintype Λ]
    {μ : Law Ω} {ν : Law Λ} {X Y : Plane ℝ}
    (K : Plane ℝ) (U : Rounding μ X) (V : Rounding ν Y) : ℝ :=
  μ.expect fun a ↦ ν.expect fun b ↦ cost K (U.code a) (V.code b)

/-- For each assignment of the four entries, the joint mass is the product of
the four one-entry masses. Between-factor independence is already built into
`independentRisk`. -/
def EntriesIndependent {Ω : Type*} [Fintype Ω] {μ : Law Ω} {X : Plane ℝ}
    (U : Rounding μ X) : Prop := ∀ A : Plane ℤ,
  (∑ a, if U.code a = A then μ.mass a else 0) =
    ∏ i, ∏ j, ∑ a, if U.code a i j = A i j then μ.mass a else 0

/-- Every finite joint law on the two discrete code matrices can be indexed by
a single finite type. The same exact factorization may have many different laws. -/
def CoupledValues (K : Plane ℝ) : Set ℝ :=
  {r | ∃ (X Y : Plane ℝ) (_ : X * Y = K) (Ω : Type) (_ : Fintype Ω)
       (μ : Law Ω) (U : Rounding μ X) (V : Rounding μ Y), coupledRisk K U V = r}

def IndependentValues (K : Plane ℝ) (full : Bool) : Set ℝ :=
  {r | ∃ (X Y : Plane ℝ) (_ : X * Y = K) (Ω Λ : Type) (_ : Fintype Ω) (_ : Fintype Λ)
       (μ : Law Ω) (ν : Law Λ) (U : Rounding μ X) (V : Rounding ν Y),
       (full = true → EntriesIndependent U ∧ EntriesIndependent V) ∧ independentRisk K U V = r}

end GaugeFloors.Stochastic
