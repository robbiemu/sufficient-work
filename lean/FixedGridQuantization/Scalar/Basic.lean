module

public import Mathlib.LinearAlgebra.Matrix.GeneralLinearGroup.Defs
public import Mathlib.Topology.MetricSpace.HausdorffDistance
public import Mathlib.Topology.Instances.Real.Lemmas

/-! Fixed finite real codebooks, arbitrary nearest-point rules, and the scalar objective. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

abbrev Vec (k : ℕ) := Fin k → ℝ
abbrev Gauge (k : ℕ) := Matrix.GeneralLinearGroup (Fin k) ℝ

/-- Both zero and a nonzero code are part of the standing hypotheses. -/
structure Codebook where
  codes : Finset ℝ
  zero_mem : 0 ∈ codes
  exists_ne_zero : ∃ v ∈ codes, v ≠ 0

/-- A deterministic nearest-point choice. Equality in the nearest-point inequality
allows arbitrary decisions at ties, including different choices for the two factors. -/
structure Nearest (C : Codebook) where
  round : ℝ → ℝ
  mem (x : ℝ) : round x ∈ C.codes
  nearest (x q : ℝ) (hq : q ∈ C.codes) : |round x - x| ≤ |q - x|

theorem Nearest.fixed {C : Codebook} (Q : Nearest C) {x : ℝ} (hx : x ∈ C.codes) :
    Q.round x = x := by
  have h := Q.nearest x x hx
  exact sub_eq_zero.mp (by simpa using h)

/-- The decoded scalar alphabet comprises all choices of the two code vectors. -/
def sumset (k : ℕ) (A B : Codebook) : Set ℝ :=
  Set.range (fun p : (Fin k → A.codes) × (Fin k → B.codes) =>
    dotProduct (fun i => (p.1 i : ℝ)) (fun i => (p.2 i : ℝ)))

theorem mem_sumset_iff {k : ℕ} {A B : Codebook} {z : ℝ} :
    z ∈ sumset k A B ↔ ∃ α β : Vec k,
      (∀ i, α i ∈ A.codes) ∧ (∀ i, β i ∈ B.codes) ∧ dotProduct α β = z := by
  constructor
  · rintro ⟨⟨α, β⟩, rfl⟩
    exact ⟨_, _, fun i => (α i).property, fun i => (β i).property, rfl⟩
  · rintro ⟨α, β, hα, hβ, rfl⟩
    exact ⟨(fun i => ⟨α i, hα i⟩, fun i => ⟨β i, hβ i⟩), rfl⟩

theorem sumset_finite (k : ℕ) (A B : Codebook) : (sumset k A B).Finite :=
  Set.finite_range _

theorem zero_mem_sumset (k : ℕ) (A B : Codebook) : 0 ∈ sumset k A B :=
  mem_sumset_iff.mpr ⟨0, 0, fun _ => A.zero_mem, fun _ => B.zero_mem, by simp⟩

/-- The transformed row is multiplied on the right by the gauge matrix.
The column is multiplied on the left by its inverse. -/
noncomputable def decoded {k : ℕ} {A B : Codebook} (QA : Nearest A) (QB : Nearest B)
    (a b : Vec k) (G : Gauge k) : ℝ :=
  dotProduct (QA.round ∘ (a ᵥ* G.val)) (QB.round ∘ (G⁻¹.val *ᵥ b))

theorem decoded_mem_sumset {k : ℕ} {A B : Codebook} (QA : Nearest A) (QB : Nearest B)
    (a b : Vec k) (G : Gauge k) : decoded QA QB a b G ∈ sumset k A B :=
  mem_sumset_iff.mpr ⟨_, _, fun _ => QA.mem _, fun _ => QB.mem _, rfl⟩

/-- Every inner gauge gives the alphabet lower bound on the absolute error. -/
theorem alphabet_lower_bound {k : ℕ} {A B : Codebook} (QA : Nearest A) (QB : Nearest B)
    (a b : Vec k) (G : Gauge k) :
    Metric.infDist (dotProduct a b) (sumset k A B) ≤
      |decoded QA QB a b G - dotProduct a b| := by
  simpa only [Real.dist_eq, abs_sub_comm (dotProduct a b)] using
    (Metric.infDist_le_dist_of_mem (x := dotProduct a b) (decoded_mem_sumset QA QB a b G))

end FixedGridQuantization.Scalar
