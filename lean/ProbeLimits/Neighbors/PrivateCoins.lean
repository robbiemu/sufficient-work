module

public import ProbeLimits.Neighbors.Prior
public import Mathlib.MeasureTheory.Measure.Real

/-! A general private random seed induces a finite distribution of deterministic
policies on the finite family of labeled perfect and bad panels. Only panelwise
approval events need to be measurable. -/

@[expose] public section

namespace ProbeLimits.Neighbors

open Finset MeasureTheory

noncomputable section

/-- The bits a private seed returns on a finite list of fixed panels. Use only
signatures that actually occur so that each signature admits a representative policy. -/
@[ext] structure Behavior {Ω P : Type*} (answers : Ω → P → Bool) where
  bits : P → Bool
  realized : ∃ seed, answers seed = bits

namespace Behavior

variable {Ω P : Type*} [Fintype P] (answers : Ω → P → Bool)

instance : Fintype (Behavior answers) :=
  by classical exact Fintype.ofInjective Behavior.bits (fun _ _ h ↦ Behavior.ext h)

def classify (seed : Ω) : Behavior answers := ⟨answers seed, seed, rfl⟩

def representative (a : Behavior answers) : Ω := a.realized.choose

omit [Fintype P] in
theorem representative_bits (a : Behavior answers) : answers (representative answers a) = a.bits :=
  a.realized.choose_spec

variable [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
variable (meas : ∀ p, MeasurableSet {seed | answers seed p = true})

include meas in
theorem measurable_fiber (a : Behavior answers) :
    MeasurableSet ((classify answers) ⁻¹' {a}) := by
  have heq : (classify answers) ⁻¹' {a} = ⋂ p : P, {seed | answers seed p = a.bits p} := by
    ext seed
    simp only [Set.mem_preimage, Set.mem_singleton_iff, Set.mem_iInter, Set.mem_ofPred_eq]
    constructor
    · intro h p
      exact congrFun (congrArg Behavior.bits h) p
    · intro h
      exact Behavior.ext (funext h)
  rw [heq]
  apply MeasurableSet.iInter
  intro p
  cases h : a.bits p with
  | true => exact meas p
  | false =>
    convert (meas p).compl using 1
    ext seed
    cases answers seed p <;> simp

/-- Each column weight is the original probability of that complete response vector. -/
def coins : Coins (Behavior answers) where
  weight a := μ.real (classify answers ⁻¹' {a})
  nonneg _ := measureReal_nonneg
  normalized := by
    simpa using sum_measureReal_preimage_singleton (μ := μ) (univ : Finset (Behavior answers))
      (fun a _ ↦ measurable_fiber answers meas a)

/-- This finite mixture reproduces the original approval probability on each fixed panel. -/
theorem probability (p : P) :
    (coins answers μ meas).avg (fun a ↦ ind (answers (representative answers a) p = true)) =
      μ.real {seed | answers seed p = true} := by
  classical
  let accepted := (univ : Finset (Behavior answers)).filter (fun a ↦ a.bits p = true)
  calc
    _ = ∑ a ∈ accepted, μ.real (classify answers ⁻¹' {a}) := by
      rw [show accepted = (univ : Finset (Behavior answers)).filter (fun a ↦ a.bits p = true) from rfl,
        sum_filter]
      apply sum_congr rfl
      intro a _
      dsimp only
      rw [congrFun (representative_bits answers a) p]
      by_cases h : a.bits p = true <;> simp [coins, ind, h]
    _ = μ.real (classify answers ⁻¹' (accepted : Set (Behavior answers))) :=
      sum_measureReal_preimage_singleton _ (fun a _ ↦ measurable_fiber answers meas a)
    _ = _ := by
      congr 1
      ext seed
      simp [accepted, classify]

end Behavior

/-- All labeled panels whose approval probability has to be preserved. -/
abbrev PanelIndex (L r : ℕ) := (Fin (L + 1) × Schedule L r) ⊕ (Fin L × Schedule L r)

def indexedPanel {Reply : Type*} {L r : ℕ} (c : Cutoff Reply L r) : PanelIndex L r → Oracle Reply
  | .inl (cut, w) => c.perfect w cut.val
  | .inr (j, w) => c.bad w j

namespace Trial

variable {Reply Ω : Type*} [MeasurableSpace Ω] {L r : ℕ}
variable (c : Cutoff Reply L r) (policy : Ω → Policy Reply) (μ : Measure Ω) [IsProbabilityMeasure μ]

def answers (seed : Ω) (p : PanelIndex L r) : Bool := (view (policy seed) (indexedPanel c p)).approve

/-- The compressed trial runs original deterministic policies sampled by their response signatures. -/
def fromMeasure (meas : ∀ p, MeasurableSet {seed | answers c policy seed p = true}) :
    Trial Reply (Behavior (answers c policy)) L r where
  cutoff := c
  coins := Behavior.coins (answers c policy) μ meas
  policy a := policy (Behavior.representative (answers c policy) a)

end Trial
end
end ProbeLimits.Neighbors
