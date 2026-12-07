module

public import KVReads.RollingValue.Complete
public import KVReads.RollingValue.Rolling

/-! The read issues a whole group only after each head's bound passes. The
complete recovery can supply a different vector and bound for each head. -/

@[expose] public section

open scoped BigOperators
open KVReads.AttentionRefinement

namespace KVReads.RollingValue

structure GroupOutput (Head E : Type*) where
  vector : Head → E
  bound : Head → ℝ

variable {Head P : Type*} {I : P → Type*} [Fintype P] [∀ p, Fintype (I p)]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {w : Head → (p : P) → I p → ℝ} {v : (p : P) → I p → E}

/-- A possible result whose actual vectors already have mathematical enclosures.
The reported upper bounds can still exceed a caller's tolerance. -/
structure GroupAttempt (w : Head → (p : P) → I p → ℝ) (v : (p : P) → I p → E) where
  output : GroupOutput Head E
  sound : ∀ head, OutputBound (w head) v (output.vector head) (output.bound head)

/-- Construct the mixed attempt from the charged accumulator and each head's
numerical evidence for its actual output. The chosen reconstruction is shared. -/
def GroupAttempt.ofEmission (selected : (p : P) → I p → E)
    (output : GroupOutput Head E) (cap : Head → ℝ)
    (enclosure : ∀ head, EmissionEnclosure (w head) v selected
      (output.vector head) (cap head) (output.bound head))
    (mass_pos : ∀ head, 0 < mass (w head))
    (value_error : ∀ head, ‖∑ p, residualNumerator (w head) v selected p‖ ≤ cap head) :
    GroupAttempt w v where
  output := output
  sound head := emitted_sound (enclosure head) (mass_pos head) (value_error head)

/-- Bind the chronological scan's numerator sums to the dependent row representation
used by the numerical checker. `scanNewest_numerators` states exactly which
terms these two sums must contain. -/
noncomputable def GroupAttempt.ofRolling [Fintype Head] (arithmetic : RollingArithmetic)
    (η : ℝ) (suffixNumerator : Head → E) (suffixMass suffixEnergy : Head → ℝ)
    (tiles : List (RollingTile Head E)) (tile_sound : ∀ tile ∈ tiles, tile.Encloses)
    (selected : (p : P) → I p → E) (output : GroupOutput Head E)
    (original_sum : ∀ head,
      (scanNewest arithmetic η suffixNumerator suffixMass suffixEnergy tiles).original head =
        numerator (w head) v)
    (selected_sum : ∀ head,
      (scanNewest arithmetic η suffixNumerator suffixMass suffixEnergy tiles).selected head =
        numerator (w head) selected)
    (enclosure : ∀ head, EmissionEnclosure (w head) v selected (output.vector head)
      ((scanNewest arithmetic η suffixNumerator suffixMass suffixEnergy tiles).cap head)
      (output.bound head))
    (mass_pos : ∀ head, 0 < mass (w head)) : GroupAttempt w v :=
  ofEmission selected output _ enclosure mass_pos fun head ↦ by
    rw [sum_residualNumerator_eq, ← original_sum head, ← selected_sum head]
    exact scanNewest_error arithmetic η suffixNumerator suffixMass suffixEnergy tiles tile_sound head

/-- One complete-code candidate per head. A support certificate attaches to a
zero vector only, while another head can use its ordinary quotient. -/
def GroupAttempt.ofComplete (full : (p : P) → I p → E)
    (proposed : GroupOutput Head E) {η : ℝ}
    (weight_nonneg : ∀ head p i, 0 ≤ w head p i) (mass_pos : ∀ head, 0 < mass (w head))
    (hη : 0 ≤ η) (row_error : ∀ p i, ‖v p i - full p i‖ ≤ η * ‖v p i‖)
    (evidence : ∀ head, OutputBound (w head) full (proposed.vector head) (proposed.bound head) ∨
      (proposed.vector head = 0 ∧
        Real.sqrt (supportMass (w head) full / mass (w head)) ≤ proposed.bound head)) :
    GroupAttempt w v where
  output := ⟨proposed.vector, fun head ↦ η + (1 + η) * proposed.bound head⟩
  sound head := by
    rcases evidence head with principal | ⟨zero, small⟩
    · exact completeTransfer_of_outputBound (weight_nonneg head) (mass_pos head) hη row_error principal
    · simpa only [zero] using
        smallSupport_zero_sound (weight_nonneg head) (mass_pos head) hη row_error small

def GroupAttempt.ofZeroComplete (full : (p : P) → I p → E) {η : ℝ}
    (hη : η < 1) (row_error : ∀ p i, ‖v p i - full p i‖ ≤ η * ‖v p i‖)
    (zero : ∀ p i, full p i = 0) : GroupAttempt w v where
  output := ⟨fun _ ↦ 0, fun _ ↦ 0⟩
  sound _ := zeroComplete_sound hη row_error zero

noncomputable def issueGroup (tolerance : ℝ) (attempt : Option (GroupAttempt w v)) :
    Option (GroupOutput Head E) := by
  classical
  exact match attempt with
  | none => none
  | some attempt =>
    if ∀ head, attempt.output.bound head ≤ tolerance then some attempt.output else none

theorem issueGroup_sound {tolerance : ℝ} {attempt : Option (GroupAttempt w v)}
    {output : GroupOutput Head E} (issued : issueGroup tolerance attempt = some output) :
    ∀ head, OutputBound (w head) v (output.vector head) (output.bound head) ∧
      output.bound head ≤ tolerance := by
  cases attempt with
  | none => simp [issueGroup] at issued
  | some attempt =>
    simp only [issueGroup] at issued
    by_cases passes : ∀ head, attempt.output.bound head ≤ tolerance
    · simp only [ite_eq_left passes, Option.some.injEq] at issued
      subst output
      exact fun head ↦ ⟨attempt.sound head, passes head⟩
    · simp [passes] at issued

/-- The recovery runs after an unavailable or over-tolerance mixed attempt.
A missing result denotes certificate unavailability for the whole group. -/
noncomputable def readGroup (tolerance : ℝ) (mixed : Option (GroupAttempt w v))
    (recover : Unit → Option (GroupAttempt w v)) : Option (GroupOutput Head E) :=
  match issueGroup tolerance mixed with
  | some output => some output
  | none => issueGroup tolerance (recover ())

theorem readGroup_sound {tolerance : ℝ} {mixed : Option (GroupAttempt w v)}
    {recover : Unit → Option (GroupAttempt w v)} {output : GroupOutput Head E}
    (issued : readGroup tolerance mixed recover = some output) :
    ∀ head, 0 ≤ output.bound head ∧ output.bound head ≤ tolerance ∧
      ‖output.vector head - denseOutput (w head) v‖ ≤ output.bound head * weightedRMS (w head) v := by
  have certified : ∀ head, OutputBound (w head) v (output.vector head) (output.bound head) ∧
      output.bound head ≤ tolerance := by
    cases first : issueGroup tolerance mixed with
    | none =>
      simp only [readGroup, first] at issued
      exact issueGroup_sound issued
    | some firstOutput =>
      simp only [readGroup, first, Option.some.injEq] at issued
      subst output
      exact issueGroup_sound first
  intro head
  exact ⟨(certified head).1.1, (certified head).2, (certified head).1.2⟩

theorem readGroup_unavailable_iff (tolerance : ℝ) (mixed : Option (GroupAttempt w v))
    (recover : Unit → Option (GroupAttempt w v)) :
    readGroup tolerance mixed recover = none ↔
      issueGroup tolerance mixed = none ∧ issueGroup tolerance (recover ()) = none := by
  cases first : issueGroup tolerance mixed <;> simp [readGroup, first]

end KVReads.RollingValue
