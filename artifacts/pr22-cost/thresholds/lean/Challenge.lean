import ThresholdBands

/-! The challenge states the service as the last label in the affordable list.
The hypotheses expose the two strict orders and label uniqueness separately. -/
namespace ThresholdChallenge

open ThresholdBands

variable {α : Type} {rows : List (Switch α)}

private def latest (cut : Switch α → Nat) (rows : List (Switch α)) (budget : Nat) : Option α :=
  ((rows.filter (fun t => cut t ≤ budget)).map Switch.label).getLast?

example (referenceOrder : (rows.map Switch.reference).Pairwise (· < ·))
    (controlOrder : (rows.map Switch.control).Pairwise (· < ·))
    (distinct : (rows.map Switch.label).Nodup) (budget : Nat) :
    latest Switch.reference rows budget ≠ latest Switch.control rows budget ↔
      ∃ t ∈ rows, min t.reference t.control ≤ budget ∧ budget < max t.reference t.control := by
  simpa [latest, reply] using disagree_iff ⟨referenceOrder, controlOrder, distinct⟩ budget

private def three [DecidableEq α] (rows : List (Switch α)) (s : Switch α) : List Bool :=
  [s.reference - 1, s.reference, s.reference + 1].map fun budget =>
    decide (latest Switch.reference rows budget ≠ latest Switch.control rows budget)

example [DecidableEq α] (referenceOrder : (rows.map Switch.reference).Pairwise (· < ·))
    (controlOrder : (rows.map Switch.control).Pairwise (· < ·))
    (distinct : (rows.map Switch.label).Nodup) (s : Switch α) (member : s ∈ rows)
    (positive : 1 ≤ s.reference)
    (gap : s.control + 2 ≤ s.reference ∨ s.reference + 2 ≤ s.control)
    (isolated : ∀ t ∈ rows, t ≠ s → ∀ b ∈ [s.reference - 1, s.reference, s.reference + 1],
      ¬ (min t.reference t.control ≤ b ∧ b < max t.reference t.control)) :
    three rows s = if s.control < s.reference then [true, false, false] else [false, true, true] := by
  have ordered : Ordered rows := ⟨referenceOrder, controlOrder, distinct⟩
  rcases gap with early | late
  · have h : s.control < s.reference := by omega
    simpa [three, latest, probeFlags, probes, reply, h] using early_flags ordered member isolated h
  · have h : ¬ s.control < s.reference := by omega
    simpa [three, latest, probeFlags, probes, reply, h] using
      late_flags ordered member isolated positive late

end ThresholdChallenge
