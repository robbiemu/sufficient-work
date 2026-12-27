import ThresholdBands.Replies

namespace ThresholdBands

variable {α : Type} {rows : List (Switch α)} {s : Switch α}

/-- The predecessor is a natural-number subtraction. A positive reference tick
gives three distinct probes. -/
def probes (s : Switch α) : List Nat :=
  [s.reference - 1, s.reference, s.reference + 1]

/-- Other switch bands miss these three budgets. They may overlap elsewhere. -/
def Isolated (rows : List (Switch α)) (s : Switch α) : Prop :=
  ∀ t ∈ rows, t ≠ s → ∀ budget ∈ probes s, ¬ InBand t budget

def probeFlags [DecidableEq α] (rows : List (Switch α)) (s : Switch α) : List Bool :=
  (probes s).map fun budget => decide (reply Switch.reference rows budget ≠
                                      reply Switch.control rows budget)

private theorem flags_at_isolated [DecidableEq α] (ordered : Ordered rows)
    (member : s ∈ rows) (isolated : Isolated rows s) :
    probeFlags rows s = (probes s).map (fun budget => decide (InBand s budget)) := by
  apply List.map_congr_left
  intro budget hb
  apply decide_eq_decide.mpr
  rw [disagree_iff ordered]
  constructor
  · rintro ⟨t, ht, hit⟩
    by_cases same : t = s
    · exact same ▸ hit
    · exact (isolated t ht same budget hb hit).elim
  · exact fun hit => ⟨s, member, hit⟩

/-- An early switch hits only the predecessor, even for a one-tick advance. -/
theorem early_flags [DecidableEq α] (ordered : Ordered rows) (member : s ∈ rows)
    (isolated : Isolated rows s) (early : s.control < s.reference) :
    probeFlags rows s = [true, false, false] := by
  rw [flags_at_isolated ordered member isolated]
  simp [probes, InBand] <;> omega

/-- An isolated switch delayed at least two ticks hits the reference tick and its successor. -/
theorem late_flags [DecidableEq α] (ordered : Ordered rows) (member : s ∈ rows)
    (isolated : Isolated rows s) (positive : 0 < s.reference)
    (late : s.reference + 2 ≤ s.control) :
    probeFlags rows s = [false, true, true] := by
  rw [flags_at_isolated ordered member isolated]
  simp [probes, InBand] <;> omega

/-- Count probe occurrences in the supplied list. Each mark contributes one failure
plus one extra for a delayed switch. -/
theorem marked_count [DecidableEq α] (ordered : Ordered rows) (marks : List (Switch α))
    (each : ∀ t ∈ marks, t ∈ rows ∧ Isolated rows t ∧ 0 < t.reference ∧
      (t.control < t.reference ∨ t.reference + 2 ≤ t.control)) :
    ((marks.flatMap (probeFlags rows)).count true) =
      marks.length + marks.countP (fun t => t.reference < t.control) := by
  induction marks with
  | nil => simp
  | cons t tail ih =>
    obtain ⟨member, isolated, positive, earlier | later⟩ := each t List.mem_cons_self
    all_goals
      have tailCount := ih fun u hu => each u (List.mem_cons_of_mem t hu)
      rw [List.flatMap_cons, List.count_append, tailCount, List.length_cons, List.countP_cons]
    · rw [early_flags ordered member isolated earlier]
      have direction : ¬ t.reference < t.control := by omega
      simp [direction] <;> omega
    · rw [late_flags ordered member isolated positive later]
      have direction : t.reference < t.control := by omega
      simp [direction] <;> omega

end ThresholdBands
