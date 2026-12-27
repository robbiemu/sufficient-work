import Std

namespace ThresholdBands

variable {α : Type}

/-- One winner in the common list, with its first affordable budget in each service. -/
structure Switch (α : Type) where
  label : α
  reference : Nat
  control : Nat
  deriving DecidableEq, Repr

/-- Both columns increase strictly and each winner occurs once. -/
def Ordered (rows : List (Switch α)) : Prop :=
  (rows.map Switch.reference).Pairwise (· < ·) ∧
  (rows.map Switch.control).Pairwise (· < ·) ∧
  (rows.map Switch.label).Nodup

/-- The last affordable label, or infeasibility if the filtered list is empty. -/
def reply (threshold : Switch α → Nat) (rows : List (Switch α)) (budget : Nat) : Option α :=
  ((rows.filter (fun s => threshold s ≤ budget)).getLast?).map Switch.label

/-- The earlier endpoint is included and the later endpoint is excluded. -/
abbrev InBand (s : Switch α) (budget : Nat) : Prop :=
  min s.reference s.control ≤ budget ∧ budget < max s.reference s.control

private def before (s t : Switch α) : Prop :=
  s.reference < t.reference ∧ s.control < t.control ∧ s.label ≠ t.label

-- Looking from the end lets us decide both replies at their latest possible switch.
private def firstReply (threshold : Switch α → Nat) (rows : List (Switch α)) (budget : Nat) :=
  (rows.find? (fun s => threshold s ≤ budget)).map Switch.label

private theorem firstReply_cons (threshold : Switch α → Nat) (s : Switch α)
    (tail : List (Switch α)) (budget : Nat) :
    firstReply threshold (s :: tail) budget =
      if threshold s ≤ budget then some s.label else firstReply threshold tail budget := by
  by_cases h : threshold s ≤ budget <;> simp [firstReply, List.find?, h]

private theorem firstReply_ne {s : Switch α} {tail : List (Switch α)}
    (fresh : ∀ t ∈ tail, t.label ≠ s.label) (threshold : Switch α → Nat) (budget : Nat) :
    firstReply threshold tail budget ≠ some s.label := by
  intro eq
  cases h : tail.find? (fun t => threshold t ≤ budget) with
  | none => simp [firstReply, h] at eq
  | some t =>
    apply fresh t (List.mem_of_find?_eq_some h)
    simpa [firstReply, h] using eq

private theorem disagree_descending (rows : List (Switch α)) (budget : Nat)
    (ordered : rows.Pairwise (fun s t => before t s)) :
    firstReply Switch.reference rows budget ≠ firstReply Switch.control rows budget ↔
      ∃ s ∈ rows, InBand s budget := by
  induction rows with
  | nil => simp [firstReply]
  | cons s tail ih =>
    obtain ⟨earlier, orderedTail⟩ := List.pairwise_cons.mp ordered
    have fresh : ∀ t ∈ tail, t.label ≠ s.label := fun t ht => (earlier t ht).2.2
    have bands : (∃ t ∈ s :: tail, InBand t budget) ↔
        InBand s budget ∨ ∃ t ∈ tail, InBand t budget := by
      simp [or_and_right, exists_or]
    rw [firstReply_cons, firstReply_cons, bands]
    by_cases refFits : s.reference ≤ budget <;> by_cases ctlFits : s.control ≤ budget
    · apply iff_of_false (by simp [refFits, ctlFits])
      rintro (hit | ⟨t, ht, hit⟩)
      · unfold InBand at hit
        omega
      · unfold InBand at hit
        obtain ⟨hr, hc, _⟩ := earlier t ht
        omega
    · have hit : InBand s budget := by unfold InBand; omega
      apply iff_of_true _ (.inl hit)
      simpa [refFits, ctlFits] using
        Ne.symm (firstReply_ne fresh Switch.control budget)
    · have hit : InBand s budget := by unfold InBand; omega
      apply iff_of_true _ (.inl hit)
      simpa [refFits, ctlFits] using
        firstReply_ne fresh Switch.reference budget
    · have headClear : ¬ InBand s budget := by unfold InBand; omega
      simpa [refFits, ctlFits, headClear] using ih orderedTail

/-- Exact disagreement set for every budget, including the first feasibility switch. -/
theorem disagree_iff {rows : List (Switch α)} (ordered : Ordered rows) (budget : Nat) :
    reply Switch.reference rows budget ≠ reply Switch.control rows budget ↔
      ∃ s ∈ rows, InBand s budget := by
  obtain ⟨hr, hc, hd⟩ := ordered
  have increasing : rows.Pairwise before :=
    (List.pairwise_map.mp hr).and ((List.pairwise_map.mp hc).and (List.pairwise_map.mp hd))
  simpa [reply, firstReply] using
    disagree_descending rows.reverse budget (List.pairwise_reverse.mpr increasing)

end ThresholdBands
