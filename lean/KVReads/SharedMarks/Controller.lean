module

public import KVReads.SharedMarks.View

/-! A controller sees every prior paid snapshot and its own decisions. A
decision may contain per-head outputs, including which heads have stopped.
It either terminates or advances the regional envelope. -/

@[expose] public section

namespace KVReads.SharedMarks

structure Snapshot (Row Region Word Scale : Type*) where
  cut : Region → Scale
  seen : Row → Option Word

/-- Records preceding the current snapshot, most recent first. -/
abbrev History (Row Region Word Scale Reply : Type*) :=
  List (Snapshot Row Region Word Scale × Reply)

/-- A reply accompanies each action. `none` stops and `some t` selects the
next envelope. Fixed external inputs can be captured in this function. -/
abbrev Controller (Row Region Word Scale Reply : Type*) :=
  History Row Region Word Scale Reply → Snapshot Row Region Word Scale →
    Reply × Option (Region → Scale)

variable {Row Region Word Scale Reply : Type*}

def MonotoneController [LE Scale] (control : Controller Row Region Word Scale Reply) : Prop :=
  ∀ past cur reply t, control past cur = (reply, some t) → ∀ g, cur.cut g ≤ t g

/-- The full history, final paid snapshot, and any explicit stopping reply.
If the step budget is exhausted, `stopped` is `none`. -/
structure Transcript (Row Region Word Scale Reply : Type*) where
  past : History Row Region Word Scale Reply
  last : Snapshot Row Region Word Scale
  stopped : Option Reply

abbrev Advance (Row Region Word Scale : Type*) :=
  Snapshot Row Region Word Scale → (Region → Scale) → Row → Option Word

def replay (advance : Advance Row Region Word Scale)
    (control : Controller Row Region Word Scale Reply) :
    ℕ → History Row Region Word Scale Reply → Snapshot Row Region Word Scale →
      Transcript Row Region Word Scale Reply
  | 0, past, cur => ⟨past, cur, none⟩
  | n + 1, past, cur =>
    match control past cur with
    | (reply, none) => ⟨past, cur, some reply⟩
    | (reply, some t) => replay advance control n ((cur, reply) :: past) ⟨t, advance cur t⟩

variable (advance : Advance Row Region Word Scale)
    (control : Controller Row Region Word Scale Reply)

/-- The last envelope dominates the initial one, also when the controller stops early. -/
theorem replay_cut_le [Preorder Scale] (hmono : MonotoneController control)
    (n : ℕ) (past : History Row Region Word Scale Reply) (cur : Snapshot Row Region Word Scale)
    (g : Region) : cur.cut g ≤ (replay advance control n past cur).last.cut g := by
  induction n generalizing past cur with
  | zero => exact le_rfl
  | succ n ih =>
    rcases hd : control past cur with ⟨reply, _ | t⟩
    · simp [replay, hd]
    · simp only [replay, hd]
      exact (hmono _ _ _ _ hd g).trans (ih _ ⟨t, advance cur t⟩)

/-- An invariant holds at every snapshot recorded in a transcript. -/
def Transcript.Satisfies (trace : Transcript Row Region Word Scale Reply)
    (P : Snapshot Row Region Word Scale → Prop) : Prop :=
  (∀ entry ∈ trace.past, P entry.1) ∧ P trace.last

theorem replay_invariant (P : Snapshot Row Region Word Scale → Prop)
    (step : ∀ cur t, P cur → P ⟨t, advance cur t⟩)
    (n : ℕ) (past : History Row Region Word Scale Reply) (cur : Snapshot Row Region Word Scale)
    (hpast : ∀ entry ∈ past, P entry.1) (hcur : P cur) :
    (replay advance control n past cur).Satisfies P := by
  induction n generalizing past cur with
  | zero => exact ⟨hpast, hcur⟩
  | succ n ih =>
    rcases hd : control past cur with ⟨reply, _ | t⟩
    · simpa only [replay, hd, Transcript.Satisfies] using And.intro hpast hcur
    · simp only [replay, hd]
      refine ih _ _ ?_ (step _ _ hcur)
      intro entry hentry
      rcases List.mem_cons.mp hentry with rfl | hearlier
      · exact hcur
      · exact hpast _ hearlier

end KVReads.SharedMarks
