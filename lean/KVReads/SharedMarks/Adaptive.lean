module

public import KVReads.SharedMarks.Controller

/-! Incremental exposure and complete-tape projection agree on the whole
adaptive transcript. A second tape follows that transcript exactly when it
has the same projection at the first tape's realized final envelope. -/

@[expose] public section

namespace KVReads.SharedMarks

variable {Row Region Word Scale Reply Head : Type*} [LinearOrder Scale]
variable (level : Word → Scale) (region : Row → Region) (tape : Row → Word)

def snapshotAt (s : Region → Scale) : Snapshot Row Region Word Scale :=
  ⟨s, paidView level region tape s⟩

def fullAdvance : Advance Row Region Word Scale :=
  fun _ t => paidView level region tape t

def bandAdvance : Advance Row Region Word Scale :=
  fun cur t => expose cur.seen (bandView level region tape cur.cut t)

variable (control : Controller Row Region Word Scale Reply)

def fullTrace (s : Region → Scale) (n : ℕ) : Transcript Row Region Word Scale Reply :=
  replay (fullAdvance level region tape) control n [] (snapshotAt level region tape s)

def bandTrace (s : Region → Scale) (n : ℕ) : Transcript Row Region Word Scale Reply :=
  replay (bandAdvance level region tape) control n [] (snapshotAt level region tape s)

private theorem replay_band_eq (hmono : MonotoneController control) (n : ℕ)
    (past : History Row Region Word Scale Reply) (cur : Snapshot Row Region Word Scale)
    (hcur : cur.seen = paidView level region tape cur.cut) :
    replay (bandAdvance level region tape) control n past cur =
      replay (fullAdvance level region tape) control n past cur := by
  induction n generalizing past cur with
  | zero => rfl
  | succ n ih =>
    rcases hd : control past cur with ⟨reply, _ | t⟩
    · simp [replay, hd]
    · have hstep : bandAdvance level region tape cur t = fullAdvance level region tape cur t := by
        simpa only [bandAdvance, fullAdvance, hcur] using
          expose_paidView level region tape cur.cut t (hmono _ _ _ _ hd)
      simp only [replay, hd]
      rw [hstep]
      exact ih _ _ rfl

/-- Every paid observation, controller reply, chosen cutoff and stopping
decision is identical for both readers on this tape, for every finite horizon. -/
theorem adaptive_trace_eq (hmono : MonotoneController control) (s : Region → Scale) (n : ℕ) :
    bandTrace level region tape control s n = fullTrace level region tape control s n :=
  replay_band_eq level region tape control hmono n [] _ rfl

theorem fullTrace_realizes (s : Region → Scale) (n : ℕ) :
    (fullTrace level region tape control s n).Satisfies
      (fun cur => cur.seen = paidView level region tape cur.cut) :=
  replay_invariant (fullAdvance level region tape) control _ (fun _ _ _ => rfl) n [] _
    (by simp) rfl

/-- The paid view at every visited snapshot is the projection at its own envelope. -/
theorem adaptive_trace_realizes (hmono : MonotoneController control)
    (s : Region → Scale) (n : ℕ) :
    (bandTrace level region tape control s n).Satisfies
      (fun cur => cur.seen = paidView level region tape cur.cut) := by
  rw [adaptive_trace_eq _ _ _ _ hmono]
  exact fullTrace_realizes _ _ _ _ _ _

/-- At any visited snapshot, all heads see exactly the complete-tape decisions.
The head thresholds need only be dominated at the snapshot in question. -/
theorem adaptive_head_masks (hmono : MonotoneController control) (s : Region → Scale) (n : ℕ)
    (cur : Snapshot Row Region Word Scale)
    (visited : cur = (bandTrace level region tape control s n).last ∨
      ∃ reply, (cur, reply) ∈ (bandTrace level region tape control s n).past)
    (cut : Head → Row → Scale) (hbound : ∀ h i, cut h i ≤ cur.cut (region i)) :
    headMask level cur.seen cut = fun h i => decide (level (tape i) ≤ cut h i) := by
  obtain ⟨earlier, final⟩ := adaptive_trace_realizes level region tape control hmono s n
  have hcur : cur.seen = paidView level region tape cur.cut := by
    rcases visited with rfl | ⟨reply, hmem⟩
    · exact final
    · exact earlier (cur, reply) hmem
  rw [hcur, headMask_paidView _ _ _ _ _ hbound]

private theorem replay_of_final_view (other : Row → Word) (hmono : MonotoneController control)
    (n : ℕ) (past : History Row Region Word Scale Reply) (s : Region → Scale)
    (agree : let finalCut := (replay (fullAdvance level region tape) control n past
                    (snapshotAt level region tape s)).last.cut
             paidView level region other finalCut = paidView level region tape finalCut) :
    replay (fullAdvance level region other) control n past (snapshotAt level region other s) =
      replay (fullAdvance level region tape) control n past (snapshotAt level region tape s) := by
  have atStart : snapshotAt level region other s = snapshotAt level region tape s :=
    congrArg (Snapshot.mk s) (paidView_eq_of_le level region tape s _ other
      (replay_cut_le _ control hmono n past (snapshotAt level region tape s)) agree)
  induction n generalizing past s with
  | zero => simp [replay, atStart]
  | succ n ih =>
    rw [atStart]
    rcases hd : control past (snapshotAt level region tape s) with ⟨reply, _ | t⟩
    · simp [replay, hd]
    · simp only [replay, hd] at agree ⊢
      apply ih _ t agree
      exact congrArg (Snapshot.mk t) (paidView_eq_of_le level region tape t _ other
        (replay_cut_le _ control hmono n _ (snapshotAt level region tape t)) agree)

/-- The fiber of a complete adaptive transcript is exactly the fiber of the
projection at its realized final envelope. In particular, conditioning on
the earlier decisions supplies no further restrictions on unpaid coordinates. -/
theorem trace_fiber_iff (other : Row → Word) (hmono : MonotoneController control)
    (s : Region → Scale) (n : ℕ) :
    bandTrace level region other control s n = bandTrace level region tape control s n ↔
      let t := (bandTrace level region tape control s n).last.cut
      paidView level region other t = paidView level region tape t := by
  rw [adaptive_trace_eq _ _ other _ hmono, adaptive_trace_eq _ _ tape _ hmono]
  constructor
  · intro heq
    have hother := (fullTrace_realizes level region other control s n).2
    rw [heq] at hother
    exact hother.symm.trans (fullTrace_realizes level region tape control s n).2
  · exact replay_of_final_view level region tape control other hmono n [] s

end KVReads.SharedMarks
