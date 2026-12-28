module

public import ProbeLimits.Neighbors.Construction

/-! The three event identities before averaging over the step or the private seed.
For the intersection we freeze the earlier outsider assignments and later insider
assignments. Replacing the current marks in that ordinary per-ID background is the
common-base coupling of `artifacts/tc-followup/probes/alphabet.md`, "Four spare levels".
The construction uses precisely the next/last assignments of `finite-keys.md`. -/

@[expose] public section

namespace ProbeLimits.Neighbors.Cutoff

open Finset

noncomputable section

variable {Reply : Type*} {L r b : ℕ} (c : Cutoff Reply L r) (tree : Policy Reply)

/-- On a missed insider set the bad and right-perfect runs agree, in both directions. -/
theorem bad_right_miss (w : Schedule L r) (j : Fin L) (s : Split b) :
    let a := view tree (c.bad w j)
    let p := view tree (c.perfect w (j.val + 1))
    (a.atSplit s ∧ Disjoint a.insiders (w j).1.val) ↔
      (p.atSplit s ∧ Disjoint p.insiders (w j).1.val) := by
  simpa using same_miss_event tree (c.bad w j) (c.perfect w (j.val + 1)) (w j).1.val ∅
    (fun i hi ↦ by simp [bad, perfect, insider_step, hi]) (fun _ _ ↦ rfl) (·.atSplit s)

/-- On a missed outsider set the bad and left-perfect runs agree, in both directions. -/
theorem bad_left_miss (w : Schedule L r) (j : Fin L) (s : Split b) :
    let a := view tree (c.bad w j)
    let p := view tree (c.perfect w j.val)
    (a.atSplit s ∧ Disjoint a.outsiders (w j).2.val) ↔
      (p.atSplit s ∧ Disjoint p.outsiders (w j).2.val) := by
  simpa using same_miss_event tree (c.bad w j) (c.perfect w j.val) ∅ (w j).2.val
    (fun _ _ ↦ rfl) (fun o ho ↦ by simp [bad, perfect, outsider_step, ho]) (·.atSplit s)

/-- A path missing both marked sets is exactly the same approving ordinary path. -/
theorem bad_ordinary_miss (w : Schedule L r) (j : Fin L) (s : Split b) :
    let a := view tree (c.bad w j)
    let p := view tree (c.ordinary w j)
    (a.atSplit s ∧ Disjoint a.insiders (w j).1.val ∧ Disjoint a.outsiders (w j).2.val) ↔
      (p.atSplit s ∧ Disjoint p.insiders (w j).1.val ∧ Disjoint p.outsiders (w j).2.val) :=
  same_miss_event tree (c.bad w j) (c.ordinary w j) (w j).1.val (w j).2.val
    (fun i hi ↦ by simp [bad, ordinary, insider_step, hi])
    (fun o ho ↦ by simp [bad, ordinary, outsider_step, ho]) (·.atSplit s)

private theorem same_elsewhere (j : Fin L) (other : OtherSteps j r)
    (i i' : Marks 16 r) (o o' : Marks 48 r) (t : Fin L) (ht : t ≠ j) :
    put j other i o t = put j other i' o' t := by simp [put_elsewhere, ht]

/-- Actual mass on the bad panel of releasing at the split while missing the insiders. -/
theorem step_missI (hr : r ≤ 16) (j : Fin L) (s : Split b) :
    mean (fun w : Schedule L r ↦ let a := view tree (c.bad w j)
      ind (a.atSplit s ∧ Disjoint a.insiders (w j).1.val)) =
      (x r s : ℝ) * mean (fun w : Schedule L r ↦ (ind ((view tree (c.perfect w (j.val + 1))).atSplit s))) := by
  classical
  let := marks_nonempty hr
  let refI : Marks 16 r := Classical.choice inferInstance
  rw [← mean_mul]
  conv_lhs => rw [mean_schedule_at j]
  conv_rhs => rw [mean_schedule_at j]
  apply mean_congr
  intro other
  conv_lhs => rw [mean_swap]
  conv_rhs => rw [mean_swap]
  apply mean_congr
  intro o
  have fixed (i : Marks 16 r) : c.perfect (put j other i o) (j.val + 1) =
      c.perfect (put j other refI o) (j.val + 1) :=
    c.right_independent j (same_elsewhere j other i refI o o) (by simp)
  dsimp only
  simp_rw [propext (c.bad_right_miss tree _ j s), fixed, put_here]
  rw [fixed_path_missI, mean_const]

/-- Actual mass on the bad panel of releasing at the split while missing the outsiders. -/
theorem step_missO (hr : r ≤ 48) (j : Fin L) (s : Split b) :
    mean (fun w : Schedule L r ↦ let a := view tree (c.bad w j)
      ind (a.atSplit s ∧ Disjoint a.outsiders (w j).2.val)) =
      (y r s : ℝ) * mean (fun w : Schedule L r ↦ ind ((view tree (c.perfect w j.val)).atSplit s)) := by
  classical
  let := marks_nonempty hr
  let refO : Marks 48 r := Classical.choice inferInstance
  rw [← mean_mul]
  conv_lhs => rw [mean_schedule_at j]
  conv_rhs => rw [mean_schedule_at j]
  apply mean_congr
  intro other
  apply mean_congr
  intro i
  have fixed (o : Marks 48 r) : c.perfect (put j other i o) j.val =
      c.perfect (put j other i refO) j.val :=
    c.left_independent j (same_elsewhere j other i i o refO) (by simp)
  dsimp only
  simp_rw [propext (c.bad_left_miss tree _ j s), fixed, put_here]
  rw [fixed_path_missO, mean_const]

/-- The intersection factorizes on the independent ordinary path, including splits
that would overrun an ordinary stratum: then the corresponding miss factor is zero. -/
theorem step_overlap (hr : r ≤ 16) (j : Fin L) (s : Split b) :
    mean (fun w : Schedule L r ↦ let a := view tree (c.bad w j)
      ind (a.atSplit s ∧ Disjoint a.insiders (w j).1.val ∧ Disjoint a.outsiders (w j).2.val)) =
      (x r s : ℝ) * (y r s : ℝ) *
        mean (fun w : Schedule L r ↦ ind ((view tree (c.ordinary w j)).atSplit s)) := by
  classical
  let := marks_nonempty hr
  let := marks_nonempty (show r ≤ 48 by omega)
  let refI : Marks 16 r := Classical.choice inferInstance
  let refO : Marks 48 r := Classical.choice inferInstance
  rw [← mean_mul]
  conv_lhs => rw [mean_schedule_at j]
  conv_rhs => rw [mean_schedule_at j]
  apply mean_congr
  intro other
  have fixed (i : Marks 16 r) (o : Marks 48 r) :
      c.ordinary (put j other i o) j = c.ordinary (put j other refI refO) j :=
    c.ordinary_independent j (same_elsewhere j other i refI o refO)
  dsimp only
  simp_rw [propext (c.bad_ordinary_miss tree _ j s), fixed, put_here]
  rw [fixed_path_both, mean_const, mean_const]

end

end ProbeLimits.Neighbors.Cutoff
