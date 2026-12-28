module

public import ProbeLimits.Caps
public import ProbeLimits.Neighbors.Averages
public import ProbeLimits.Transcripts
import Mathlib.Tactic.Ring

/-! Count distinct IDs on the actual adaptive transcript before drawing the marks. -/

@[expose] public section

namespace ProbeLimits.Neighbors

open Finset

noncomputable section

abbrev Id := Fin 16 ⊕ Fin 48
abbrev Oracle (Reply : Type*) := Id → Reply
abbrev Policy (Reply : Type*) := ProbeTree Id Reply Bool

/-- Which distinct IDs were probed, together with the decision on that path. -/
structure View where
  insiders : Finset (Fin 16)
  outsiders : Finset (Fin 48)
  approve : Bool

def view {Reply : Type*} (tree : Policy Reply) (oracle : Oracle Reply) : View :=
  let run := tree.run oracle
  let queried := (run.1.map Prod.fst).toFinset
  ⟨queried.toLeft, queried.toRight, run.2⟩

def View.atSplit {b : ℕ} (v : View) (s : Split b) : Prop :=
  v.approve = true ∧ v.insiders.card = insiderCount s ∧ v.outsiders.card = outsiderCount s

theorem View.unique_split {b : ℕ} (v : View) {s t : Split b}
    (hs : v.atSplit s) (ht : v.atSplit t) : s = t := by
  apply Fin.ext
  have h := hs.2.1.symm.trans ht.2.1
  exact Nat.add_left_cancel h

private theorem View.sum_at_unique {b : ℕ} (v : View) {s : Split b} (hs : v.atSplit s) :
    ∑ t : Split b, ind (v.atSplit t) = 1 := by
  classical
  rw [sum_eq_single s]
  · simp [ind, hs]
  · intro t _ ht
    have hn : ¬v.atSplit t := fun h ↦ ht (v.unique_split h hs)
    simp [ind, hn]
  · simp

theorem View.split_mass_le {b : ℕ} (v : View) :
    ∑ s : Split b, ind (v.atSplit s) ≤ ind (v.approve = true) := by
  by_cases hex : ∃ s : Split b, v.atSplit s
  · obtain ⟨s, hs⟩ := hex
    rw [v.sum_at_unique hs]
    simp [ind, hs.1]
  · push Not at hex
    simp [ind, hex]
    split <;> norm_num

/-- Padding on perfect paths makes summing over the feasible splits recover approval. -/
theorem View.split_mass {b : ℕ} (v : View) (h : v.insiders.card + v.outsiders.card = b) :
    ∑ s : Split b, ind (v.atSplit s) = ind (v.approve = true) := by
  by_cases ha : v.approve = true
  · obtain ⟨s, hs, ht⟩ := split_complete (by simpa using v.insiders.card_le_univ)
      (by simpa using v.outsiders.card_le_univ) h
    rw [v.sum_at_unique (s := s) ⟨ha, hs.symm, ht.symm⟩]
    simp [ind, ha]
  · simp [View.atSplit, ha, ind]

/-- Equal replies outside the two marked sets give equal whole paths on a miss. -/
theorem view_eq_of_avoids {Reply : Type*} (tree : Policy Reply) (q q' : Oracle Reply)
    (I : Finset (Fin 16)) (O : Finset (Fin 48))
    (hI : ∀ i ∉ I, q (.inl i) = q' (.inl i))
    (hO : ∀ o ∉ O, q (.inr o) = q' (.inr o))
    (mI : Disjoint (view tree q).insiders I) (mO : Disjoint (view tree q).outsiders O) :
    view tree q = view tree q' := by
  have hrun := tree.run_congr_on_path q q' (by
    rintro ⟨i | o, value⟩ hp
    · apply hI
      apply Finset.disjoint_left.mp mI
      simp only [view, mem_toLeft, List.mem_toFinset, List.mem_map]
      exact ⟨_, hp, rfl⟩
    · apply hO
      apply Finset.disjoint_left.mp mO
      simp only [view, mem_toRight, List.mem_toFinset, List.mem_map]
      exact ⟨_, hp, rfl⟩)
  simp only [view, hrun]

/-- The event equivalence is two-sided, including trees that choose their final split adaptively. -/
theorem same_miss_event {Reply : Type*} (tree : Policy Reply) (q q' : Oracle Reply)
    (I : Finset (Fin 16)) (O : Finset (Fin 48))
    (hI : ∀ i ∉ I, q (.inl i) = q' (.inl i))
    (hO : ∀ o ∉ O, q (.inr o) = q' (.inr o)) (release : View → Prop) :
    (release (view tree q) ∧ Disjoint (view tree q).insiders I ∧
        Disjoint (view tree q).outsiders O) ↔
      (release (view tree q') ∧ Disjoint (view tree q').insiders I ∧
        Disjoint (view tree q').outsiders O) := by
  constructor
  · intro ⟨ha, mi, mo⟩
    rw [← view_eq_of_avoids tree q q' I O hI hO mi mo]
    exact ⟨ha, mi, mo⟩
  · intro ⟨ha, mi, mo⟩
    rw [← view_eq_of_avoids tree q' q I O (fun i hi ↦ (hI i hi).symm)
      (fun o ho ↦ (hO o ho).symm) mi mo]
    exact ⟨ha, mi, mo⟩

theorem fixed_path_missI {b r : ℕ} (v : View) (s : Split b) :
    mean (fun a : Marks 16 r ↦ ind (v.atSplit s ∧ Disjoint v.insiders a.val)) =
      (x r s : ℝ) * ind (v.atSplit s) := by
  by_cases h : v.atSplit s
  · simp only [h, true_and, show ind True = 1 by simp [ind], mul_one]
    rw [mean_avoid, h.2.1]
    rfl
  · simp [h, ind, mean]

theorem fixed_path_missO {b r : ℕ} (v : View) (s : Split b) :
    mean (fun a : Marks 48 r ↦ ind (v.atSplit s ∧ Disjoint v.outsiders a.val)) =
      (y r s : ℝ) * ind (v.atSplit s) := by
  by_cases h : v.atSplit s
  · simp only [h, true_and, show ind True = 1 by simp [ind], mul_one]
    rw [mean_avoid, h.2.2]
    rfl
  · simp [h, ind, mean]

theorem fixed_path_both {b r : ℕ} (v : View) (s : Split b) :
    mean (fun i : Marks 16 r ↦ mean (fun o : Marks 48 r ↦
      ind (v.atSplit s ∧ Disjoint v.insiders i.val ∧ Disjoint v.outsiders o.val))) =
      (x r s : ℝ) * (y r s : ℝ) * ind (v.atSplit s) := by
  calc
    _ = mean (fun i : Marks 16 r ↦ ind (Disjoint v.insiders i.val) *
          ((y r s : ℝ) * ind (v.atSplit s))) := by
      apply mean_congr
      intro i
      simp_rw [and_left_comm (a := v.atSplit s), ind_and (Disjoint v.insiders i.val)]
      rw [mean_mul, fixed_path_missO]
    _ = (y r s : ℝ) * mean (fun i : Marks 16 r ↦
          ind (v.atSplit s ∧ Disjoint v.insiders i.val)) := by
      rw [← mean_mul]
      apply mean_congr
      intro i
      rw [ind_and]
      ring
    _ = _ := by rw [fixed_path_missI]; ring

end

end ProbeLimits.Neighbors
