module

public import WalshSigns.Research.Pair
public import Mathlib.Data.List.FinRange
public import Mathlib.Logic.Function.Basic
import Mathlib.Tactic.Linarith

/-! Conditional minimization. A zero in the sign table denotes an unresolved bin.
The loop visits each bin once, always testing the positive sign first. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (IsSign)
open Function (update)

variable {q : ℕ}

def Conditional (score : (Fin q → ℝ) → ℝ) : Prop :=
  ∀ δ k, δ k = 0 →
    score (update δ k 1) + score (update δ k (-1)) = 2 * score δ

structure Choice (q : ℕ) where
  signs : Fin q → ℝ
  comparisons : ℕ

variable (score : (Fin q → ℝ) → ℝ)

def decideBin (δ : Fin q → ℝ) (k : Fin q) : Fin q → ℝ :=
  let pos := update δ k 1
  let neg := update δ k (-1)
  if score pos ≤ score neg then pos else neg

def chooseList : List (Fin q) → (Fin q → ℝ) → Choice q
  | [], δ => ⟨δ, 0⟩
  | k :: ks, δ =>
    let rest := chooseList ks (decideBin score δ k)
    ⟨rest.signs, rest.comparisons + 1⟩

def choose : Choice q := chooseList score (List.finRange q) 0

private theorem chooseList_sign (ks : List (Fin q)) (δ : Fin q → ℝ)
    (i : Fin q) (hi : i ∈ ks ∨ IsSign (δ i)) :
    IsSign ((chooseList score ks δ).signs i) := by
  induction ks generalizing δ with
  | nil => exact hi.resolve_left (List.not_mem_nil)
  | cons k ks ih =>
    apply ih (decideBin score δ k)
    by_cases he : i = k
    · subst i
      right
      simp only [decideBin]
      split <;> simp [IsSign]
    · simp only [List.mem_cons, he, false_or] at hi
      have h : decideBin score δ k i = δ i := by
        simp only [decideBin]
        split <;> simp [he]
      rw [h]
      exact hi

theorem choose_sign (i : Fin q) : IsSign ((choose score).signs i) :=
  chooseList_sign score _ _ i (Or.inl (List.mem_finRange _))

private theorem chooseList_le (hs : Conditional score) (ks : List (Fin q))
    (δ : Fin q → ℝ) (hd : ks.Nodup) (hz : ∀ k ∈ ks, δ k = 0) :
    score (chooseList score ks δ).signs ≤ score δ := by
  induction ks generalizing δ with
  | nil => exact le_rfl
  | cons k ks ih =>
    obtain ⟨hk, hd⟩ := List.nodup_cons.mp hd
    have hn : ∀ i ∈ ks, decideBin score δ k i = 0 := by
      intro i hi
      have he : i ≠ k := by rintro rfl; exact hk hi
      simp only [decideBin]
      split <;> simp [he, hz i (List.mem_cons_of_mem _ hi)]
    refine (ih (decideBin score δ k) hd hn).trans ?_
    have h := hs δ k (hz k (List.mem_cons_self ..))
    simp only [decideBin]
    split <;> linarith

theorem choose_le (hs : Conditional score) : score (choose score).signs ≤ score 0 :=
  chooseList_le score hs _ _ (List.nodup_finRange q) (fun _ _ => rfl)

private theorem chooseList_count (ks : List (Fin q)) (δ : Fin q → ℝ) :
    (chooseList score ks δ).comparisons = ks.length := by
  induction ks generalizing δ with
  | nil => rfl
  | cons k ks ih => simp only [chooseList, ih, List.length_cons]

theorem choose_count : (choose score).comparisons = q := by
  rw [choose, chooseList_count, List.length_finRange]

end WalshSigns.Scan.Rough
