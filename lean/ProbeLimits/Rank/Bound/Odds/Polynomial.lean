module

public import ProbeLimits.Rank.Bound.Odds.Values
import Mathlib.Tactic.Ring

/-! The integer coefficient calculation agrees with the elementary symmetric sum
on a finite set. The order of the list of weights does not affect a coefficient. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

open Finset

private theorem addWeight_first (w c : ℕ) (xs : List ℕ) :
    ((addWeight w xs c)[0]?).getD 0 = (xs[0]?).getD 0 + c := by
  cases xs <;> simp [addWeight]

private theorem addWeight_next (w : ℕ) (xs : List ℕ) (c k : ℕ) :
    ((addWeight w xs c)[k+1]?).getD 0 =
      (xs[k+1]?).getD 0 + w * (xs[k]?).getD 0 := by
  induction xs generalizing c k with
  | nil => simp [addWeight]
  | cons x xs ih =>
    cases k with
    | zero => simp [addWeight,addWeight_first]
    | succ k => simpa [addWeight] using ih (w*x) k

@[simp] theorem es_zero (xs : List ℕ) : es xs 0 = 1 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simpa only [es,coefficients,addWeight_first,Nat.add_zero] using ih

@[simp] theorem es_nil_succ (k : ℕ) : es [] (k+1) = 0 := by
  simp [es,coefficients]

theorem es_cons (w : ℕ) (xs : List ℕ) (k : ℕ) :
    es (w :: xs) (k+1) = es xs (k+1) + w * es xs k :=
  addWeight_next w (coefficients xs) 0 k

theorem es_perm {xs ys : List ℕ} (h : xs.Perm ys) (k : ℕ) : es xs k = es ys k := by
  induction h generalizing k with
  | nil => rfl
  | cons x _ ih => cases k <;> simp [es_cons,ih]
  | swap x y xs => cases k with
    | zero => simp
    | succ k => cases k <;> simp [es_cons] <;> ring
  | trans _ _ ih ij => exact (ih k).trans (ij k)

theorem es_append_comm (xs ys : List ℕ) (k : ℕ) : es (xs ++ ys) k = es (ys ++ xs) k :=
  es_perm List.perm_append_comm k

theorem es_positive {xs : List ℕ} (h : ∀ x ∈ xs, 0 < x) (k : ℕ) (hk : k ≤ xs.length) :
    0 < es xs k := by
  induction xs generalizing k with
  | nil =>
    obtain rfl : k = 0 := by simpa using hk
    simp
  | cons x xs ih =>
    cases k with
    | zero => simp
    | succ k =>
      rw [es_cons]
      exact Nat.add_pos_right _ (Nat.mul_pos (h x List.mem_cons_self)
        (ih (fun w hw ↦ h w (List.mem_cons_of_mem x hw)) k (by simpa using hk)))

theorem es_above {xs : List ℕ} {k : ℕ} (h : xs.length < k) : es xs k = 0 := by
  induction xs generalizing k with
  | nil => cases k <;> simp_all
  | cons x xs ih =>
    cases k with
    | zero => omega
    | succ k =>
      simp only [List.length_cons] at h
      simp [es_cons,ih (by omega : xs.length < k),ih (by omega : xs.length < k+1)]

theorem es_finset {α : Type*} [DecidableEq α] (f : α → ℕ) (xs : List α)
    (hx : xs.Nodup) (k : ℕ) :
    (es (xs.map f) k : ℚ) = elem (fun x ↦ (f x : ℚ)) xs.toFinset k := by
  induction xs generalizing k with
  | nil =>
    cases k with
    | zero => simp
    | succ k => simp [elem_eq_zero _ (by simp : (∅ : Finset α).card < k+1)]
  | cons x xs ih =>
    obtain ⟨hx,hn⟩ := List.nodup_cons.mp hx
    have hout : x ∉ xs.toFinset := by simpa using hx
    cases k with
    | zero => simp
    | succ k =>
      simp only [List.map_cons,es_cons,Nat.cast_add,Nat.cast_mul,List.toFinset_cons,
        elem_insert _ hout, ih hn]

end ProbeLimits.Rank.Bound.Odds
