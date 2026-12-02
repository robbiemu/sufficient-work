module

public import Mathlib.Data.List.Sort

/-! A stable merge sort that counts calls to the supplied Boolean comparator. -/

@[expose] public section

namespace KVReads.RefineKV

open List.MergeSort.Internal

variable {α : Type*}

/-- Each step comparing two heads makes exactly one call. An empty side needs none. -/
def countedMerge (xs ys : List α) (cmp : α → α → Bool) : List α × ℕ :=
  match xs, ys with
  | [], ys => (ys, 0)
  | x :: xs, [] => (x :: xs, 0)
  | x :: xs, y :: ys =>
    if cmp x y then
      let tail := countedMerge xs (y :: ys) cmp
      (x :: tail.1, tail.2 + 1)
    else
      let tail := countedMerge (x :: xs) ys cmp
      (y :: tail.1, tail.2 + 1)
termination_by xs.length + ys.length

theorem countedMerge_fst (xs ys : List α) (cmp : α → α → Bool) :
    (countedMerge xs ys cmp).1 = List.merge xs ys cmp := by
  match xs, ys with
  | [], _ => simp [countedMerge]
  | _ :: _, [] => simp [countedMerge]
  | x :: xs, y :: ys =>
    rw [countedMerge, List.cons_merge_cons]
    by_cases h : cmp x y
    · simp [h, countedMerge_fst xs (y :: ys) cmp]
    · simp [h, countedMerge_fst (x :: xs) ys cmp]
termination_by xs.length + ys.length

theorem countedMerge_comparisons_le (xs ys : List α) (cmp : α → α → Bool) :
    (countedMerge xs ys cmp).2 ≤ xs.length + ys.length := by
  match xs, ys with
  | [], _ => simp [countedMerge]
  | _ :: _, [] => simp [countedMerge]
  | x :: xs, y :: ys =>
    rw [countedMerge]
    split
    · have h := countedMerge_comparisons_le xs (y :: ys) cmp
      simp only [List.length_cons] at h ⊢
      omega
    · have h := countedMerge_comparisons_le (x :: xs) ys cmp
      simp only [List.length_cons] at h ⊢
      omega
termination_by xs.length + ys.length

/-- Sort both contiguous halves and count the comparisons of both sorts and their merge. -/
def countedMergeSort : (l : List α) → (α → α → Bool) → List α × ℕ
  | [], _ => ([], 0)
  | [x], _ => ([x], 0)
  | x :: y :: xs, cmp =>
    let halves := splitInTwo ⟨x :: y :: xs, rfl⟩
    let left := countedMergeSort halves.1.1 cmp
    let right := countedMergeSort halves.2.1 cmp
    let merged := countedMerge left.1 right.1 cmp
    (merged.1, left.2 + right.2 + merged.2)
termination_by l _ => l.length
decreasing_by
  all_goals
    simp [splitInTwo_fst, splitInTwo_snd]
    omega

theorem countedMergeSort_fst (l : List α) (cmp : α → α → Bool) :
    (countedMergeSort l cmp).1 = l.mergeSort cmp := by
  match l with
  | [] => simp [countedMergeSort]
  | [_] => simp [countedMergeSort]
  | x :: y :: xs =>
    let halves := splitInTwo ⟨x :: y :: xs, rfl⟩
    have hleft := halves.1.property
    have hright := halves.2.property
    have happend : halves.1.1 ++ halves.2.1 = x :: y :: xs := splitInTwo_fst_append_splitInTwo_snd _
    have hsort := List.mergeSort_append (le := cmp) halves.1.1 halves.2.1 (by omega) (by omega)
    rw [happend] at hsort
    rw [countedMergeSort, hsort]
    exact (countedMerge_fst _ _ cmp).trans
      (congrArg₂ (fun left right => List.merge left right cmp)
        (countedMergeSort_fst halves.1.1 cmp) (countedMergeSort_fst halves.2.1 cmp))
termination_by l.length
decreasing_by
  all_goals
    simp [splitInTwo_fst, splitInTwo_snd]
    omega

@[simp] theorem countedMergeSort_length (l : List α) (cmp : α → α → Bool) :
    (countedMergeSort l cmp).1.length = l.length := by
  rw [countedMergeSort_fst, List.length_mergeSort]

/-- On at most `2^k` inputs the sort makes at most `length * k` comparator calls. -/
theorem countedMergeSort_comparisons_le (l : List α) (cmp : α → α → Bool) (k : ℕ)
    (hl : l.length ≤ 2 ^ k) : (countedMergeSort l cmp).2 ≤ l.length * k := by
  induction k generalizing l with
  | zero =>
    match l with
    | [] => simp [countedMergeSort]
    | [_] => simp [countedMergeSort]
    | _ :: _ :: xs => simp at hl
  | succ k ih =>
    match l with
    | [] => simp [countedMergeSort]
    | [_] => simp [countedMergeSort]
    | x :: y :: xs =>
      let halves := splitInTwo ⟨x :: y :: xs, rfl⟩
      have hleft := halves.1.property
      have hright := halves.2.property
      have hsum : halves.1.1.length + halves.2.1.length = (x :: y :: xs).length := by omega
      rw [Nat.pow_succ] at hl
      have left := ih halves.1.1 (by omega)
      have right := ih halves.2.1 (by omega)
      have merge := countedMerge_comparisons_le
        (countedMergeSort halves.1.1 cmp).1 (countedMergeSort halves.2.1 cmp).1 cmp
      rw [countedMergeSort_length, countedMergeSort_length, hsum] at merge
      rw [countedMergeSort]
      calc
        _ ≤ halves.1.1.length * k + halves.2.1.length * k + (x :: y :: xs).length :=
          Nat.add_le_add (Nat.add_le_add left right) merge
        _ = (x :: y :: xs).length * (k + 1) := by rw [← Nat.add_mul, hsum, Nat.mul_succ]

end KVReads.RefineKV
