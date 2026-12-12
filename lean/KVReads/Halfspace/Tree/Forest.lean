module

public import KVReads.Halfspace.Tree.Exact
public import Mathlib.Data.Finset.Fin
public import Mathlib.Order.Interval.Finset.Nat

/-!
# Chronological forest and directory lookup

Fix a finite source history of capacity `n`. A directory at level `e`
represents the first `m` rows. A filled slot stores the newest block of
length `2^e`. Older blocks occupy strictly higher slots. A skipped slot
requires a nonempty tail, so there are no arbitrary leading zero bits.
Construction can use the interval offsets. The directory reader receives
no row IDs. It charges one visit per slot, including each skipped slot.
The top occupied slot includes the end marker.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d m e p : ℕ} {K V : Fin n → Fin d → ℤ}

/-- Chronological half-open interval, generated from the requested range.
Construction need not enumerate any other part of the source. -/
def intervalRows (n start len : ℕ) : Finset (Fin n) :=
  (Finset.Ico start (min n (start + len))).attachFin fun _ h =>
    lt_of_lt_of_le (Finset.mem_Ico.mp h).2 (min_le_left ..)

@[simp] theorem mem_intervalRows {i : Fin n} :
    i ∈ intervalRows n m p ↔ m ≤ i.val ∧ i.val < m + p := by
  simp [intervalRows, lt_min_iff, i.isLt]

theorem card_intervalRows (room : m + p ≤ n) :
    (intervalRows n m p).card = p := by
  simp [intervalRows, Finset.card_attachFin, min_eq_right room]

@[simp] theorem full_intervalRows : intervalRows n 0 n = Finset.univ := by
  ext i
  simp [i.isLt]

theorem sum_intervalRows {A : Type} [AddCommMonoid A] (f : Fin n → A) :
    ∑ i ∈ intervalRows n 0 (m + p), f i =
      (∑ i ∈ intervalRows n m p, f i) + ∑ i ∈ intervalRows n 0 m, f i := by
  have union : intervalRows n 0 (m + p) = intervalRows n m p ∪ intervalRows n 0 m := by
    ext i
    simp only [mem_intervalRows, Finset.mem_union]
    omega
  have separate : Disjoint (intervalRows n m p) (intervalRows n 0 m) := by
    apply Finset.disjoint_left.mpr
    intro i ha hb
    simp only [mem_intervalRows] at ha hb
    omega
  rw [union, Finset.sum_union separate]

/-- The natural-number indices are the current binary slot and the
number of source rows represented here and above. -/
inductive Forest (K V : Fin n → Fin d → ℤ) : ℕ → ℕ → Type 1 where
  | empty {e : ℕ} : Forest K V e 0
  | skip {e m : ℕ} (used : 0 < m) (older : Forest K V (e + 1) m) : Forest K V e m
  | slot {e m : ℕ} (room : m + 2 ^ e ≤ n) (older : Forest K V (e + 1) m)
      (block : Block K V (intervalRows n m (2 ^ e))) : Forest K V e (m + 2 ^ e)

namespace Forest

/-- One directory record plus the charged contributions of both parts. -/
def combine (current older : Reply d) : Reply d :=
  ⟨current.count + older.count,
    lookup (Vector.ofFn fun j => current.sum j + older.sum j),
    1 + current.visits + older.visits,
    current.inspections + older.inspections⟩

def read (Q : Fin d → ℤ) (T : ℤ) : {e m : ℕ} → Forest K V e m → Reply d
  | _, _, .empty => .empty
  | _, _, .skip _ older => combine Reply.empty (read Q T older)
  | _, _, .slot _ older block => combine (block.run Q T) (read Q T older)

/-- Every slot contributes precisely its own interval. -/
theorem exact (f : Forest K V e m) (Q : Fin d → ℤ) (T : ℤ) :
    Exact K V (intervalRows n 0 m) Q T (f.read Q T) := by
  induction f with
  | empty =>
    have h : intervalRows n 0 0 = ∅ := by ext; simp
    constructor <;> simp [read, Reply.empty, h]
  | skip _ _ ih =>
    constructor
    · simp only [read, combine, Reply.empty, Nat.zero_add, ih.count]
    · intro j
      simp only [read, combine, Reply.empty, lookup_ofFn_eq, zero_add, ih.sum]
  | slot _ _ block ih =>
    have ok := block.exact Q T
    constructor
    · rw [sum_intervalRows]
      simp only [read, combine, ok.count, ih.count]
    · intro j
      rw [sum_intervalRows]
      simp only [read, combine, lookup_ofFn_eq, ok.sum, ih.sum]

theorem read_count (f : Forest K V 0 n) (Q : Fin d → ℤ) (T : ℤ) :
    (f.read Q T).count = ∑ i, if T ≤ dot Q (K i) then 1 else 0 := by
  simpa only [full_intervalRows] using (f.exact Q T).count

theorem read_sum (f : Forest K V 0 n) (Q : Fin d → ℤ) (T : ℤ) (j : Fin d) :
    (f.read Q T).sum j = ∑ i, if T ≤ dot Q (K i) then V i j else 0 := by
  simpa only [full_intervalRows] using (f.exact Q T).sum j

end Forest

end KVReads.Halfspace
