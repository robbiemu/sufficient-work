module

public import Mathlib.Data.List.TakeDrop
import Lean.Elab.Tactic.Omega

/-! The chronological state in Lemma 2 of the growing-cache manuscript. Each list
position is a source row, which can carry an associated value or seal witness. -/

@[expose] public section

namespace KVReads.RollingValue

structure Cache (α : Type*) where
  sealed : List (List α)
  tail : List α

namespace Cache

variable {α : Type*}

/-- The published tiles followed by the exact local suffix. -/
def rows (cache : Cache α) : List α := cache.sealed.flatten ++ cache.tail

/-- The tail may start shorter than the protected suffix before the first seal. -/
def Valid (tileSize keep : ℕ) (cache : Cache α) : Prop :=
  (∀ tile ∈ cache.sealed, tile.length = tileSize) ∧
    cache.tail.length < keep + tileSize ∧
    (cache.sealed = [] ∨ keep ≤ cache.tail.length)

def empty : Cache α := ⟨[], []⟩

def appendRow (tileSize keep : ℕ) (cache : Cache α) (row : α) : Cache α :=
  let tail := cache.tail ++ [row]
  if keep + tileSize ≤ tail.length then
    ⟨cache.sealed ++ [tail.take tileSize], tail.drop tileSize⟩
  else
    ⟨cache.sealed, tail⟩

theorem empty_valid {tileSize keep : ℕ} (hsize : 0 < tileSize) :
    (empty : Cache α).Valid tileSize keep := by
  simp [Valid, empty]
  omega

theorem rows_appendRow (tileSize keep : ℕ) (cache : Cache α) (row : α) :
    (cache.appendRow tileSize keep row).rows = cache.rows ++ [row] := by
  unfold appendRow
  dsimp only
  split <;> simp [rows, List.flatten_append, List.append_assoc, List.take_append_drop]

theorem sealed_appendRow_prefix (tileSize keep : ℕ) (cache : Cache α) (row : α) :
    ∃ newTiles, (cache.appendRow tileSize keep row).sealed = cache.sealed ++ newTiles := by
  unfold appendRow
  dsimp only
  split
  · exact ⟨[_], rfl⟩
  · exact ⟨[], by simp⟩

theorem valid_appendRow {tileSize keep : ℕ} (hsize : 0 < tileSize) (cache : Cache α)
    (h : cache.Valid tileSize keep) (row : α) :
    (cache.appendRow tileSize keep row).Valid tileSize keep := by
  rcases h with ⟨htiles, htail, hkeep⟩
  let tail := cache.tail ++ [row]
  have hlength : tail.length = cache.tail.length + 1 := by simp [tail]
  change Valid tileSize keep
    (if keep + tileSize ≤ tail.length then
      ⟨cache.sealed ++ [tail.take tileSize], tail.drop tileSize⟩ else ⟨cache.sealed, tail⟩)
  split
  · rename_i hseal
    have hcapacity : tail.length = keep + tileSize := by omega
    refine ⟨?_, ?_, Or.inr ?_⟩
    · intro tile htile
      simp only [List.mem_append, List.mem_singleton] at htile
      rcases htile with htile | rfl
      · exact htiles _ htile
      · simp [List.length_take, hcapacity, Nat.min_eq_left (by omega : tileSize ≤ keep + tileSize)]
    · simp only [List.length_drop, hcapacity]
      omega
    · simp only [List.length_drop, hcapacity]
      omega
  · rename_i hseal
    refine ⟨htiles, ?_, ?_⟩
    · change tail.length < keep + tileSize
      omega
    · change cache.sealed = [] ∨ keep ≤ tail.length
      exact hkeep.imp_right (by omega)

/-- Completed appends preserve the exact chronological concatenation. -/
def appendRows (tileSize keep : ℕ) (cache : Cache α) (added : List α) : Cache α :=
  added.foldl (fun current row ↦ current.appendRow tileSize keep row) cache

theorem rows_appendRows (tileSize keep : ℕ) (cache : Cache α) (added : List α) :
    (cache.appendRows tileSize keep added).rows = cache.rows ++ added := by
  induction added generalizing cache with
  | nil => simp [appendRows]
  | cons row added ih =>
    change ((cache.appendRow tileSize keep row).appendRows tileSize keep added).rows = _
    rw [ih, rows_appendRow]
    simp [List.append_assoc]

theorem valid_appendRows {tileSize keep : ℕ} (hsize : 0 < tileSize) (cache : Cache α)
    (valid : cache.Valid tileSize keep) (added : List α) :
    (cache.appendRows tileSize keep added).Valid tileSize keep := by
  induction added generalizing cache with
  | nil => exact valid
  | cons row added ih =>
    exact ih (cache.appendRow tileSize keep row) (valid_appendRow hsize cache valid row)

private theorem flatten_length (tiles : List (List α)) (tileSize : ℕ)
    (hlen : ∀ tile ∈ tiles, tile.length = tileSize) :
    tiles.flatten.length = tileSize * tiles.length := by
  induction tiles with
  | nil => simp
  | cons head rest ih =>
    simp only [List.flatten_cons, List.length_append, List.length_cons, Nat.mul_add, Nat.mul_one]
    rw [hlen head (by simp), ih (fun tile ht ↦ hlen tile (by simp [ht])), Nat.add_comm]

/-- The tile count also identifies the sealed prefix length in chronological order. -/
theorem sealed_count {tileSize keep : ℕ} (hsize : 0 < tileSize) (cache : Cache α)
    (valid : cache.Valid tileSize keep) :
    (cache.rows.length - keep) / tileSize = cache.sealed.length := by
  rcases valid with ⟨htiles, htail, hkeep⟩
  simp only [rows, List.length_append, flatten_length _ _ htiles]
  rcases hkeep with hnone | hlong
  · simp only [hnone, List.length_nil, Nat.mul_zero, Nat.zero_add]
    exact Nat.div_eq_of_lt (by omega)
  · rw [show tileSize * cache.sealed.length + cache.tail.length - keep =
      tileSize * cache.sealed.length + (cache.tail.length - keep) by omega]
    rw [Nat.mul_add_div hsize, Nat.div_eq_of_lt (by omega : cache.tail.length - keep < tileSize),
      Nat.add_zero]

end Cache

end KVReads.RollingValue
