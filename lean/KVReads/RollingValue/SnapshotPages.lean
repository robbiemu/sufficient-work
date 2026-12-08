module

public import KVReads.RollingValue.Cache
public import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.List.Defs

/-! Canonical indices of the published rows. Every sealed list position has a page,
and the local suffix has its own page even when it contains no rows. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RollingValue.Cache

variable {α β γ : Type*} (cache : Cache α)

/-- The chronological position of a seal, counting the oldest tile as zero. -/
abbrev Tile := Fin cache.sealed.length

/-- `some j` denotes sealed tile `j`, and `none` denotes the exact suffix. -/
abbrev Page := Option cache.Tile

def pageRows : cache.Page → List α
  | some j => cache.sealed[j.val]
  | none => cache.tail

abbrev Row (p : cache.Page) := Fin (cache.pageRows p).length

def source (p : cache.Page) (i : cache.Row p) : α := (cache.pageRows p)[i.val]

def original (value : α → β) (p : cache.Page) (i : cache.Row p) : β := value (cache.source p i)

/-- List a paged quantity in visible history order, including repeated source rows. -/
def flattenRows (data : (p : cache.Page) → cache.Row p → β) : List β :=
  (List.ofFn fun j : cache.Tile ↦ List.ofFn (data (some j))).flatten ++ List.ofFn (data none)

theorem flattenRows_source : cache.flattenRows cache.source = cache.rows := by
  have page (p : cache.Page) : List.ofFn (cache.source p) = cache.pageRows p := List.ofFn_getElem
  have sealed : (List.ofFn fun j : cache.Tile ↦ List.ofFn (cache.source (some j))) = cache.sealed :=
    (congrArg List.ofFn (funext fun j ↦ page (some j))).trans List.ofFn_getElem
  exact congrArg₂ (· ++ ·) (congrArg List.flatten sealed) (page none)

theorem flattenRows_map (data : (p : cache.Page) → cache.Row p → β) (f : β → γ) :
    (cache.flattenRows data).map f = cache.flattenRows (fun p i ↦ f (data p i)) := by
  simp [flattenRows, List.map_flatten, List.map_ofFn, Function.comp_def]

/-- Pairing paged quantities before flattening gives the same chronological pairs
as zipping their flattened lists, including pages whose length is zero. -/
theorem zipWith_flattenRows {δ : Type*} (f : β → γ → δ)
    (x : (p : cache.Page) → cache.Row p → β) (y : (p : cache.Page) → cache.Row p → γ) :
    List.zipWith f (cache.flattenRows x) (cache.flattenRows y) =
      cache.flattenRows (fun p i ↦ f (x p i) (y p i)) := by
  let pairs (p : cache.Page) (i : cache.Row p) := (x p i, y p i)
  calc
    _ = List.zipWith f ((cache.flattenRows pairs).map Prod.fst) ((cache.flattenRows pairs).map Prod.snd) :=
      congrArg₂ (List.zipWith f) (cache.flattenRows_map pairs Prod.fst).symm
        (cache.flattenRows_map pairs Prod.snd).symm
    _ = _ := by rw [List.zipWith_map, List.zipWith_self, flattenRows_map]

theorem flattenRows_original (value : α → β) :
    cache.flattenRows (cache.original value) = cache.rows.map value := by
  rw [← flattenRows_source cache, flattenRows_map]
  rfl

/-- The two finite sums cover each chronological occurrence once. A page of length
zero simply contributes the empty sum. -/
theorem sum_pages_eq_flattenRows_sum [AddCommMonoid β] (data : (p : cache.Page) → cache.Row p → β) :
    (∑ p, ∑ i, data p i) = (cache.flattenRows data).sum := by
  rw [Fintype.sum_option]
  simp [flattenRows, List.sum_flatten, List.map_ofFn, Fin.sum_ofFn, Function.comp_def, add_comm]

/-- A quantity can depend on an individual occurrence (for example, a weight) and
on its actual source row. The flat formula zips it with the visible cache itself. -/
theorem sum_with_source [AddCommMonoid γ] (data : (p : cache.Page) → cache.Row p → β)
    (f : β → α → γ) :
    (∑ p, ∑ i, f (data p i) (cache.source p i)) =
      (List.zipWith f (cache.flattenRows data) cache.rows).sum := by
  rw [← cache.flattenRows_source, zipWith_flattenRows, sum_pages_eq_flattenRows_sum]

theorem sum_original [AddCommMonoid β] (value : α → β) :
    (∑ p, ∑ i, cache.original value p i) = (cache.rows.map value).sum := by
  rw [sum_pages_eq_flattenRows_sum, flattenRows_original]

/-- In particular, the canonical row order after arbitrarily many completed appends
is the old visible history followed by precisely the appended rows. -/
theorem flattenRows_appendRows (tileSize keep : ℕ) (added : List α) :
    let published := cache.appendRows tileSize keep added
    published.flattenRows published.source = cache.rows ++ added := by
  dsimp only
  rw [flattenRows_source, rows_appendRows]

theorem sealedRows_nonempty {tileSize keep : ℕ} (hsize : 0 < tileSize)
    (valid : cache.Valid tileSize keep) (j : cache.Tile) : Nonempty (cache.Row (some j)) := by
  have hlen := valid.1 cache.sealed[j.val] (List.getElem_mem j.isLt)
  exact ⟨⟨0, hlen ▸ hsize⟩⟩

end KVReads.RollingValue.Cache
