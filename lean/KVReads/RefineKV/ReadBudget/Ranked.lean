module

public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Data.Finset.Dedup
public import Mathlib.Data.List.Sort

/-! A descending order of the pages, including ties. -/

@[expose] public section

namespace KVReads.RefineKV

variable {Page : Type*}

/-- Sort by decreasing key, using the existing order for ties. -/
def descendingOrder {R : Type*} [LE R] [DecidableLE R] (pages : List Page) (key : Page → R) :
    List Page :=
  pages.mergeSort fun p q => decide (key q ≤ key p)

noncomputable def rankedPages (pages : Finset Page) (key : Page → ℝ) : List Page :=
  descendingOrder pages.toList key

theorem rankedPages_perm (pages : Finset Page) (key : Page → ℝ) :
    (rankedPages pages key).Perm pages.toList :=
  List.mergeSort_perm _ _

theorem rankedPages_pairwise (pages : Finset Page) (key : Page → ℝ) :
    (rankedPages pages key).Pairwise (fun p q => key q ≤ key p) := by
  let r : Page → Page → Prop := fun p q => key q ≤ key p
  let : Std.Total r := ⟨fun p q => le_total (key q) (key p)⟩
  let : IsTrans Page r := ⟨fun _ _ _ hp hq => hq.trans hp⟩
  simpa only [rankedPages, descendingOrder, r] using List.pairwise_mergeSort' r pages.toList

theorem rankedPages_nodup (pages : Finset Page) (key : Page → ℝ) :
    (rankedPages pages key).Nodup :=
  (rankedPages_perm pages key).nodup_iff.mpr pages.nodup_toList

@[simp] theorem rankedPages_toFinset [DecidableEq Page] (pages : Finset Page) (key : Page → ℝ) :
    (rankedPages pages key).toFinset = pages := by
  ext p
  rw [List.mem_toFinset, (rankedPages_perm pages key).mem_iff, Finset.mem_toList]

theorem rankedPages_length (pages : Finset Page) (key : Page → ℝ) :
    (rankedPages pages key).length = pages.card :=
  (rankedPages_perm pages key).length_eq.trans pages.length_toList

end KVReads.RefineKV
