module

public import KVReads.Li.Reader.Lists

/-! # What can be inferred from exact lists

The target is Li's missed sampled weight. The complete-scan reference
below is never run by the index. A controller may project the replies
to any sequence of reached tests, even if it chooses them adaptively. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (precision)

variable {B m H : ℕ} [NeZero B] [NeZero m]

noncomputable def fullScan (s : Scores B m H) (R : Window B m) (g : Grid H)
    (u : Address B m → ℝ) (h : Fin H) : Finset (Address B m) := by
  classical
  exact univ.filter fun a =>
    a ∉ addresses R ∧ u a ≤ weights s h a / ((g h).threshold (precision (B*m)):ℝ)

noncomputable def missed (s : Scores B m H) (R : Window B m) (g : Grid H)
    (u : Address B m → ℝ) (lists : Fin H → Finset (Address B m)) (h : Fin H) :=
  ∑ a ∈ fullScan s R g u h \ lists h, max (weights s h a) ((g h).threshold (precision (B*m)):ℝ)

variable {s : Scores B m H} {R : Window B m} {g : Grid H}
  {u : Address B m → ℝ} {lists : Fin H → Finset (Address B m)}

theorem ExactLists.eq (ok : ExactLists s R g u lists) : lists = fullScan s R g u := by
  funext h
  ext a
  simp only [fullScan, mem_filter, mem_univ, true_and, ok h a]

theorem ExactLists.zero_missed (ok : ExactLists s R g u lists) (h : Fin H) :
    missed s R g u lists h = 0 := by simp [missed, ok.eq]

theorem ExactLists.replies (ok : ExactLists s R g u lists) {α : Type*}
    (controller : (Fin H → Finset (Address B m)) → α) :
    controller lists = controller (fullScan s R g u) := congrArg controller ok.eq

/-- With a zero query and threshold one, every pool ID has to be output.
This does not apply to a symbolic description or a sum. -/
theorem ExactLists.all_hit (ok : ExactLists s R g u lists) (h : Fin H)
    (hq : ∀ a, s h a = 0) (ht : (g h).threshold (precision (B*m)) = 1)
    (hu : ∀ a, u a ≤ 1) :
    (lists h).card = B*m - (addresses R).card := by
  obtain ⟨a, ha⟩ := max_witness s h
  have he : lists h = univ \ addresses R := by
    ext i
    simp [ok h i, weights, deficit, ha, hq, ht, hu i]
  rw [he, card_sdiff_of_subset (subset_univ _)]
  simp [Address]

end KVReads.Li
