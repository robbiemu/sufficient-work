module

public import ProbeLimits.FullPanels.Orders
public import ProbeLimits.FullPanels.Classifier
public import ProbeLimits.FullPanels.Padding

/-! Decode the actual levels of the moving-cutoff schedule into coordinate-input
gradients of one classifier. Only the requested ID and its own current level are
used in a numerical simulation of an arbitrary full-gradient policy. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors

def encode (n : ℕ) : ℝ := (n + 1 : ℝ) * radius / 2048

theorem encode_strict : StrictMono encode := by
  intro n m h
  have hn : (n : ℝ) < (m : ℝ) := by exact_mod_cast h
  unfold encode radius
  linarith

theorem encode_range {n : ℕ} (h : n < 1064) : 0 < encode n ∧ encode n < 2*radius/3 := by
  have hn : (n : ℝ) < 1064 := by exact_mod_cast h
  have hn0 : 0 ≤ (n : ℝ) := Nat.cast_nonneg _
  unfold encode radius
  constructor <;> linarith

def assignment (levels : Oracle ℕ) : Id → ℝ := fun i ↦ encode (levels i)

theorem perfect_level_lt {L r : ℕ} (w : Schedule L r) (cut : Fin (L+1)) (i : Id) :
    (scores L r).perfect w cut i < 64 + 2*r*L := by
  have hc : cut.val ≤ L := by omega
  have top : start r L + 16 = 64 + 2*r*L := by simp [start, Nat.mul_comm L]; omega
  rw [← top]
  cases i with
  | inl i => exact ((insider_profile w hc).1 i).2
  | inr o =>
    exact ((outsider_profile w hc).1 o).trans_le
      ((Nat.add_le_add_left (Nat.mul_le_mul_right _ hc) _).trans (Nat.le_add_right _ _))

theorem family_range {L r : ℕ} (count : 64 + 2*r*L ≤ 1064) (p : PanelIndex L r) :
    InRange (assignment (indexedPanel (scores L r) p)) := by
  rintro i
  rcases p with ⟨cut,w⟩ | ⟨j,w⟩
  · exact encode_range ((perfect_level_lt w cut i).trans_le count)
  · exact encode_range ((bad_level_lt w j i).trans_le count)

theorem family_distinct {L r : ℕ} (p : PanelIndex L r) :
    Function.Injective (assignment (indexedPanel (scores L r) p)) := by
  rcases p with ⟨cut,w⟩ | ⟨j,w⟩
  · exact encode_strict.injective.comp (perfect_distinct w (cut := cut.val) (by omega))
  · exact encode_strict.injective.comp (bad_distinct w j)

theorem perfect_top {L r : ℕ} (count : 64 + 2*r*L ≤ 1064) (priority : Ranking 16 48)
    (w : Schedule L r) (cut : Fin (L+1)) :
    fullTop (orderBy priority (score (panel (assignment ((scores L r).perfect w cut))))) = insiders := by
  rw [scores_eq (assignment ((scores L r).perfect w cut)) (family_range count (.inl (cut,w)))]
  apply top_of_separation _ _ _ insiders_card
  rintro (i | o) hi (k | p) hp <;> simp [insiders, headSet] at hi hp
  exact encode_strict (perfect_separation w (cut := cut.val) (by omega) i p)

theorem bad_top {L r : ℕ} (count : 64 + 2*r*L ≤ 1064) (priority : Ranking 16 48)
    (w : Schedule L r) (j : Fin L) :
    fullTop (orderBy priority (score (panel (assignment ((scores L r).bad w j))))) = badWinners w j := by
  rw [scores_eq (assignment ((scores L r).bad w j)) (family_range count (.inr (j,w)))]
  apply top_of_separation _ _ _ (bad_winners w j).1
  exact fun i hi o ho ↦ encode_strict ((bad_winners w j).2.2 i hi o ho)

theorem one_bad_exchange {L : ℕ} (w : Schedule L 1) (j : Fin L) :
    ∃ i o, badWinners w j = exchanged i o := by
  obtain ⟨i,hi⟩ := card_eq_one.mp (marks_card (w j).1)
  obtain ⟨o,ho⟩ := card_eq_one.mp (marks_card (w j).2)
  refine ⟨i,o,?_⟩
  ext k
  cases k <;> simp [badWinners, exchanged, insiders, headSet, hi, ho]

/-- The same adaptive policy can be run on integer levels by reconstructing the
whole, row-local gradient before taking each branch. Repeated probes are permitted. -/
def onLevels (tree : Policy Space) : Policy ℕ :=
  match tree with
  | .stop a => .stop a
  | .ask i next => .ask i fun n ↦ onLevels (next (row i (encode n)))

theorem onLevels_spec (tree : Policy Space) (levels : Oracle ℕ) :
    queried (onLevels tree) levels = queried tree (panel (assignment levels)) ∧
      (view (onLevels tree) levels).approve = (view tree (panel (assignment levels))).approve := by
  induction tree with
  | stop => exact ⟨rfl,rfl⟩
  | ask i next ih =>
    have h := ih (row i (encode (levels i)))
    exact ⟨(queried_ask i _ _).trans ((congrArg (insert i) h.1).trans (queried_ask i _ _).symm), h.2⟩

end ProbeLimits.FullPanels
