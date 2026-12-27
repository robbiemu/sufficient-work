module

public import CalibrationInformation.Recovery
public import Mathlib.Data.Fintype.Prod

/-! Every two distinct labelled tables have disjoint admissible replies at some
rational ceiling. One finite collection of ceilings distinguishes a finite source family. -/

@[expose] public section

namespace CalibrationInformation

variable {Tile Source : Type*} [Fintype Tile] [DecidableEq Tile]

theorem exists_separating_budget {d e : Table Tile} (hd : CountSeparated d)
    (he : CountSeparated e) (hne : d ≠ e) :
    ∃ budget, ∀ answer, ¬(Admissible d budget answer ∧ Admissible e budget answer) := by
  by_contra! hall
  choose read hread using hall
  exact hne (pricedWitness_identifies (read := read) hd he
    (fun b ↦ (hread b).1) (fun b ↦ (hread b).2))

theorem finite_separating_budgets [Fintype Source] (table : Source → Table Tile)
    (distinct : Function.Injective table) (separated : ∀ x, CountSeparated (table x)) :
    ∃ budgets : Finset ℚ, ∀ x y, x ≠ y → ∃ b ∈ budgets, ∀ a,
      ¬(Admissible (table x) b a ∧ Admissible (table y) b a) := by
  classical
  let witness (x y : Source) (h : x ≠ y) :=
    exists_separating_budget (separated x) (separated y) (fun heq ↦ h (distinct heq))
  let query (p : Source × Source) : ℚ :=
    if h : p.1 = p.2 then 0 else (witness p.1 p.2 h).choose
  refine ⟨Finset.univ.image query, ?_⟩
  intro x y hxy
  refine ⟨query (x, y), Finset.mem_image.mpr ⟨(x,y), Finset.mem_univ _, rfl⟩, ?_⟩
  dsimp only [query]
  simp only [hxy, dite_false]
  exact (witness x y hxy).choose_spec

end CalibrationInformation
