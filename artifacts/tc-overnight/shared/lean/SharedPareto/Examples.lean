module

public import SharedPareto.Proof

/-! Small exact tests in (first, second) loss order. -/

@[expose] public section

namespace SharedPareto.Examples

def conflict : Table :=
  [[⟨2, 1⟩, ⟨0, 2⟩], [⟨5, 0⟩, ⟨0, 2⟩]]

def middle : Point := ⟨⟨5, 2⟩, [1, 0]⟩

theorem all_four : frontier conflict =
    [⟨⟨7, 1⟩, [0, 0]⟩, middle, ⟨⟨2, 3⟩, [0, 1]⟩, ⟨⟨0, 4⟩, [1, 1]⟩] := by decide

def weighted (a b : Rat) (c : Cost) : Rat := a * c.first + b * c.second

/-- The inclusive budget 2 selects the point (5, 2). For every nonzero
nonnegative rational weighting, one of its neighbors is strictly better.
In fact it suffices that the two weights have positive sum. -/
theorem unsupported :
    query (frontier conflict) 2 = some middle ∧
    ∀ a b : Rat, 0 < a + b → ∃ q, Valid conflict q ∧
      weighted a b q.cost < weighted a b middle.cost := by
  refine ⟨by decide, ?_⟩
  intro a b h
  have better : a * 7 + b * 1 < a * 5 + b * 2 ∨ a * 2 + b * 3 < a * 5 + b * 2 := by
    grind
  rcases better with left | right
  · exact ⟨⟨⟨7, 1⟩, [0, 0]⟩, rfl, left⟩
  · exact ⟨⟨⟨2, 3⟩, [0, 1]⟩, rfl, right⟩

def budgets : List Rat := [0, 1, 2, 5 / 2, 3, 4, 10]

theorem thresholds :
    budgets.map (query (frontier conflict)) =
      [none, some ⟨⟨7, 1⟩, [0, 0]⟩, some middle, some middle,
       some ⟨⟨2, 3⟩, [0, 1]⟩, some ⟨⟨0, 4⟩, [1, 1]⟩, some ⟨⟨0, 4⟩, [1, 1]⟩] := by
  decide +kernel

def ties : Table :=
  [[⟨4, 2⟩, ⟨3, 3⟩, ⟨3, 2⟩, ⟨3, 2⟩, ⟨1, 6⟩]]

/-- There are ties on either coordinate separately and on the pair.
Right-to-left insertion retains index 3 when indices 2 and 3 coincide. -/
theorem dominance : frontier ties = [⟨⟨3, 2⟩, [3]⟩, ⟨⟨1, 6⟩, [4]⟩] := by decide

theorem boundary :
    query (frontier []) 0 = some ⟨⟨0, 0⟩, []⟩ ∧
    query (frontier []) (-1) = none ∧
    frontier [[]] = [] ∧
    evaluate conflict [0] = none ∧
    evaluate conflict [0, 0, 0] = none ∧
    evaluate conflict [2, 0] = none := by decide

end SharedPareto.Examples
