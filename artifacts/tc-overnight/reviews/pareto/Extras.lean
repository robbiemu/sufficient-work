module

public import SharedPareto.Examples
meta import SharedPareto.Examples

open SharedPareto SharedPareto.Examples

-- Recover the general iff in terms of actual lists directly from solve.
public theorem SharedParetoReview.budget_iff (rows : Table) (b : Budget) :
    queryBudget (frontier rows) b = none ↔
      ¬ ∃ w c, evaluate rows w = some c ∧ b.fits c.second := by
  have cert := (solve rows).2 b
  cases h : queryBudget (frontier rows) b with
  | none =>
    rw [h] at cert
    refine ⟨fun _ => ?_, fun _ => rfl⟩
    rintro ⟨w, c, hw, hb⟩
    exact cert ⟨c, w⟩ hw hb
  | some p =>
    rw [h] at cert
    obtain ⟨hp, hb, _⟩ := cert
    exact ⟨by simp, fun bad => (bad ⟨p.choices, p.cost, hp, hb⟩).elim⟩

#print axioms SharedParetoReview.budget_iff

def every : Budget where
  fits _ := True
  dec _ := inferInstance
  lower _ _ := True.intro

def never : Budget where
  fits _ := False
  dec _ := inferInstance
  lower _ h := h

def belowThree : Budget where
  fits n := n < 3
  dec _ := inferInstance
  lower h hn := Nat.lt_of_le_of_lt h hn

def listsUpToTwo {α : Type} (xs : List α) : List (List α) :=
  [[]] ++ xs.map (fun x => [x]) ++ xs.flatMap (fun x => xs.map (fun y => [x,y]))

def fixtures : List Table :=
  let costs : List Cost := [⟨0,0⟩, ⟨0,1⟩, ⟨1,0⟩, ⟨1,1⟩]
  listsUpToTwo (listsUpToTwo costs) ++ [conflict, ties,
    [[⟨2^90,2^70⟩, ⟨0,2^70 + 1⟩], [⟨0,2^70+2⟩, ⟨2^90,1⟩]],
    [[⟨7,0⟩, ⟨1,1⟩, ⟨0,5⟩], [⟨0,0⟩], [⟨7,0⟩, ⟨1,1⟩, ⟨0,5⟩]],
    [[⟨1,2⟩], [], [⟨2,1⟩]]]

def showCost (c : Cost) := (c.first, c.second)
def showPoint (p : Point) := (p.cost.first, p.cost.second, p.choices)
def showAnswer (p : Option Point) : String := (p.map (toString ∘ showPoint)).getD "None"

public def main : IO Unit := do
  let limits : List Rat := [-1, 0, 1/2, 1, 2, 5/2, 3, 4, 5, 6, 2^70+1, 2^71+3]
  for table in fixtures do
    let xs := frontier table
    let answers := limits.map (fun q => showAnswer (query xs q)) ++
      [every, never, belowThree].map (fun b => showAnswer (queryBudget xs b))
    IO.println (String.intercalate "\t" ([toString (table.map (·.map showCost)),
      toString (xs.map showPoint)] ++ answers))
