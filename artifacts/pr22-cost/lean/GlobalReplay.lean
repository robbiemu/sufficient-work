import LossGate
import Lean.Data.Json

open Lean LossGate

private def cell (price cost : Nat) (priceRadius costRadius : Nat := 0) : Global.Cell :=
  ⟨⟨price,cost⟩, ⟨priceRadius,costRadius⟩⟩

private def pair (a b : Global.Cell) : Global.Cells := fun _ on => if on then b else a

private structure Fixture where
  name : String
  cells : Global.Cells
  n : Nat
  budget : Nat
  expected : Reply
  work : Nat := 50_000_000
  memory : Nat := 1_000_000
  truth : Option Truth := none
  expectedLength : Option Nat := none
  localAbstain : Bool := false

private def fixtures : List Fixture :=
  let free := pair (cell 16 0) (cell 0 1)
  let lower := cell 4 4 1 1
  let higher := cell 6 4 1 1
  let touching := pair lower higher
  let bothFive : Truth := fun _ _ => ⟨5,5⟩
  let varying : Global.Cells := fun i =>
    if i = 0 then pair (cell 0 0 1 2) (cell 10 10) i
    else pair (cell 0 0 0 5) (cell 10 10 4 3) i
  [ { name := "13 free rows", cells := free, n := 13, budget := 13,
      expected := .winner 8191 none, expectedLength := some 26, localAbstain := true },
    { name := "equal endpoint prices, smaller mask", cells := touching, n := 1, budget := 5,
      expected := .winner 0 none, truth := some bothFive },
    { name := "equal endpoint prices, larger mask", cells := pair higher lower, n := 1, budget := 5,
      expected := .abstain, truth := some bothFive },
    { name := "below upper cost", cells := touching, n := 1, budget := 4, expected := .abstain,
      truth := some bothFive },
    { name := "below optimistic costs", cells := touching, n := 1, budget := 2,
      expected := .infeasible, truth := some bothFive },
    { name := "dominated center still a rival", cells := pair (cell 2 0 2 0) (cell 3 1 1 0),
      n := 1, budget := 1, expected := .abstain,
      truth := some (fun _ b => if b then ⟨2,1⟩ else ⟨4,0⟩) },
    { name := "different row maxima", cells := varying, n := 2, budget := 7,
      expected := .winner 0 none },
    { name := "single budget-eligible state", cells := free, n := 1, budget := 0,
      expected := .winner 0 none },
    { name := "work cap", cells := free, n := 1, budget := 1, work := 1,
      expected := .abstain },
    { name := "resident cap", cells := free, n := 1, budget := 1, memory := 4,
      expected := .abstain },
    { name := "exact capacity", cells := free, n := 1, budget := 1, work := 2, memory := 5,
      expected := .winner 1 none },
    { name := "empty global product", cells := free, n := 0, budget := 0, work := 0, memory := 0,
      expected := .winner 0 none } ]

private def wire : Reply → Json
  | .abstain => toJson "wait"
  | .infeasible => toJson "infeasible"
  | .winner m p => Json.mkObj [("mask", toJson m), ("price", toJson p)]

private def asRows (cells : Global.Cells) : Rows := fun i b =>
  let c := cells i b
  ⟨⟨c.center.price - c.radius.price, c.center.cost - c.radius.cost⟩, c.center.add c.radius⟩

private def replay (out : IO.FS.Handle) (f : Fixture) : IO Unit := do
  let r := f.cells
  let t := f.truth.getD (Global.centers r)
  let plan := Global.plan r f.n f.work f.memory f.n
  let e := (plan.map (·.radius)).getD (Global.allowance r f.n)
  let reply := Global.gate f.budget plan
  unless reply = f.expected do
    throw (IO.userError s!"{f.name}: got {repr reply}, expected {repr f.expected}")
  if let some want := f.expectedLength then
    unless plan.map (fun p => p.states.length) = some want do
      throw (IO.userError s!"{f.name}: expected {want} surviving states")
  if f.localAbstain then
    unless run false (asRows r) f.n f.budget 4096 = .abstain do
      throw (IO.userError s!"{f.name}: tilewise plan must abstain")
  let rows := (List.range f.n).map fun i => [false, true].map fun b =>
    let c := r i b
    [c.center.price, c.radius.price, c.center.cost, c.radius.cost]
  let actual := (List.range f.n).map fun i => [false, true].map fun b =>
    [(t i b).price, (t i b).cost]
  let states := plan.map (fun p => p.states.map (fun s => [s.cost, s.key]))
  let paid := withExactPrice (fun m => (total t f.n m).price) reply
  let record := Json.mkObj [("name", toJson f.name), ("rows", toJson rows), ("actual", toJson actual),
    ("budget", toJson f.budget), ("work", toJson f.work), ("memory", toJson f.memory),
    ("radius", toJson [e.price, e.cost]), ("states", toJson states),
    ("expanded", toJson (plan.map (fun p => p.expanded))), ("localAbstain", toJson f.localAbstain),
    ("reply", wire reply), ("priced", wire paid)]
  out.putStrLn record.compress
  IO.println s!"global {f.name}: {repr reply}; with exact pricing {repr paid}"

def main (args : List String) : IO Unit := do
  let [path] := args | throw (IO.userError "expected a path for the shared fixture transcript")
  IO.FS.withFile path .write (fun out => fixtures.forM (replay out))
