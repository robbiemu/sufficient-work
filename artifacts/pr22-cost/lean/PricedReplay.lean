import LossGate
import Lean.Data.Json

open Lean LossGate

private def cell (price cost : Nat) (radius : Nat := 0) : Global.Cell :=
  ⟨⟨price, cost⟩, ⟨0, radius⟩⟩

private def choices (x y : Global.Cell) : Global.Cells := fun _ b => if b then y else x

private structure Fixture where
  name : String
  cells : Global.Cells
  n : Nat
  budget : Nat
  expected : Reply
  truth : Option Truth := none
  ceiling : Option Nat := none
  work : Nat := 50_000_000
  memory : Nat := 1_000_000
  spent : Nat := 0
  exact : Option Reply := none
  fallback : Option Reply := none

private def fixtures : List Fixture :=
  let tick := (127*73)^2 * 2^514
  let tied := choices (cell 0 tick) (cell 0 0)
  let uncertain := choices (cell 1 5 1) (cell 3 1 1)
  let high : Truth := fun _ b => if b then ⟨3, 2⟩ else ⟨1, 6⟩
  let move := choices (cell 8 0) (cell 0 1)
  let either := choices (cell 3 0) (cell 1 1)
  let rates : Global.Cells := fun i =>
    if i = 0 then choices (cell 10 0) (cell 0 30) i
    else if i = 1 then choices (cell 2 0) (cell 0 1) i
    else choices (cell 1 0) (cell 0 1) i
  let reversed : Global.Cells := fun i =>
    if i = 0 then choices (cell 1 6) (cell 4 0) i
    else if i = 1 then choices (cell 4 0) (cell 0 5) i
    else choices (cell 3 7) (cell 1 2) i
  [ { name := "equal price, below switch", cells := tied, n := 1, budget := tick-1,
      expected := .winner 1 (some 0) },
    { name := "equal price, inclusive switch", cells := tied, n := 1, budget := tick,
      expected := .winner 0 (some 0) },
    { name := "equal cost and price at a merge", cells := either, n := 2, budget := 1,
      expected := .winner 1 (some 4) },
    { name := "unsupported deterministic winner", n := 2, budget := 2,
      cells := fun i => if i = 0 then choices (cell 1 0) (cell 0 2) i
        else choices (cell 2 0) (cell 0 3) i, expected := .winner 1 (some 2) },
    { name := "upper cost changes winner on exact fallback", cells := uncertain, n := 1, budget := 5,
      truth := some high, expected := .abstain, fallback := some (.winner 1 (some 3)) },
    { name := "upper cost at equality", cells := uncertain, n := 1, budget := 6,
      truth := some high, expected := .winner 0 (some 1) },
    { name := "reference upper cost at equality", cells := uncertain, n := 1, budget := 2,
      truth := some high, expected := .winner 1 (some 3) },
    { name := "fallback proves infeasibility", cells := uncertain, n := 1, budget := 0,
      truth := some high, expected := .abstain, fallback := some .infeasible },
    { name := "radius extends below zero", cells := choices (cell 1 1 3) (cell 5 0),
      n := 1, budget := 0, expected := .abstain, fallback := some (.winner 1 (some 5)) },
    { name := "fixed options cost no expansion", cells := choices (cell 7 3) (cell 4 2),
      n := 3, budget := 6, work := 0, memory := 0, expected := .winner 7 (some 12) },
    { name := "below lower minimum", cells := choices (cell 2 4) (cell 1 7),
      n := 1, budget := 3, expected := .infeasible },
    { name := "opposite reference bits and fixed row", cells := reversed, n := 3, budget := 8,
      expected := .winner 7 (some 5) },
    { name := "work just below capacity", cells := move, n := 1, budget := 1, work := 1,
      expected := .abstain, exact := some .abstain },
    { name := "resident just below capacity", cells := move, n := 1, budget := 1, memory := 2,
      expected := .abstain, exact := some .abstain },
    { name := "both caps at equality", cells := move, n := 1, budget := 1, work := 7,
      memory := 3, spent := 5, expected := .winner 1 (some 0) },
    { name := "prior work exhausts cap", cells := move, n := 1, budget := 1, work := 7,
      memory := 3, spent := 6, expected := .abstain, exact := some .abstain },
    { name := "rate order fits last expansion", cells := rates, n := 3, budget := 1,
      work := 12, memory := 9, expected := .winner 2 (some 11) },
    { name := "ceiling skips trades before capacity", cells := rates, n := 3, budget := 0,
      ceiling := some 0, work := 0, memory := 0, expected := .abstain,
      exact := some (.winner 0 (some 13)) },
    { name := "ceiling prunes combined trades", cells := either, n := 2, budget := 1,
      ceiling := some 1, expected := .winner 1 (some 4), exact := some (.winner 1 (some 4)) },
    { name := "ceiling below minimum precedes caps", cells := choices (cell 1 10) (cell 0 11),
      n := 4, budget := 39, ceiling := some 39, work := 0, memory := 0, expected := .abstain,
      exact := some .infeasible },
    { name := "fallback shares earlier work cap", cells := uncertain, n := 1, budget := 5,
      work := 3, memory := 3, truth := some high, expected := .abstain,
      exact := some (.winner 1 (some 3)), fallback := some .abstain } ]

private def wire : Reply → Json
  | .abstain => toJson "wait"
  | .infeasible => toJson "infeasible"
  | .winner m p => Json.mkObj [("mask", toJson m), ("price", toJson p)]

private def check (name : String) (got want : Reply) : IO Unit := do
  unless got = want do
    throw (IO.userError s!"{name}: got {repr got}, expected {repr want}")

private def replay (out : IO.FS.Handle) (f : Fixture) : IO Unit := do
  let t := f.truth.getD (Global.centers f.cells)
  let r := Priced.priceRows f.cells
  let paid := Priced.pricePlan r f.n f.work f.memory f.spent
  let gate := Priced.priceGate f.budget paid
  let exact := Priced.exactCurve t f.n f.work f.memory f.ceiling f.spent
  let exactAnswer := Priced.exactReply f.n f.budget exact
  let fallback := Priced.withFallback r t f.n f.budget f.work f.memory f.spent
  check f.name gate f.expected
  if let some want := f.exact then check f.name exactAnswer want
  if let some want := f.fallback then check f.name fallback want
  unless Priced.fits f.ceiling f.budget do throw (IO.userError s!"{f.name}: budget exceeds ceiling")
  let rows := (List.range f.n).map fun i => [false, true].map fun b =>
    let c := f.cells i b
    [c.center.price, c.center.cost, c.radius.cost]
  let actual := (List.range f.n).map fun i => [false, true].map fun b =>
    [(t i b).price, (t i b).cost]
  let quotes := paid.map fun p => p.quotes.map fun q => [q.cost, q.price, q.mask, q.high]
  let states := exact.map fun p => p.states.map fun s => [s.cost, s.key / 2^f.n, s.key % 2^f.n]
  let record := Json.mkObj [("name", toJson f.name), ("rows", toJson rows), ("actual", toJson actual),
    ("budget", toJson f.budget), ("ceiling", toJson f.ceiling), ("work", toJson f.work),
    ("memory", toJson f.memory), ("spent", toJson f.spent), ("quotes", toJson quotes),
    ("quoteExpanded", toJson (paid.map (·.expanded))), ("gate", wire gate), ("exactStates", toJson states),
    ("exactExpanded", toJson (exact.map (·.expanded))), ("exactReply", wire exactAnswer),
    ("fallback", wire fallback)]
  out.putStrLn record.compress
  IO.println s!"priced {f.name}: {repr gate}; exact {repr exactAnswer}; fallback {repr fallback}"

def main (args : List String) : IO Unit := do
  let [path] := args | throw (IO.userError "expected a shared fixture transcript path")
  IO.FS.withFile path .write (fun out => fixtures.forM (replay out))
  let empty := Priced.exactCurve (fun _ _ => ⟨0, 0⟩) 0 0 0
  check "Lean empty product" (Priced.exactReply 0 0 empty) (.winner 0 (some 0))
  IO.println "priced Lean empty product: mask 0, price 0"
