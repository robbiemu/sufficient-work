import ThresholdBands
import Lean.Data.Json

open Lean ThresholdBands

deriving instance FromJson for Switch

private structure Fixture where
  name : String
  rows : List (Switch Nat)
  through : Nat
  marks : List Nat
  ordered : Bool
  expectedFlags : List (List Bool)
  deriving FromJson

private def atBudget (rows : List (Switch Nat)) (budget : Nat) : Json :=
  let hits := (rows.filter (fun t => decide (InBand t budget))).map Switch.label
  Json.mkObj [("budget", toJson budget), ("reference", toJson (reply Switch.reference rows budget)),
    ("control", toJson (reply Switch.control rows budget)), ("bands", toJson hits)]

private def replay (f : Fixture) : IO Json := do
  let ordered := @decide (Ordered f.rows) (by unfold Ordered; infer_instance)
  unless ordered == f.ordered do throw (IO.userError s!"{f.name} order differs")
  let flags := f.rows.map (probeFlags f.rows)
  unless flags == f.expectedFlags do throw (IO.userError s!"{f.name} probe flags differ")
  let some marks := f.marks.mapM (fun i => f.rows[i]?) | throw (IO.userError "invalid mark")
  let count := (marks.flatMap (probeFlags f.rows)).count true
  return Json.mkObj [("name", toJson f.name), ("ordered", toJson ordered),
    ("budgets", toJson ((List.range (f.through + 1)).map (atBudget f.rows))),
    ("flags", toJson flags), ("markedFailures", toJson count)]

def main (args : List String) : IO Unit := do
  let [input, output] := args | throw (IO.userError "expected fixture and output paths")
  let json ← IO.ofExcept (Json.parse (← IO.FS.readFile input))
  let fixtures ← IO.ofExcept (fromJson? (α := List Fixture) json)
  let data ← fixtures.mapM replay
  IO.FS.writeFile output (toJson data).compress
  IO.println s!"Lean replayed {data.length} threshold fixtures"
