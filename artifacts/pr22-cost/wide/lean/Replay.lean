import WideDigits
import Lean.Data.Json

open Lean WideDigits

private structure Run where
  count : Nat
  weight : Int
  activation : Int
  deriving FromJson

private structure Fixture where
  name : String
  width : Nat
  weightShift : Nat
  expectedShift : Option Nat
  runs : List Run
  deriving FromJson

private def replay (f : Fixture) : IO Json := do
  let data := f.runs.flatMap (fun r => List.replicate r.count (Entry.mk r.weight r.activation))
  unless data.length ≤ f.width do throw (IO.userError s!"{f.name} has too many coordinates")
  let row := data ++ List.replicate (f.width - data.length) ⟨0, 0⟩
  let xs := row.map Entry.activation
  let first := firstShift xs
  unless first == f.expectedShift do throw (IO.userError s!"{f.name} selected {first}")
  let cuts := (List.range 27).filter (checkShift xs)
  let s := first.getD 26
  let d := digitDot row f.weightShift s
  let dots := [d .high .high, d .high .low, d .low .high, d .low .low]
  let a := radix f.weightShift
  let b := radix s
  let steps := mixSteps a b (d .high .high) (d .high .low) (d .low .high) (d .low .low)
  let dot := originalDot row
  unless mix a b (d .high .high) (d .high .low) (d .low .high) (d .low .low) == dot do
    throw (IO.userError s!"{f.name} reconstruction failed")
  return Json.mkObj [("name", toJson f.name), ("shift", toJson first), ("cuts", toJson cuts),
    ("mass", toJson [mass xs (Digit.high.read s), mass xs (Digit.low.read s)]),
    ("digitDots", toJson dots), ("mixSteps", toJson steps), ("dot", toJson dot)]

def main (args : List String) : IO Unit := do
  let [input, output] := args | throw (IO.userError "expected fixture and output paths")
  let json ← IO.ofExcept (Json.parse (← IO.FS.readFile input))
  let fixtures ← IO.ofExcept (fromJson? (α := List Fixture) json)
  let rows ← fixtures.mapM replay
  IO.FS.writeFile output (toJson rows).compress
  IO.println s!"Lean replayed {rows.length} rows"
