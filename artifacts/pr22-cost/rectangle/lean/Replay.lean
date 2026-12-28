import LossRectangles
import Lean.Data.Json

open Lean LossRectangles

private abbrev Bounds := Nat × Nat

private structure RawTile where
  price : Bounds × Bounds
  cost : Bounds × Bounds
  deriving FromJson

private structure Fixture where
  name : String
  tiles : List RawTile
  through : Nat
  deriving FromJson

private def readRange (bounds : Bounds) : Except String Interval :=
  if h : bounds.1 ≤ bounds.2 then .ok ⟨bounds.1, bounds.2, h⟩ else .error "reversed interval"

private def readOptions (raw : Bounds × Bounds) : Except String (Bool → Interval) := do
  let zero ← readRange raw.1
  let one ← readRange raw.2
  return fun bit => if bit then one else zero

private def addTile (prefixBox : Sigma Box) (raw : RawTile) : Except String (Sigma Box) := do
  let prices ← readOptions raw.price
  let costs ← readOptions raw.cost
  return ⟨prefixBox.1 + 1, ⟨(prefixBox.2.price, prices), (prefixBox.2.cost, costs)⟩⟩

private def atBudget {n : Nat} (r : Box n) (labels ordered : List (Mask n))
    (stable : Bool) (b : Nat) : Json :=
  let stride := 2 ^ n
  let low := (reply stride (endpoint r false) b).map unsigned
  let high := (reply stride (endpoint r true) b).map unsigned
  let fixed := (labels.filter (certain stride r b)).map unsigned
  let bands := if stable then
      some ((ordered.filter fun m =>
        decide (total (ends r.cost false) m ≤ b ∧ b < total (ends r.cost true) m)).map unsigned)
    else none
  Json.mkObj [("low", toJson low), ("high", toJson high), ("fixed", toJson fixed),
    ("infeasible", toJson low.isNone), ("bands", toJson bands),
    ("lowQuote", toJson (quote (endpoint r false) b)),
    ("highQuote", toJson (quote (endpoint r true) b))]

private def replay (f : Fixture) : IO Json := do
  let ⟨n, r⟩ ← IO.ofExcept (f.tiles.foldlM addTile ⟨0, ⟨(), ()⟩⟩)
  let stride := 2 ^ n
  let byMask (a b : Mask n) := decide (unsigned a ≤ unsigned b)
  let labels := (allMasks n).mergeSort byMask
  let possible := (survivors stride r).mergeSort byMask
  let low := endpoint r false
  let ordered := possible.mergeSort fun a b =>
    decide (total low.cost a < total low.cost b ∨
      (total low.cost a = total low.cost b ∧ key stride low a ≤ key stride low b))
  let stable := orderPass stride r ordered
  let pairs := labels.flatMap fun x =>
    (labels.filter (fun m => decide (DominatesAt stride (favorable r m) x m))).map
      (fun m => (unsigned x, unsigned m))
  let favored := labels.map fun m =>
    let corner := favorable r m
    (reply stride corner (total corner.cost m)).map unsigned
  return Json.mkObj [("name", toJson f.name), ("possible", toJson (possible.map unsigned)),
    ("order", toJson (ordered.map unsigned)), ("stable", toJson stable),
    ("dominance", toJson pairs), ("favorable", toJson favored),
    ("queries", toJson ((List.range (f.through + 1)).map (atBudget r labels ordered stable)))]

def main (args : List String) : IO Unit := do
  let [input, output] := args | throw (IO.userError "expected input and output JSON paths")
  let json ← IO.ofExcept (Json.parse (← IO.FS.readFile input))
  let fixtures ← IO.ofExcept (fromJson? (α := List Fixture) json)
  let results ← fixtures.mapM replay
  IO.FS.writeFile output (toJson results).compress
