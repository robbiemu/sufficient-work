module

public import CalibrationInformation.ExactReader

/-! Three-tile examples from the calibration report and the tied-price review. -/

@[expose] public section

namespace CalibrationInformation.ExactReplay

open Finset

abbrev Mask := Finset (Fin 3)

def masks : List Mask := [∅, {0}, {1}, {0, 1}, {2}, {0, 2}, {1, 2}, {0, 1, 2}]

theorem all_masks : ∀ t : Mask, t ∈ masks := by decide +kernel

def three (a b c : ℚ) (i : Fin 3) : ℚ := if i = 0 then a else if i = 1 then b else c

def reportTable : Table (Fin 3) := Table.ofGainPrice 33 0 (three 10 12 11) (three 8 8 9)

theorem report_thresholds :
    scan reportTable masks (-1) = none ∧
    scan reportTable masks 8 = some ({1}, 21) ∧
    scan reportTable masks 16 = some ({0, 1}, 11) ∧
    scan reportTable masks 17 = some ({1, 2}, 10) ∧
    scan reportTable masks 25 = some ({0, 1, 2}, 0) := by decide +kernel

def tiedTable : Table (Fin 3) := Table.ofGainPrice 100 3 (fun _ ↦ 5) (fun _ ↦ 1)

/-- Reverse the enumeration only for the second switch. -/
def tiedReader (budget : ℚ) := scan tiedTable (if budget = 5 then masks.reverse else masks) budget

theorem tiedReader_serves : Serves tiedTable tiedReader := by
  intro budget
  have complete : ∀ t : Mask, t ∈ (if budget = 5 then masks.reverse else masks) := by
    split <;> simpa using all_masks
  exact scan_serves _ _ complete budget

theorem nonnested_ties :
    tiedReader 3 = some (∅, 100) ∧ tiedReader 4 = some ({0}, 95) ∧
    tiedReader 5 = some ({1, 2}, 90) ∧ tiedReader 6 = some ({0, 1, 2}, 85) := by decide +kernel

def boundaryTable : Table (Fin 3) := Table.ofGainPrice 4 0 (three 2 1 1) (three 3 1 2)

/-- At the same ceiling two optimal masks have different counts when strict separation fails. -/
theorem count_tie_boundary :
    scan boundaryTable masks 3 = some ({0}, 2) ∧
    scan boundaryTable masks.reverse 3 = some ({1, 2}, 2) := by decide +kernel

def line (name : String) (budget : ℚ) (answer : Option (Mask × ℚ)) : String :=
  let fields := match answer with
    | none => "infeasible"
    | some (s, f) => s!"{∑ i ∈ s, 2 ^ i.val} {f}"
  s!"{name} {budget} {fields}"

def lines : List String :=
  ([-1, 8, 16, 17, 25].map fun b ↦ line "report" b (scan reportTable masks b)) ++
  ([3, 4, 5, 6].map fun b ↦ line "tie" b (tiedReader b)) ++
  [line "boundary" 3 (scan boundaryTable masks 3), line "reversed" 3 (scan boundaryTable masks.reverse 3)]

def emit : IO Unit := lines.forM IO.println

end CalibrationInformation.ExactReplay
