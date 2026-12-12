module

public import KVReads.Halfspace.Geometry
public import KVReads.Halfspace.Geometry.Example
meta import KVReads.Halfspace.Geometry
meta import KVReads.Halfspace.Geometry.Example
import all Lean.Shell

/-!
# Small exact geometry replay

Run with `lake env lean --run KVReads/Halfspace/Geometry/Replay.lean`.
The six-row answers and rejection case are those of Section 5. No
enumeration of the large theoretical sample is needed for these controls.
-/

public section

namespace KVReads.Halfspace.Geometry.Replay

open Finset Example

/-- Compare the three actions directly with signed multiplication in
one dimension. Every mixed row is resolved by its original inclusive dot. -/
private def grid (h : Header 1) : IO Unit := do
  for q in ([-2, -1, 0, 1, 2] : List ℤ) do
    for t in ([-1, 0, 1, 2] : List ℤ) do
      let points := support h (query (key q) t)
      let route := classify points
      let mut mixed := 0
      for i in List.finRange 6 do
        let direct := decide (t ≤ q * rows i 0)
        let answer ← match route (signature h (rows i)) with
          | .accept => pure true
          | .reject => pure false
          | .recurse => do
            mixed := mixed + 1
            pure (decide (t ≤ dot (key q) (rows i)))
        unless answer = direct do throw (IO.userError "incorrect signed threshold decision")
      unless 2 * mixed ≤ 6 do throw (IO.userError "too many mixed rows")
  IO.println "120 direct signed comparisons passed with the mixed-row budget."

private def masks : IO Unit := do
  let k := fun i : Fin 6 => (![7, rows i 0, -3] : Key 3)
  let q : Key 3 := ![2, 1, -1]
  let m := Mask.build k univ univ_nonempty
  unless decide (m.active = [1] ∧ m.common = ![7, 0, -3] ∧ m.adjust q 17 = 0) do
    throw (IO.userError "wrong varying coordinate or threshold shift")
  let first := Vector.ofFn (m.project (k 0))
  let last := Vector.ofFn (m.project (k 5))
  let h := publish [fromVector first, fromVector last]
  let points := support h (query (m.project q) (m.adjust q 17))
  let route := classify points
  let actions := List.ofFn fun i => route (signature h (m.project (k i)))
  unless decide (actions = [.reject, .reject, .recurse, .accept, .accept, .accept]) do
    throw (IO.userError "wrong masked decision")
  for i in List.finRange 6 do
    unless decide (dot q (k i) = 17 + rows i 0 ∧
        dot (m.project q) (m.project (k i)) = rows i 0) do
      throw (IO.userError "masked dot disagrees with direct sum")
  let fixed := Mask.build (fun _ : Fin 6 => (![5, -1, 3] : Key 3)) univ univ_nonempty
  unless decide (fixed.width = 0 ∧ fixed.adjust q 6 = 0 ∧ fixed.adjust q 7 = 1) do
    throw (IO.userError "constant-coordinate collapse")
  IO.println "Two common columns removed and a constant node collapsed to width zero."

def check : IO Unit := do
  Lean.Internal.setExitOnPanic true
  let h := publish sample
  unless decide (PairCheck rows univ h) do throw (IO.userError "endpoint sample rejected")
  if decide (PairCheck changed univ h) then throw (IO.userError "extra zero passed")
  let z := query (key 1) 0
  unless decide (z = ![(-1:ℚ)/2, 1] ∧ support h z = {![(-1:ℚ), 1], ![1, 1]}) do
    throw (IO.userError "wrong threshold coordinate or simplex")
  let p : Fin 2 → Point 1 := ![![-1, 1], ![1, 1]]
  let w := solveTall (augment p) (Matrix.vecCons 1 z)
  unless decide (List.ofFn w = [(3:ℚ)/4, 1/4]) do
    throw (IO.userError "wrong simplex coefficients")
  unless decide (planeSystems sample = 36 ∧ h.vertices.length = 5 ∧
      (cell h z).length = 3 ∧ querySystems h (key 1) 0 = 40 ∧
      (candidates (cell h z)).findIdx (simplexTest z) = 9) do
    throw (IO.userError "wrong intersection or ordered tuple enumeration")
  IO.println "36 intersections, 5 vertices, 3 in the cell, 10 of 40 candidates tested."
  let points := support h z
  let route := classify points
  let actions := List.ofFn fun i => route (signature h (rows i))
  unless decide (actions = [.reject, .reject, .recurse, .accept, .accept, .accept]) do
    throw (IO.userError "wrong child decision")
  let includeRow (i : Fin 6) : Bool := match route (signature h (rows i)) with
    | .accept => true
    | .reject => false
    | .recurse => decide (0 ≤ dot (key 1) (rows i))
  let count := (univ.filter fun i => includeRow i = true).card
  unless count = 4 do throw (IO.userError "lost inclusive equality")
  IO.println "Six rows passed, one mixed zero, four included. Extra zero rejected."
  let h' := publish [key (-1), key 1, key 0, key 0]
  unless decide (PairCheck changed univ h') do throw (IO.userError "repeated sample rejected")
  let k : Key 0 := Fin.elim0
  let h₀ := publish [k]
  let l := signature h₀ k
  unless decide (choose h₀ k 0 l = .accept ∧ choose h₀ k 1 l = .reject) do
    throw (IO.userError "dimension-zero decision")
  IO.println "Repeated samples and zero-dimensional thresholds passed."
  grid h
  masks

end KVReads.Halfspace.Geometry.Replay

def main : IO Unit := KVReads.Halfspace.Geometry.Replay.check
