module

import WalshSigns.Scan.Blocks
import WalshSigns.Scan.Normalize
import WalshSigns.Scan.Outer.Clip
import Mathlib.Tactic.NormNum
import Mathlib.Algebra.BigOperators.Fin

/-! Small proof checks for the exact-real steps, separate from the executable replay. -/

noncomputable section

namespace WalshSigns.Scan.Replay

example : unitRow (0 : Fin 3 → ℝ) = 0 := by
  simp [unitRow, length, CappedEnergy.energy]

example : Outer.clip 2 = 0 ∧ Outer.clip (-2) = 0 := by
  norm_num [Outer.clip]

-- At height zero the two final requests remain, even though there is no merge.
example : (Blocks.run 1 (q := 2) (fun _ _ _ => 0)
    (fun _ (_ : Unit) => 0 : Blocks.Query Unit 0) (fun _ => 1)).calls.length = 2 := by
  rw [Blocks.run_calls]
  rfl

-- Equal energies keep the proposed relative signs, including a negative one.
example : Blocks.reversal (fun _ (_ : Unit) => 0) (Blocks.leaves 1)
    (fun _ => 1) (-1) = -1 := by
  simp [Blocks.reversal]

open Rough

-- With no row terms the grid penalty ties at zero but prefers moving out at -1/2.
private def gridState (y : ℝ) : State Empty Unit := ⟨fun _ => y, 0, 0, 1⟩

private def firstBin (y : ℝ) :=
  decideBin (score 4 (fun _ => (0 : Fin 2)) (gridState y) 0) 0 0 0

example : firstBin 0 = 1 ∧ firstBin (-1/2) = -1 := by
  norm_num [firstBin, score, gridState, decideBin, gapScore, Grid.move, Grid.live, decay]

-- Both columns collide in bin zero. The frozen column with coefficient 7 drops out.
example : variance (answers (direct (fun (_ : Unit) (j : Bool) => if j then 7 else -2))
    (request (fun _ => (0 : Fin 2)) (fun j => if j then 1 else 0)) ()) = 1 := by
  norm_num [variance, Fin.sum_univ_two, answers_apply, direct, request, Finset.sum_filter,
    Fintype.sum_bool, Grid.live]

end WalshSigns.Scan.Replay
