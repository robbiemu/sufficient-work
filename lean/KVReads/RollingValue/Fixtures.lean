module

public import KVReads.RollingValue.Cache
public import KVReads.RollingValue.Rolling
import Mathlib.Tactic.NormNum

/-! Small exact replays of the manuscript's append partition and shared gate. -/

@[expose] public section

namespace KVReads.RollingValue

namespace Fixtures

def beforeSeal : Cache ℕ := Cache.empty.appendRows 4 2 (List.range 5)
def afterSeal : Cache ℕ := beforeSeal.appendRow 4 2 5
def afterThreeSeals : Cache ℕ := Cache.empty.appendRows 4 2 (List.range 14)

theorem threeSeals :
    beforeSeal.sealed = [] ∧ afterSeal.sealed = [[0, 1, 2, 3]] ∧
      afterThreeSeals.sealed = [[0, 1, 2, 3], [4, 5, 6, 7], [8, 9, 10, 11]] ∧
      afterThreeSeals.tail = [12, 13] ∧ afterThreeSeals.rows = List.range 14 := by
  decide

def scalarCap (left right : ℚ) : ℚ := |left - right| / 8

def firstHead (_ : Fin 1) : ℚ := scalarCap (3 / 4) (1 / 4)
def sharingHeads (i : Fin 2) : ℚ :=
  if i = 0 then scalarCap (3 / 4) (1 / 4) else scalarCap (31 / 32) (1 / 32)

def gateBills : List ℕ :=
  [(sharedMode 16 firstHead (fun _ ↦ 49 / 1000)).refinementRead 16,
    (sharedMode 16 firstHead (fun _ ↦ 98 / 1000)).refinementRead 16,
    (sharedMode 16 sharingHeads (fun _ ↦ 98 / 1000)).refinementRead 16,
    (sharedMode 16 firstHead firstHead).refinementRead 16,
    (sharedMode 0 firstHead firstHead).refinementRead 0]

/-- The suffix makes the first coarse read feasible. The second head forces a
single shared refinement. Equality passes, and an empty refinement costs zero. -/
theorem sharedGate : gateBills = [16, 0, 16, 0, 0] := by
  have localFails : ¬ ∀ head : Fin 1, firstHead head ≤ 49 / 1000 := by
    intro test
    have first := test 0
    norm_num [firstHead, scalarCap] at first
  have rollingPasses : ∀ head : Fin 1, firstHead head ≤ 98 / 1000 := by
    intro head
    norm_num [firstHead, scalarCap]
  have groupFails : ¬ ∀ head : Fin 2, sharingHeads head ≤ 98 / 1000 := by
    intro test
    have second := test 1
    norm_num [sharingHeads, scalarCap] at second
  simp [gateBills, sharedMode, localFails, rollingPasses, groupFails, TileMode.refinementRead]

def denseScalar : ℚ := (1 + (3 / 4 - 1 / 4)) / 2
def mixedScalar : ℚ := (1 + (7 / 8) * (3 / 4 - 1 / 4)) / 2

theorem scalarOutput :
    denseScalar = 3 / 4 ∧ mixedScalar = 23 / 32 ∧ denseScalar - mixedScalar = 1 / 32 := by
  norm_num [denseScalar, mixedScalar]

end Fixtures
end KVReads.RollingValue
