module

public import WalshSigns.Prefix
public meta import WalshSigns.Prefix

/-! Exact rational fixtures for the same cached-tree constructor and bit-selection
routine used by `chooseShift`. All expected results are checked by the kernel. -/

@[expose] public section

namespace WalshSigns.Prefix.Replay

def row4 (a b c d : ℚ) (t : Bits 2) : ℚ :=
  if t 0 = 0 then (if t 1 = 0 then a else b) else (if t 1 = 0 then c else d)

def leftRow := row4 8 2 3 4
def rightRow := row4 7 2 4 3

def testCells := roots 2 [()] (fun _ => 1) (fun _ => leftRow) (fun _ => rightRow)

def bitList {k : ℕ} (s : Bits k) : List ℕ :=
  List.ofFn (fun j => if s j = 0 then 0 else 1)

def cube : List (Bits 2) :=
  [bitsCons 0 (bitsCons 0 0), bitsCons 0 (bitsCons 1 0),
   bitsCons 1 (bitsCons 0 0), bitsCons 1 (bitsCons 1 0)]

def directScore (s : Bits 2) : ℚ :=
  (cube.map (fun t => leftRow t * rightRow (t + s))).sum / 4

/-- The four direct correlations and the two prefix averages. Greedy chooses 11,
whose score is 33/2, while the smallest complete score belongs to 01. -/
theorem depthTwo :
    cube.map directScore = [21, 55 / 4, 67 / 4, 33 / 2] ∧
    [score (expand 0 testCells), score (expand 1 testCells)] = [139 / 8, 133 / 8] ∧
    bitList (run 2 testCells).shift = [1, 1] ∧ (run 2 testCells).pairsScored = 12 ∧
    (run 2 testCells).realOps = 44 := by
  decide +kernel

def twoRows (w₀ w₁ : ℚ) : List (Cell ℚ 1) :=
  roots 1 [false, true] (fun i => if i then w₁ else w₀)
    (fun _ t => if t 0 = 0 then 1 else 3)
    (fun i t => if (t 0 = 0) = (i = true) then 3 else 1)

theorem weightsAndTie :
    bitList (run 1 (twoRows 1 2)).shift = [0] ∧
    bitList (run 1 (twoRows 2 1)).shift = [1] ∧
    score (expand 0 (twoRows 1 1)) = 8 ∧ score (expand 1 (twoRows 1 1)) = 8 ∧
    bitList (run 1 (twoRows 1 1)).shift = [0] := by
  decide +kernel

theorem boundaries :
    bitList (run 0 (roots 0 [()] (fun _ => (2 : ℚ)) (fun _ _ => 3) (fun _ _ => 5))).shift = [] ∧
    (run 0 ([] : List (Cell ℚ 0))).pairsScored = 0 ∧
    bitList (run 2 ([] : List (Cell ℚ 2))).shift = [0, 0] := by
  decide

#eval (cube.map directScore, bitList (run 2 testCells).shift, (run 2 testCells).pairsScored)
#eval [bitList (run 1 (twoRows 1 2)).shift, bitList (run 1 (twoRows 2 1)).shift,
  bitList (run 1 (twoRows 1 1)).shift]

end WalshSigns.Prefix.Replay
