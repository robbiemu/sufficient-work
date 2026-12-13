module

public import KVReads.Li.Cost.Oracle
meta import KVReads.Li.Cost.Oracle
import all Lean.Shell

/-!
# Two exact local ledgers

From `lean/`, run `lake env lean --run KVReads/Li/Cost/Oracle/Replay.lean`.
One original zero row and two zero queries give both weights exactly one.
The expected costs below use the expanded packet, zero-deficit and retry
formulas, independently of the metered and receipt functions.
-/

public section

namespace KVReads.Li.Cost.Oracle.Replay

/-- With one block, row and local address bit, two tests and zero source
bits, the operand count is 1029 plus the supplied threshold width. -/
private def widthAt (retry : Bool) (r : ℕ) :=
  let e := if retry then 2 else 3
  4096 * (1029 + e) + 12 + 2 + 29 + r

private def expectedTests (retry : Bool) (r : ℕ) :=
  if !retry then 0 else
    let w := widthAt retry r
    let packet := 1024 * (w+4096) + 256 * 129^2 * 128 * (2*(w+4096))^3
    -- p = 25, l = 10+r and both k = 1. Each zero deficit uses only setup.
    let d := 10 + r + 2*25 + 1 + 1
    2 * (8 * packet + 16 * (3*d + 24)^2)

private def verify (retry : Bool) : IO Unit := do
  let K : Keys 1 1 := fun _ _ => 0
  let Q : Queries 2 := fun _ _ => 0
  let s := scores K Q
  let v : Summary 1 2 := summarize 1 (fun _ _ => 0)
  let f : Policy 2 := .supplied (if retry then ![1,2] else ![2,4])
  let g := freeze 1 v f
  let c := Grid.cap v g (Halfspace.precision 1) 0
  let t := tariffBits 1 1 2 0 f.bits
  let box := Grid.boxesAt s v g 0 c
  -- Gap seed 1 or 1/4. The mark 1/2 + 1/1024 has first prefix 512/1024.
  -- Bit eleven moves the lower endpoint strictly above the second cutoff.
  let x : Marks.Bits 1 := ⟨fun _ k => retry || decide (2 ≤ k), fun _ k => decide (k = 0 ∨ 10 ≤ k)⟩
  let ids : List (Fin 1) := if retry then [0] else []
  let fuel := if retry then 2 else 1
  let expectedCap : ℚ := if retry then 1 else 16777217 / 33554432
  unless c = expectedCap do throw (IO.userError s!"unexpected cap {c}")
  if retry && (Marks.run c t degree box x 1).isSome then
    throw (IO.userError "first mark prefix was ambiguous")
  let some a := Marks.run c t degree box x fuel
    | throw (IO.userError "decisive pass gave no receipt")
  unless a.proposals.sort = ids && (a.ids 0).sort = ids && (a.ids 1).sort = [] do
    throw (IO.userError "original IDs disagree with the direct tape")
  let mut expected := 0
  for r in [:fuel] do
    let charged := tested s v g t 0 x r
    unless rows c x r = ids && charged = expectedTests retry r do
      throw (IO.userError s!"incorrect test fee {charged} on pass {r}")
    let paid := meteredWork s v g t 0 x r
    let reserved := Marks.reachedWork c 2 t degree x r
    let w := widthAt retry r
    unless paid + ids.length * 2 * w^10 = reserved + charged do
      throw (IO.userError s!"incorrect substitution on pass {r}")
    expected := expected + 2048 * 3 * w^10 * (1 + ids.length)
  let meter := Marks.tally c box x (fun r _ => meteredWork s v g t 0 x r) 0 fuel
  let bound := Marks.tally c box x (fun r _ => Marks.reachedWork c 2 t degree x r) 0 fuel
  unless meter ≤ bound && bound ≤ a.fee && a.fee = expected do
    throw (IO.userError "incorrect cumulative debit")
  IO.println s!"cap {c}, passes {fuel}, delivered {ids}, first test sum {tested s v g t 0 x 0}"

def check : IO Unit := do
  Lean.Internal.setExitOnPanic true
  verify true
  verify false

end KVReads.Li.Cost.Oracle.Replay

def main : IO Unit := KVReads.Li.Cost.Oracle.Replay.check
