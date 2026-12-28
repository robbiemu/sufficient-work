import LossGate
import Lean.Data.Json

open Lean LossGate LossGate.Radius

/- Evaluate the same local predicates used by the theorem. -/
private def andDec {p q : Prop} (hp : Decidable p) (hq : Decidable q) : Decidable (p ∧ q) :=
  @instDecidableAnd p q hp hq

private def decTree {α β : Type} (f : α → β) {p : α → Prop} {q : β → β → β → Prop}
    (leaf : DecidablePred p) (node : ∀ a b c, Decidable (q a b c)) :
    (t : Tree α β) → Decidable (t.Local f p q)
  | .leaf e => leaf e
  | .add l r z => andDec (decTree f leaf node l)
      (andDec (decTree f leaf node r) (node (l.value f) (r.value f) z))

private def decDot (w x : Nat) (t : Dot) : Decidable (DotOK w x t) :=
  decTree Factors.term (fun p => andDec (Nat.decLe p.weight.natAbs w) (Nat.decLe p.activation.natAbs x))
    (fun _ _ _ => Nat.decLe _ _) t

private def decEntry (w x k : Nat) (e : Entry) : Decidable (e.Local w x k) :=
  andDec (Nat.decEq _ _) (andDec (decDot w x e.dot) (andDec (Nat.decLe _ _) (Nat.decLe _ _)))

private def decTrace (w x k : Nat) (t : Reduction) : Decidable (Checked w x k t) :=
  decTree Entry.roundedSquare (decEntry w x k) (fun _ _ _ => Nat.decLe _ _) t

/-- Add exact zero subtrees to a given block. Each level doubles its leaf count. -/
private def repeatZero {α β : Type} [Zero β] (z : Tree α β) : Nat → Tree α β
  | 0 => z
  | n+1 =>
    let block := repeatZero z n
    .add block block 0

private def pad {α β : Type} [Zero β] (f : α → β) (z t : Tree α β) : Nat → Tree α β
  | 0 => t
  | n+1 =>
    let prev := pad f z t n
    .add prev (repeatZero z n) (prev.value f)

private def term (w : Int) (x : Int := 1) : Dot := .leaf ⟨w,x⟩
private def emptyTerm := term 0 0
private def zeroDot : Dot := repeatZero emptyTerm 4
private def zeroEntry : Entry := ⟨zeroDot, 0, 1, 1, 0, 0⟩
private def zeroLeaf : Reduction := .leaf zeroEntry

private def paddedCell (e : Entry) : Reduction := pad Entry.roundedSquare zeroLeaf (.leaf e) 11

/-- (2^53 + 1) rounds to 2^53; cancellation against -2^53 leaves zero. -/
private def cancelDot : Dot :=
  let mid : Dot := .add (term (2^53)) (term 1) (2^53)
  let neg : Dot := .add (term (-(2^53))) emptyTerm (-(2^53))
  pad Factors.term (repeatZero emptyTerm 2) (.add mid neg 0) 2

/-- One square and the final addition each round down by one loss tick. -/
private def squareSum : Reduction :=
  let r := 2^27 + 1
  let t : Dot := pad Factors.term (repeatZero emptyTerm 1) (.add (term (2^27)) (term 1) r) 3
  let sq := 2^54 + 2^28
  let a : Entry := ⟨t, 0, 1, 1, r, sq⟩
  let b : Entry := ⟨pad Factors.term emptyTerm (term 1) 4, 0, 1, 1, 1, 1⟩
  pad Entry.roundedSquare (repeatZero zeroLeaf 1) (.add (.leaf a) (.leaf b) sq) 10

private def cancelCell := paddedCell ⟨cancelDot, 0, 1, 1, 0, 0⟩

private structure Formula where
  name : String
  w : Nat
  x : Nat
  k : Nat
  T : Nat

private def emit (out : IO.FS.Handle) (f : Formula) (truth : Option Nat := none) : IO Unit := do
  let d := dotRadius f.w f.x f.k
  let a := ceilShift f.T 39
  let E := lossRadius f.T d
  let row := Json.mkObj [("name", toJson f.name), ("w", toJson f.w), ("x", toJson f.x),
    ("k", toJson f.k), ("T", toJson f.T), ("delta", toJson d), ("a", toJson a),
    ("E", toJson E), ("truth", toJson truth)]
  out.putStrLn row.compress

private def checkTrace (out : IO.FS.Handle) (name : String) (w x : Nat) (t : Reduction)
    (actual estimated : Nat) : IO Unit := do
  unless t.count == 2048 && @decide _ (decTrace w x 16 t) do
    throw (IO.userError s!"{name}: invalid 64-by-32 trace")
  let cell := CellInput.ordinary w x 16 t
  unless cell.actual == actual && cell.report.1 == estimated && gap actual estimated ≤ cell.report.2 do
    throw (IO.userError s!"{name}: true loss, center, or enclosure disagrees")
  emit out ⟨name,w,x,16,estimated⟩ (some cell.actual)

private def checkGates : IO Unit := do
  let c := CellInput.ordinary (2^53) 1 16 cancelCell
  let s : Sources := fun _ which => (.exact 0, if which then .exact 0 else c)
  let cells := reported s
  let priced := Priced.priceRows cells
  for (budget, optimistic, paid) in [(0, Reply.abstain, Reply.abstain),
      (c.report.2, .winner 0 none, .winner 0 (some 0))] do
    let tilewise := run false (maskRows cells) 1 budget 4096
    let global := Global.run cells 1 budget 20 20
    let quoted := Priced.priceGate budget (Priced.pricePlan priced 1 20 20)
    unless tilewise == optimistic && global == optimistic && quoted == paid do
      throw (IO.userError s!"cancellation: incorrect tilewise, global, or priced reply at {budget}")
  let exact := Priced.withFallback priced (trueTable s) 1 0 20 20
  unless exact == .winner 1 (some 0) do throw (IO.userError "cancellation: incorrect exact fallback")

private def checkBadTrace : IO Unit := do
  -- A nonzero result for adding two zero products violates local rounding.
  let badDot := pad Factors.term (repeatZero emptyTerm 1) (.add emptyTerm emptyTerm 2) 3
  let t := paddedCell ⟨badDot, 0, 1, 1, 2, 4⟩
  let c := CellInput.ordinary 0 0 16 t
  unless !(@decide _ (decTrace 0 0 16 t)) && c.actual == 0 && c.report == (4,1) do
    throw (IO.userError "malformed addition must fail the local hypothesis")

def main (args : List String) : IO Unit := do
  let [path] := args | throw (IO.userError "expected an output path")
  let out ← IO.FS.Handle.mk path .write
  let unitDot := pad Factors.term emptyTerm (term 1) 4
  checkTrace out "all zero" 0 0 (paddedCell zeroEntry) 0 0
  checkTrace out "cancellation" (2^53) 1 cancelCell 1 0
  checkTrace out "perfect square root" 1 1 (paddedCell ⟨unitDot,0,1,1,1,1⟩) 1 1
  checkTrace out "rounded decoded residual" 1 1
    (paddedCell ⟨unitDot,1,1,1,-(2^218),2^436⟩) ((2^218-1)^2) (2^436)
  checkTrace out "rounded square and addition" (2^27) 1 squareSum ((2^27+1)^2+1) (2^54+2^28)
  for f in ([⟨"below shift", 2^44 - 2^36, 1, 16, 2^39-1⟩,
             ⟨"on shift", 2^44, 1, 16, 2^39⟩,
             ⟨"above shift", 2^44 + 2^37, 1, 16, 2^39+1⟩,
             ⟨"maximum width", 255*2^253, 255*2^253, 18944, 2^1000⟩] : List Formula) do
    emit out f
  checkGates
  checkBadTrace
  IO.println "Radius: 5 full-size traces, 4 formula boundaries, 7 decision replies, 1 rejected trace"
