module

public import KVReads.Halfspace.Geometry.Example
public import KVReads.Halfspace.History
public import KVReads.Halfspace.Transfers
meta import KVReads.Halfspace.Geometry.Example
meta import KVReads.Halfspace.History
meta import KVReads.Halfspace.Transfers
import all Lean.Shell

/-!
# Full writer-to-word fixture stream

Run from `lean/` with
`lake env lean --run KVReads/Halfspace/Replay.lean | python3 KVReads/Halfspace/reference.py`.
The checker computes direct dots and row weights independently. List
records use JSON-compatible decimal integers, including the large cutoffs.
-/

public section

namespace KVReads.Halfspace.Replay

open Moments.Parity (FiniteBF16)

set_option exponentiation.threshold 710

private def zero : FiniteBF16 := ⟨false, 0, 0⟩
private def tiny (neg : Bool) : FiniteBF16 := ⟨neg, 0, 1⟩
private def largest (neg : Bool) : FiniteBF16 := ⟨neg, 254, 127⟩

private def report {n H : ℕ} {K V : Fin n → Fin 128 → ℤ} (tag : String)
    (x : History K V n) (b : Fin H → ℕ) (out : Vector (Receipt 128) H) : IO Unit := do
  let c := x.blocks.paid
  for h in List.finRange H do
    let r := lookup out h
    IO.println s!"{tag} {h.val} {r.search.peak}"
    IO.println [n, x.bits, c.builds, c.rows, c.pages, c.entries, c.sourceReads]
    IO.println [b h, r.search.tally.calls, r.bins.tally.calls, r.bins.seen, r.total,
      r.tally.visits, r.tally.inspections, r.bins.coefficientWork, r.roundWork, r.localWork n (b h)]
    IO.println r.tally.cuts
    IO.println (r.bins.occupied.reverse.map (fun z => [z.bin, z.rows, z.coeff]))
    IO.println (List.ofFn r.numerator)
    IO.println (List.ofFn fun j => (r.words j).bits.toNat)

private def native {n H : ℕ} (tag : String) (k v : Fin n → Fin 128 → FiniteBF16)
    (q : Fin H → Fin 128 → FiniteBF16) : IO Unit := do
  let x := construct (rows k) (rows v) le_rfl (Tree.zeroTapes n)
  let out := nativeAttention x.publish q
  if tag = "mid" then
    -- One header. Every repeated probe pays for two slots and one leaf.
    let lines := Transfer.lines x.publish (fun h => toUnits (q h)) out
    unless lines = 4098 + 531 * 3 * 4097 do
      throw (IO.userError "wrong aligned charge for repeated lookups")
  report tag x (fun _ => 529) out

/-- The six-row example after a carry. The other 127 coordinates include
a nonzero constant, which must be removed with its threshold shift. -/
private def six : IO Unit := do
  let k (i : Fin 6) (j : Fin 128) := FiniteBF16.encodeSmall
    (if j = 0 then (if i.val < 2 then -1 else if i.val = 2 then 0 else 1)
     else if j = 1 then 1 else 0)
  let v (i : Fin 6) (j : Fin 128) :=
    if j = 0 then FiniteBF16.encodeSmall ((i.val:ℤ)-3)
    else if j = 1 then tiny (decide (i.val % 2 = 1))
    else if j = 2 then largest (decide (i.val < 3))
    else zero
  let q (h : Fin 3) (j : Fin 128) :=
    if j = 0 ∧ h.val < 2 then (⟨decide (h.val = 1), 124, 0⟩ : FiniteBF16)
    else if j = 1 then FiniteBF16.encodeSmall (-1) else zero
  native "six" k v q

/-- The first two coordinates land exactly halfway between adjacent
normal FP32 values, once with the lower rank even and once odd. -/
private def midpoint : IO Unit := do
  let v (i : Fin 2) (j : Fin 128) :=
    if j.val < 3 then
      let neg := decide (j.val = 2)
      if i = 0 then (⟨neg, 127, 0⟩ : FiniteBF16)
      else if j = 0 then ⟨neg, 103, 0⟩ else ⟨neg, 104, 64⟩
    else if j = 3 then largest (decide (i = 1))
    else if j = 4 then largest false
    else if j = 5 then largest true
    else zero
  native "mid" (fun _ _ => zero) v (H := 1) (fun _ _ => zero)

/-- Keys and queries beyond BF16. Exactly one row is at the omitted
edge. Only that row has nonzero value, so the retained energy vanishes. -/
private def wide : IO Unit := do
  let k (i : Fin 7) (j : Fin 128) : ℤ :=
    if j = 0 then 2^701 + 13
    else if j = 1 ∧ 4 ≤ i.val then
      -(edge (binCount (precision 7)) : ℤ) + (if i.val < 6 then 1 else 0)
    else 0
  let v (i : Fin 7) (j : Fin 128) := if i.val = 6 ∧ j = 0 then tiny false else zero
  let q (_ : Fin 1) (j : Fin 128) : ℤ :=
    if j = 0 then -(2^653)-17 else if j = 1 then 1 else 0
  let x := construct k (rows v) le_rfl (Tree.zeroTapes 7)
  report "wide" x (searchBits x.publish q) (attention x.publish q)

/-- In a single block the middle row is reached recursively. In a
chronological forest the same six rows occupy separate blocks. Bit j of
the sum records inclusion of original row j, including the zero at j=2. -/
private def mixed : IO Unit := do
  let k := Geometry.Example.rows
  let v (i : Fin 6) (_ : Fin 1) : ℤ := 2^i.val
  let q := Geometry.Example.key 1
  let r := run (Tree.index k v (by decide) (by decide)) q 0
  let h := construct k v (by decide) (Tree.zeroTapes 6)
  let f := h.publish.forest
  let s := f.read q 0
  -- Five visits, three inspected entries, one geometric header and three labels.
  unless Transfer.traversed f.backingWidth q 0 f = 1024 * (8*4098 + 4) do
    throw (IO.userError "wrong charge for mixed and aggregate pages")
  unless r.count = 4 ∧ r.sum 0 = 60 ∧ r.visits = 2 ∧ r.inspections = 3 ∧
      s.count = 4 ∧ s.sum 0 = 60 ∧ s.visits = 5 ∧ s.inspections = 3 do
    throw (IO.userError "wrong mixed row, aggregate or traversal")

/-- A second coordinate becomes constant only after the first split.
The two central rows share a root label. Reprojecting the original
query in the child separates the tie at 14 from the row scoring 13. -/
private def nestedMasks : IO Unit := do
  let k (i : Fin 32) : Fin 4 → ℤ :=
    if i.val < 15 then ![5,-10,0,-4] else if i.val = 15 then ![5,3,6,-4]
    else if i.val = 16 then ![5,4,6,-4] else ![5,10,10,-4]
  let v (i : Fin 32) : Fin 4 → ℤ := ![2^i.val,-(i.val:ℤ),1,4*(i.val:ℤ)-30]
  let tapes : Tree.Tapes 32 := fun _ _ _ _ _ _ _ _ => panic! "unexpected draw"
  let h := construct k v (by decide) tapes
  let r := h.publish.forest.read ![2,1,2,3] 14
  unless h.blocks.paid.builds = 63 ∧ h.blocks.paid.rows = 192 ∧
      r.visits = 8 ∧ r.inspections = 5 ∧ r.count = 16 ∧
      List.ofFn r.sum = [0xffff0000, -376, 16, 1024] do
    throw (IO.userError "lost an inclusive hit after a second coordinate mask")

/-- An older narrow block shares the directory with a new 10,001-bit
singleton. Only three rows have arrived. Access to spare capacity or a
random word in this constant-block example is an error. -/
private def lateKey : IO Unit := do
  let big := Int.ofNat (Nat.shiftLeft 1 10000)
  let k (i : Fin 7) (_ : Fin 1) : ℤ :=
    if i.val < 2 then 1 else if i.val = 2 then big else panic! "future key"
  let v (i : Fin 7) (_ : Fin 1) : ℤ :=
    if i.val < 3 then 2^i.val else panic! "future value"
  let tapes : Tree.Tapes 7 := fun _ _ _ _ _ _ _ _ => panic! "unexpected draw"
  let make := Tree.builder k v (by decide) Tree.rates (geometryFees 1) tapes
  let a := History.grow make 2 (by decide)
  let b := History.append make a (by decide)
  let f := b.blocks.state
  let hit := f.read (fun _ => 1) big
  let miss := f.read (fun _ => 1) (big+1)
  -- Even a small threshold shares the two roots' address width.
  unless Transfer.traversed f.backingWidth (fun _ => 1) 1 f = 1024 * (4 * 14096) do
    throw (IO.userError "wrong transfer width across adjacent roots")
  unless a.bits = 1 ∧ b.bits = 10001 ∧ f.backingWidth = 10000 ∧
      hit.count = 1 ∧ hit.sum 0 = 4 ∧ miss.count = 0 ∧ miss.sum 0 = 0 do
    throw (IO.userError "wrong prefix width or late-key answer")

def check : IO Unit := do
  Lean.Internal.setExitOnPanic true
  mixed
  nestedMasks
  lateKey
  six
  midpoint
  wide
  native "zero" (n := 1) (H := 1) (fun _ _ => largest false) (fun _ _ => ⟨true, 0, 0⟩)
    (fun _ _ => largest true)
  native "tiny" (n := 2048) (H := 1) (fun _ _ => zero)
    (fun i j => if i.val = 0 ∧ j = 0 then tiny false else zero) (fun _ _ => zero)
  let z : Fin 6 → ℤ := ![1,-1,3,-3,5,-5]
  IO.println (List.ofFn fun j => (emitSums (2^17) z j).bits.toNat)

end KVReads.Halfspace.Replay

def main : IO Unit := KVReads.Halfspace.Replay.check
