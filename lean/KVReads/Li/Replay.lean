module

public import KVReads.Li.Reader.Access
meta import KVReads.Li.Reader.Access
import all Lean.Shell

/-! # End-to-end replay of the published query

Run this file with lake env lean --run. The separate reference.py scans
the complete tape. Send --emit output through reference.py --check to
compare the caps, winners, proposed IDs, fees, thresholds and FP32 words. -/

public section

namespace KVReads.Li.Replay

open Moments.Parity (FiniteBF16)
open Halfspace (lookup)

private def keys : Keys 2 3 := fun a j =>
  if a.2 = 2 ∨ j ≠ 0 then 0 else if a.1.val = a.2.val then -1 else 1

private def queries : Queries 3 := fun h j =>
  if j ≠ 0 then 0 else if h = 2 then -1 else 1

private def window : Window 2 3 := fun j => if j = 0 then {1} else ∅

private def payload (paid : Bool) : Values 2 3 := fun a j =>
  let pos := 3*a.1.val + a.2.val
  let paidID := if paid ∨ pos = 1 ∨ pos = 3 ∨ pos = 5 then pos else panic! "unlisted value"
  let v := ([-1, 3, 4, 2, 1, -2] : List ℤ)[paidID]!
  FiniteBF16.encodeSmall (if j.val % 2 = 0 then v else -v)

/-- Gap uniforms 1/16, 3/4 and 3/8. The second block uses local marks 7/8
and 3/8, shared by the repeated query and the opposite query. -/
private def bits (paid : Bool) : Streams 2 3 := fun j =>
  { gap := fun k b => if j = 0 then decide (b ≥ 4) else if k = 0 then decide (b = 0 ∨ b ≥ 2)
      else decide (b = 1 ∨ b ≥ 3)
    mark := fun i b =>
      if ¬paid ∧ (j = 0 ∨ i = 1) then panic! "mark of a skipped row"
      else if j = 0 then decide (b ≥ 2)
      else decide ((i = 0 ∧ b = 0) ∨ b = 1 ∨ b ≥ 3) }

/-- Keep the integer search fixed. Any source score on row 2, mark on
a skipped address, or payload outside the window and hits would abort. -/
private def checkSkipped (r : Receipt 2 3 3) (f : Policy 3) : IO Unit := do
  let s : Scores 2 3 3 := fun h a =>
    if a.1 = 0 ∧ a.2 = 2 then panic! "unused original key" else scores keys queries h a
  let some alt := afterSearch 0 r.plan.searches s window (payload false) f (bits false) 1
    | throw (IO.userError "no receipt in locality check")
  for j in List.finRange 2 do
    let a := lookup alt.samples j
    let b := lookup r.samples j
    unless a.proposals = b.proposals ∧ a.fee = b.fee do
      throw (IO.userError "changed proposals or charge")
  for h in List.finRange 3 do
    unless alt.ids h = r.ids h do throw (IO.userError "changed IDs")
    for j in List.finRange 128 do
      unless (alt.words h j).bits = (r.words h j).bits do throw (IO.userError "changed word")

private def verify (db : Cache 0 2 3) (paid emit : Bool) : IO Unit := do
  let thresholds : Fin 3 → ℚ := ![4, 2, 2]
  let mode := if paid then Policy.paid else Policy.supplied thresholds
  let some r := query db queries window (payload paid) mode (bits paid) 1
    | throw (IO.userError "expected a decisive first pass")
  unless paid do checkSkipped r mode
  let ids : Fin 3 → List ℕ := if paid then fun _ => [0,2,3,4,5] else ![[5],[3,5],[5]]
  let words : Fin 3 → ℕ := if paid then ![0x3f9ec6e2, 0x3f9ec6e2, 0x3f8bf1fa]
    else ![0xbf800000, 0x3f19999a, 0xbf060de1]
  let w := 4096 * (1034 + if paid then 0 else 3)
  for j in List.finRange 2 do
    let n := if paid then 3 else if j = 1 then 2 else 0
    let expected : List ℕ := if paid then [0,1,2] else if j = 1 then [0,2] else []
    for h in List.finRange 3 do
      let winner := if (h = 2) = (j = 0) then 0 else 1
      let ticket := lookup r.plan.searches j
      unless (ticket.row h).val = winner ∧ ticket.peak h = 1 do
        throw (IO.userError "wrong maximizer")
    let cap := if paid then (1:ℚ) else 67108865/134217728
    let a := lookup r.samples j
    unless caps r.plan.summary r.plan.grid 3 j = cap ∧ (a.proposals.sort.map Fin.val) = expected ∧
        a.fee = 8192 * (w+56)^10 * (1+3*n) do
      throw (IO.userError s!"cap, proposals or fee mismatch at block {j.val}")
    if emit then
      let winners := (List.finRange 3).map fun h => (lookup r.plan.searches j).row h |>.val
      IO.println s!"{paid}|block|{j.val}|{caps r.plan.summary r.plan.grid 3 j}|{winners}|{a.proposals.sort.map Fin.val}|{a.fee}"
  for h in List.finRange 3 do
    let τ := if paid then 67108865/26388279066624 else thresholds h
    let actual := ((r.ids h).image fun a => 3*a.1.val + a.2.val).sort
    unless r.plan.threshold h = τ ∧ actual = ids h do
      throw (IO.userError s!"wrong threshold or original IDs at test {h.val}")
    for j in List.finRange 128 do
      let expected := if j.val % 2 = 0 then words h else (words h) ^^^ 0x80000000
      unless (r.words h j).bits.toNat = expected do
        throw (IO.userError s!"wrong FP32 bits at test {h.val}, coordinate {j.val}")
    if emit then
      let vector := (List.finRange 128).map fun j => (r.words h j).bits.toNat
      IO.println s!"{paid}|test|{h.val}|{r.plan.threshold h}|{actual}|{vector}"
    else
      IO.println s!"paid={paid}, test {h.val}, threshold {τ}, IDs {actual}, 128 words matched"

def check (emit : Bool) : IO Unit := do
  Lean.Internal.setExitOnPanic true
  let db := publish 0 keys (fun _ => Halfspace.Tree.zeroTapes 3)
  verify db true emit
  verify db false emit

end KVReads.Li.Replay

def main (args : List String) : IO Unit := KVReads.Li.Replay.check (args.contains "--emit")
