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

/-- All shifted keys in block zero fall far below the winner in block one. -/
private def shifted : Keys 2 3 := fun a j =>
  if j = 0 then keys a j else if a.1 = 0 then -1 else 1

/-- Independent, explicit addresses and words for each fixture. -/
private structure Case (H : ℕ) where
  name : String
  q : Queries H
  window : Window 2 3
  policy : Policy H
  threshold : Fin H → ℚ
  winners : Fin 2 → Fin H → ℕ
  peak : Fin 2 → ℚ
  cap : Fin 2 → ℚ
  proposals : Fin 2 → List ℕ
  ids : Fin H → List ℕ
  words : Fin H → ℕ
  values : List ℕ
  scores : List ℕ

private def original (paid : Bool) : Case 3 where
  name := if paid then "paid" else "supplied"
  q := queries
  window := window
  policy := if paid then .paid else .supplied ![4, 2, 2]
  threshold := if paid then fun _ => 67108865/26388279066624 else ![4, 2, 2]
  winners := fun j h => if (h = 2) = (j = 0) then 0 else 1
  peak := fun _ => 1
  cap := fun _ => if paid then 1 else 67108865/134217728
  proposals := if paid then fun _ => [0,1,2] else ![[],[0,2]]
  ids := if paid then fun _ => [0,2,3,4,5] else ![[5],[3,5],[5]]
  words := if paid then ![0x3f9ec6e2, 0x3f9ec6e2, 0x3f8bf1fa]
    else ![0xbf800000, 0x3f19999a, 0xbf060de1]
  values := if paid then List.range 6 else [1,3,5]
  scores := if paid then List.range 6 else [0,1,3,4,5]

private def separated : Case 1 where
  name := "shifted"
  q := fun _ _ => 1
  window := fun _ => ∅
  policy := .paid
  threshold := fun _ => 33554433/8796093022208
  winners := fun j _ => if j = 0 then 1 else 0
  peak := ![-126, 128]
  cap := ![1/256, 1]
  proposals := ![[],[0,1,2]]
  ids := fun _ => [3,4,5]
  words := fun _ => 0x3ebb48d7
  values := [3,4,5]
  scores := [1,3,4,5]

variable {H : ℕ}

private def row (a : Address 2 3) := 3*a.1.val + a.2.val

private def payload (c : Case H) : Values 2 3 := fun a j =>
  let pos := if row a ∈ c.values then row a else panic! "unlisted value"
  let v := ([-1, 3, 4, 2, 1, -2] : List ℤ)[pos]!
  FiniteBF16.encodeSmall (if j.val % 2 = 0 then v else -v)

/-- Gap uniforms 1/16, 3/4 and 3/8. The second block uses local marks
7/8, 3/8 and 3/8. No unproposed address may request a local mark. -/
private def bits (c : Case H) : Streams 2 3 := fun j =>
  { gap := fun k b => if j = 0 then decide (b ≥ 4) else if k = 0 then decide (b = 0 ∨ b ≥ 2)
      else decide (b = 1 ∨ b ≥ 3)
    mark := fun i b =>
      if i.val ∉ c.proposals j then panic! "mark of a skipped row"
      else if j = 0 then decide (b ≥ 2)
      else decide ((i = 0 ∧ b = 0) ∨ b = 1 ∨ b ≥ 3) }

/-- Keep the integer search fixed. Any original score outside the stated
set would abort, including both skipped keys on the shifted paid run. -/
private def checkSkipped (b : ℕ) (K : Keys 2 3) (r : Receipt 2 3 H) (c : Case H) : IO Unit := do
  let s : Scores 2 3 H := fun h a =>
    if row a ∈ c.scores then scores K c.q h a else panic! "unused original key"
  let some alt := afterSearch b r.plan.searches s c.window (payload c) c.policy (bits c) 1
    | throw (IO.userError "no receipt in locality check")
  for j in List.finRange 2 do
    let a := lookup alt.samples j
    let t := lookup r.samples j
    unless a.proposals = t.proposals ∧ a.fee = t.fee do
      throw (IO.userError "changed proposals or charge")
  for h in List.finRange H do
    unless alt.ids h = r.ids h do throw (IO.userError "changed IDs")
    for j in List.finRange 128 do
      unless (alt.words h j).bits = (r.words h j).bits do throw (IO.userError "changed word")

private def verify {b : ℕ} (db : Cache b 2 3) (c : Case H) (emit : Bool) : IO Unit := do
  let some r := query db c.q c.window (payload c) c.policy (bits c) 1
    | throw (IO.userError "expected a decisive first pass")
  if c.scores.length < 6 then checkSkipped b (source db) r c
  let w := 4096 * (b + 1031 + H + if c.name = "supplied" then 3 else 0)
  for j in List.finRange 2 do
    let ticket := lookup r.plan.searches j
    for h in List.finRange H do
      unless (ticket.row h).val = c.winners j h ∧ ticket.peak h = c.peak j do
        throw (IO.userError "wrong maximizer")
    let a := lookup r.samples j
    let cap := caps r.plan.summary r.plan.grid 3 j
    let fee := 2048 * (H+1) * (w+53+H)^10 * (1+3*(c.proposals j).length)
    unless cap = c.cap j ∧ a.proposals.sort.map Fin.val = c.proposals j ∧ a.fee = fee do
      throw (IO.userError s!"cap, proposals or fee mismatch at block {j.val}")
    if emit then
      let winners := (List.finRange H).map fun h => (ticket.row h).val
      IO.println s!"{c.name}|block|{j.val}|{cap}|{winners}|{a.proposals.sort.map Fin.val}|{a.fee}"
  for h in List.finRange H do
    let actual := ((r.ids h).image row).sort
    let τ := r.plan.threshold h
    unless τ = c.threshold h ∧ actual = c.ids h do
      throw (IO.userError s!"wrong threshold or original IDs at test {h.val}")
    for j in List.finRange 128 do
      let expected := if j.val % 2 = 0 then c.words h else (c.words h) ^^^ 0x80000000
      unless (r.words h j).bits.toNat = expected do
        throw (IO.userError s!"wrong FP32 bits at test {h.val}, coordinate {j.val}")
    if emit then
      let vector := (List.finRange 128).map fun j => (r.words h j).bits.toNat
      IO.println s!"{c.name}|test|{h.val}|{τ}|{actual}|{vector}"
    else
      IO.println s!"{c.name}, test {h.val}, threshold {τ}, IDs {actual}, 128 words matched"

def check (emit : Bool) : IO Unit := do
  Lean.Internal.setExitOnPanic true
  let writer := fun _ : Fin 2 => Halfspace.Tree.zeroTapes 3
  let db := publish 0 keys writer
  verify db (original true) emit
  verify db (original false) emit
  verify (publish 0 shifted writer) separated emit

end KVReads.Li.Replay

def main (args : List String) : IO Unit := KVReads.Li.Replay.check (args.contains "--emit")
