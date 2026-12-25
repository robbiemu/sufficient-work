import DecisionCertificates
open DecisionCertificates.Prefix
open DecisionCertificates.Prefix.Squared

private def unpackRat (s : String) : Rat :=
  match s.splitOn "/" with
  | [a,b] => (a.toInt! : Rat) / (b.toInt! : Rat)
  | [a] => a.toInt!
  | _ => panic! "bad rational"

private def unpackRow (s : String) : List Rat :=
  if s == "_" then [] else (s.splitOn ",").map unpackRat

private def unpackCodes (s : String) : List Int :=
  if s == "_" then [] else (s.splitOn ",").map fun x => x.toInt!

private def matrix (s : String) : List (List Rat) :=
  (s.splitOn ";").map unpackRow

open DecisionCertificates.Prefix.Coefficients

-- Verification is a sufficient test for this particular witness.
open Fixture in
#guard (packet 16 5).verify activations (fun _ => ⟨fun _ => 75, 76, 1⟩)

private def checkRow (line : String) : IO Unit := do
  let [cols,b,W,U,entries,witnesses,keys,cut,pre,ref,vals,visits] := line.splitOn "|" |
    throw (IO.userError "bad row")
  let cols := matrix cols
  let b := unpackRow b
  let d := b.length
  let n := cols.head!.length
  let A : Columns n d := fun k i => cols[k.val]![i.val]!
  let row : Row := ⟨fun i => b[i]!, unpackRat W⟩
  let entries := matrix entries
  let keys := matrix keys
  let witnesses := matrix witnesses
  let table : Table := ⟨unpackRat U, fun j =>
    if 0 < j ∧ j < entries.length then
      some ⟨fun i => entries[j]![1+i.val]!, entries[j]![0]!⟩
    else none⟩
  let trial : Nat → Proposal n := fun j =>
    ⟨fun i => witnesses[j]![2+i.val]!, witnesses[j]![0]!, witnesses[j]![1]!⟩
  unless table.verify A trial && decide (0 < row.W) do throw (IO.userError "packet")
  if entries.length > 1 && table.verify A (fun j => { trial j with D := 0 }) then
    throw (IO.userError "accepted zero denominator")
  let ref := unpackCodes ref
  let vals := unpackRow vals
  let exact := row.affine (fun j i => -keys[j]![i.val]!)
  let estimate := sketch (table.center row) (table.square row)
  let chosen := screen (3 * row.b 0 / row.W) estimate d
  unless chosen == unpackCodes pre && dense exact d == ref do throw (IO.userError "codes")
  unless fallback exact d cut.toNat! chosen == ref do throw (IO.userError "shared fallback")
  for k in [:chosen.length+1] do
    unless fallback exact d k chosen == ref && fallback (row.full A) d k chosen == ref do
      throw (IO.userError "earlier fallback")
  for j in [:d] do
    let p := ref.take j
    unless exact p == vals[j]! && row.full A p == vals[j]! do throw (IO.userError "solve")
    if 0 < j then
      let (c,s) := table.read row p
      if j < chosen.length then
        unless decide (Passes c s) && decide ((vals[j]! - c)^2 ≤ s) do
          throw (IO.userError "enclosure")
      if j == chosen.length && decide (Passes c s) then
        throw (IO.userError "failure not represented")
  if visits != "_" then
    for v in matrix visits do
      let [j,c,s] := v | throw (IO.userError "bad visit")
      unless table.read row (ref.take j.num.toNat) == (c,s) do throw (IO.userError "read")

open DecisionCertificates.StrictCutoff.Signs in
private def checkSigns (line : String) : IO Unit := do
  let [order,P,R,w,y,t,h,sl,sh,lower,upper,ans] := line.splitOn "|" |
    throw (IO.userError "bad sign record")
  let order := (order.splitOn ",").map String.toNat!
  let (anchor, validation, weights) := (unpackRow P, unpackRow R, unpackRow w)
  let P := fun i : Nat => anchor[i]!
  let R := fun i : Nat => validation[i]!
  let w := fun i : Nat => weights[i]!
  let y := y.toNat!
  let H := unpackRat h
  let sL := unpackRat sl
  let sH := unpackRat sh
  let r := residual order R t.toNat!
  let L := A order P r sL - 2 * B order P r sL
  let U := 2 * A order P r sH - B order P r sH
  let S := gradientScore order P R w y t.toNat! H
  unless S == unpackRat ans && L == unpackRat lower && U == unpackRat upper do
    throw (IO.userError "score")
  if r y ≤ sL ∧ 0 < L then
    unless decide (0 < S) == decide (0 < H) do throw (IO.userError "low")
  if sH ≤ r y ∧ U < 0 then
    unless decide (0 < S) == decide (H < 0) do throw (IO.userError "high")

def main (args : List String) : IO Unit := do
  let [path,signs] := args | throw (IO.userError "expected row and sign fixtures")
  let rows ← IO.FS.lines path
  for line in rows do checkRow line
  IO.println s!"Lean verifier, solves, packed reads and all earlier restarts match for {rows.size} rows"
  let cases ← IO.FS.lines signs
  for line in cases do checkSigns line
  IO.println s!"Lean normalized scores and both flag tests match for {cases.size} cases"
