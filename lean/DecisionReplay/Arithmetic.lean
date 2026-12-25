import DecisionCertificates

/-! Cross-language controls only. Run via scripts/check_tc_arithmetic.py.
All examples here have normal intermediates or zero. The rounding helper
implements arbitrary exponent range and does not assume the guard theorem. -/

open DecisionCertificates.StrictCutoff

private def rat (s : String) : Rat :=
  match s.splitOn "/" with
  | [a, b] => (a.toInt! : Rat) / (b.toInt! : Rat)
  | [a] => a.toInt!
  | _ => panic! "rational expected"

private def rats (s : String) : Array Rat := ((s.splitOn ",").map rat).toArray

private def unit (p : Nat) (x : Rat) : Rat :=
  let guess := (x.num.natAbs.log2 : Int) - (x.den.log2 : Int)
  let exponent := if x.abs < (2:Rat)^guess then guess-1 else guess
  (2:Rat)^(exponent - p + 1 : Int)

private def nearest (p : Nat) (x : Rat) : Rat :=
  if x = 0 then 0 else
    let step := unit p x
    let z := x / step
    let q := z.floor
    let t := 2 * (z - (q : Rat))
    let count := if t > 1 ∨ (t = 1 ∧ q % 2 = 1) then q+1 else q
    (count : Rat) * step

private def delta (p : Nat) (x : Rat) : Rat :=
  if x = 0 then 0 else nearest p x / x - 1

private def checkDot (bits : Nat) (w x : Array Rat) (report radius : Rat) : IO Unit := do
  let d := x.size
  unless d == w.size && d % 16 == 0 do throw (IO.userError "width")
  let z := if bits == 8 then x.map (nearest 8) else x
  let p := max 24 bits
  let u := (1:Rat) / 2^p
  let mut lane := Array.replicate 16 (0:Rat)
  let mut prod := #[]
  let mut add := #[]
  for j in [:d] do
    let i := j % 16
    let term := w[j]! * z[j]!
    let next := lane[i]! + nearest p term
    prod := prod.push (delta p term)
    add := add.push (delta p next)
    lane := lane.set! i (nearest p next)
  let mut horizontal := #[]
  let mut acc : Rat := 0
  for v in lane do
    let next := acc + v
    horizontal := horizontal.push (delta p next)
    acc := nearest p next
  unless (prod ++ add ++ horizontal).all (fun a => decide (a.abs ≤ u)) do
    throw (IO.userError "local error")
  let e : Dot.Errors Rat := ⟨fun i => prod[i]!, fun i => add[i]!, fun i => horizontal[i]!⟩
  let tree := Dot.tile d e
  let actual := tree.rounded (fun i => w[i]! * z[i]!)
  let truth := Dot.sumTo d (fun i => w[i]! * x[i]!)
  unless decide (tree.depth ≤ d / 16 + 17) && actual == acc && acc == report &&
      decide ((report-truth).abs ≤ radius) do throw (IO.userError "logit")

private def checkMass (anchor z value : Rat) : IO Unit := do
  let out := Mass.mass (nearest 53) anchor z
  unless out == value && Mass.mass Mass.Fixture.rn anchor z == value && decide (1 ≤ 2^448 * out ∧ out ≤ 1) do
    throw (IO.userError "mass")

private def checkGain (x y a b : Rat) : IO Unit := do
  let g := Guard.denseGain (nearest 53) x y
  unless g == a && nearest 53 (g * Guard.slack Rat) == b do
    throw (IO.userError "gain")

open DecisionCertificates.Prefix DecisionCertificates.Prefix.Coefficients in
private def checkRow (matrix raw ok pre steps truth : String) : IO Unit := do
  let cols := ((matrix.splitOn ";").map rats).toArray
  let b := rats raw
  let d := b.size
  let n := cols[0]!.size - 1
  let A : Columns (n+1) d := fun j i => cols[j.val]![i.val]!
  let row := OneRow.raw (fun j : Fin d => b[j.val]!)
  let state := OneRow.build A
  let result := OneRow.run state row
  let full := row.full A
  let ref := (truth.splitOn ",").map String.toInt!
  unless (decide (0 < energy A)) && state.ok == (ok == "1") &&
      result.codes == (pre.splitOn ",").map String.toInt! &&
      result.examined == steps.toNat! && dense full d == ref do
    throw (IO.userError "one-row comparison")
  for k in [:result.codes.length+1] do
    unless fallback full d k result.codes == ref do throw (IO.userError "one-row restart")

def main (args : List String) : IO Unit := do
  let [path] := args | throw (IO.userError "need records")
  let records ← IO.FS.lines path
  for line in records do
    match line.splitOn "|" with
    | ["D",p,w,x,y,r] => checkDot p.toNat! (rats w) (rats x) (rat y) (rat r)
    | ["M",m,z,y] => checkMass (rat m) (rat z) (rat y)
    | ["G",x,y,a,b] => checkGain (rat x) (rat y) (rat a) (rat b)
    | ["C",m,w,ok,pre,steps,truth] => checkRow m w ok pre steps truth
    | _ => throw (IO.userError "unknown row kind")
  IO.println s!"Lean arithmetic and one-row comparisons passed for {records.size} records"
