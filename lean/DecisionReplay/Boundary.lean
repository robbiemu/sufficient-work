import DecisionCertificates
open DecisionCertificates
open DecisionCertificates.Prefix
open DecisionCertificates.Prefix.Squared

/-! Emit the strict decision, both continuations, and scaled rounding comparisons. -/

private def mark (b : Option Bool) : String := match b with
  | none => "?"
  | some true => "Y"
  | some false => "N"

private def showCut (t : Rat) (pair : Option (Rat × Rat)) : IO Unit := do
  let decision := StrictCutoff.screen t pair
  let off := StrictCutoff.resolve t pair (fun _ => false)
  let on := StrictCutoff.resolve t pair (fun _ => true)
  IO.println s!"T {mark decision} {off} {on}"

def main : IO Unit := do
  let zs : List Rat := [-(2^1023), -1, -1/4, -(1/2^1074), 0, 0, 1/2^1074, 1/4 - 1/2^55, 1/4, 1/4 + 1/2^54, 1, 2^1023]
  for t in zs do
    showCut t none
    for l in zs do
      for u in zs do
        showCut t (some (l,u))
  let bases : List Int := [2,4,6,8,10,26,100,2^150]
  for n in bases do
    for i in [:37] do
      for δ in ([-1,0,1] : List Int) do
        let a := ((i : Int)-18)*(n/2) + δ
        let c : Rat := (a : Rat) / n
        let g := gap a n
        let t := (g.num^2) / 4
        for s in ([0,1,max 0 (t-1),t,t+1] : List Int) do
          let sq := (s : Rat) / (n : Rat)^2
          let pass := decide (Passes c sq)
          let good := decide (band c sq).StrictMargin
          IO.println s!"C {a} {n} {s} {code c} {g} {pass} {good}"

/-! Removing the error bound, sign constraint, or exact fallback is unsafe. -/

example : Passes (3/8) 0 ∧ code (3/8) ≠ code (189/304) ∧
    ¬ ((189/304:Rat)-3/8)^2 ≤ 0 := by decide +kernel
example : 0 < gap 0 2 ∧ 4*(-1) < gap 0 2 ^ 2 ∧
    ¬ Passes 0 ((-1)/2^2) := by decide +kernel
example : screen 0 (fun _ => ⟨0,0⟩) 0 = [] ∧
    fallback (fun _ => 0) 0 0 [] = [] := by decide +kernel
example : DecisionCertificates.StrictCutoff.screen (-1 : Rat) (some (-1,0)) = none ∧
    DecisionCertificates.StrictCutoff.resolve (-1 : Rat) (some (-1,0)) (fun _ => true) ≠
      decide ((-1 : Rat) < -1) := by decide +kernel
