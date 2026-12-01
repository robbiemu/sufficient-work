module

public import WalshSigns.ExactReplay
meta import WalshSigns.ExactReplay
public import WalshSigns.ExactReplay.Selector
meta import WalshSigns.ExactReplay.Selector
import all Lean.Shell

public section

open WalshSigns WalshSigns.ExactReplay

private def showRow (y : List ℚ) : String := String.intercalate "," (y.map toString)

private def showInt4 (label : String) (s : Bits 2 → ZMod 2) : String :=
  let y := fourSpectrum 4 s
  s!"{label} {showRow y} peak={peak y} absmax-step={int4Step 1 y} absmax-SSE={squaredError 1 y}" ++
    s!" clip-step={int4Step (9/10) y} clip-SSE={squaredError (9/10) y}"

def main : IO Unit := do
  -- An inexact fixture oracle call must fail the executable replay.
  Lean.Internal.setExitOnPanic true
  IO.println s!"ones/plain {showRow (fourSpectrum 1 plain)}"
  IO.println s!"ones/flip-last {showRow (fourSpectrum 1 flipLast)}"
  IO.println (showInt4 "int4/plain" plain)
  IO.println (showInt4 "int4/flip-last" flipLast)
  IO.println s!"certificate T=4 {within 4 plain (fourInput 1)} T=15/4 {within (15/4) plain (fourInput 1)}"
  let widthOne := (vertices 0).map (normalizedEvenWalsh 0 (fun _ => 1) (fun _ => 3))
  IO.println s!"width-one {showRow widthOne}"
  let zeroPass := within 0 (plain (k := 2)) (fun _ => 0)
  IO.println s!"zero-row T=0 {zeroPass} clip-SSE={squaredError (9/10) [0, 0, 0, 0]}"
  let tieCodes := ([(-5)/2, (-3)/2, (-1)/2, 1/2, 3/2, 5/2] : List ℚ).map int4Code
  IO.println s!"half-integer codes {String.intercalate "," (tieCodes.map toString)}"
  let showSelector {k : ℕ} (label : String) (r : WalshRunData ℚ 1 k) :=
    let mask := String.intercalate "," ((Selector.signs r).map toString)
    s!"selector/{label} mask={mask} output={showRow (Selector.output r 0)} mean={r.selected.means[0]} work={r.work}"
  IO.println (showSelector "four" Selector.four)
  IO.println (showSelector "zero-width-one" Selector.zeroOne)
