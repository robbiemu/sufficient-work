module

import ProbeLimits.Pilot
meta import ProbeLimits.Pilot
import ProbeLimits.Rank.Bound.Tables
meta import ProbeLimits.Rank.Bound.Tables
import ProbeLimits.Rank.LowerProof.Minimum
meta import ProbeLimits.Rank.LowerProof.Minimum
import ProbeLimits.Caps
meta import ProbeLimits.Caps
import ProbeLimits.Exchange.Numerators
meta import ProbeLimits.Exchange.Numerators

/-! Emit only the exact, finite manuscript fixtures. The companion Python checker uses
independent counts, the ranking recurrences, the separate 32-row pilot and the five-coordinate scores. -/

public section

namespace ProbeLimits.Replay

open Exchange

private def splitRows (b r : ℕ) : List String := List.ofFn fun s : Split b ↦
  s!"split {b} {r} {insiderCount s} {outsiderCount s} {x r s} {y r s}"

private def upper (s t r : ℕ) : ℚ :=
  let a := miss 16 s r
  let b := miss 48 t r
  a + b - a * b

private def coordinates (plus : Bool) (order : Fin 64 → Id) : String :=
  String.intercalate " " (List.ofFn fun j ↦ toString (centeredNum plus order j))

open Rank.LowerProof Rank.Bound Rank.Bound.Grid

private def ranking : List String :=
  let counts := packed (fun _ ↦ 0)
  let avoid := packed attainingHistogram
  let hist := String.intercalate " " (List.ofFn fun j ↦ toString (attainingHistogram j))
  let bins := List.ofFn fun l ↦ s!"class {l.val} {readDigit counts l} {readDigit avoid l}"
  bins ++ [s!"histogram {hist}",
    s!"avoidance {packedMass avoid} {packedMass counts}",
    s!"graph {f graphData 7 505 16} {f graphData 7 505 22} {f graphData 7 505 32} {f graphData 7 505 63}",
    s!"marked {marked 0 0 504} {marked 0 0 505} {marked 1 9 0}",
    s!"risk {r positionData 0 0 505 63} {Rank.Bound.unit}"]

private def pilot : List String :=
  let stop := (List.range 7).map fun r ↦ s!"hinge 5 3 2 {r} {Pilot.B 5 3 2 r}"
  stop ++ [s!"uniform32 {Pilot.pilotEntry}"]

def lines : List String :=
  let recallMin := (List.ofFn fun s : Split 30 ↦ x 5 s + y 5 s).min?.getD 0
  let exactMin := (List.ofFn fun s : Split 61 ↦ max (x 1 s) (y 1 s)).min?.getD 0
  splitRows 30 5 ++ splitRows 61 1 ++
    [s!"upper 9 22 {upper 9 22 5}",
     s!"upper 16 46 {upper 16 46 1}",
     s!"lower 30 {recallMin} {99 / 100 * recallMin - recallMin ^ 2 / 4}",
     s!"lower 61 {exactMin} {5 / 6 * exactMin}",
     s!"plus head {coordinates true headId}",
     s!"plus full {coordinates true (fullId true)}",
     s!"minus head {coordinates false headId}",
     s!"minus full {coordinates false (fullId false)}"] ++ ranking ++ pilot

end ProbeLimits.Replay

def main : IO Unit := ProbeLimits.Replay.lines.forM IO.println
