module

public import ProbeLimits.Rank.Bound.Units
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Generation of candidate tables. The elaborator may compute these using machine code.
Only the projected natural numbers enter the statements. Separate kernel checks in
GraphCheck and PositionCheck prove every required inequality from scratch. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

namespace Grid

/-- Build the candidate local table by increasing draw count, degree cap and edge count.
The miss branch refers to an earlier entry on the same line. The hit branch uses a
smaller draw count. -/
def graphCandidates (light : ℕ → ℕ) (avoid : ℕ → ℕ → ℕ) : Data := Id.run do
  let mut all : Array (Array ℕ) := #[]
  for s in [:8] do
    let p := light s
    let mut layer : Array ℕ := #[]
    for d in [:64] do
      let q := avoid s d
      let prev := (layer[d-1]?).getD 0
      let lower := ((all[s-1]?).getD #[])[d]?.getD 0
      let mut line : Array ℕ := #[unit]
      for m in [1:506] do
        let old := digit prev m
        let next :=
          if s == 0 then unit
          else if d == 0 || m < d || 64*d < 2*m then old
          else
            let J := q * digit lower (m-d^2)
            let L := line[m-d]!
            let both := max (J * unit) ((unit-p) * L * unit + p * J)
            max old (ceil both (unit*unit))
        line := line.push next
      layer := layer.push (pack line)
    all := all.push layer
  return all.toList.map Array.toList

def offer (mc : ℕ → ℕ) (i j : ℕ) (hit : Three) (A : Data)
    (one two : Array ℕ) : Array ℕ := Id.run do
  let h := i+j
  let mut layer : Array ℕ := #[]
  for d in [:64] do
    let here := column A 7 d
    let prev := (layer[d-1]?).getD 0
    let child₁ := (one[d]?).getD 0
    let child₂ := (two[d]?).getD 0
    let p := if h < 16 then hit i j d else 0
    let q := if h < 16 then hit j i d else 0
    let limit := min (505-h*d) ((64-h)*d/2)
    let mut line := #[mc 0]
    for m in [1:limit+1] do
      let old := digit prev m
      let next :=
        if d == 0 || m < d || 63 < d+h then old
        else
          let w := mc m
          let cap := w * digit here m
          let x := digit child₁ (m-d) * unit + w * p
          let y := digit child₂ (m-d) * unit + w * q
          max old (ceil (if h < 16 then min cap (max x y) else cap) unit)
      line := line.push next
    layer := layer.push (pack line)
  return layer

/-- Work backwards in the number of deleted vertices. Only upper-triangular
pairs are stored. No positivity, order or upper-bound property of this
array generator is used by any theorem. -/
def positionCandidates (hit M : Three) (A : Data) : Data := Id.run do
  let mut acc : Array (Array ℕ) := Array.replicate 81 #[]
  for back in [:17] do
    let h := 16-back
    for i in [:h/2+1] do
      let j := h-i
      let one := (acc[index (i+1) j]?).getD #[]
      let two := (acc[index (j+1) i]?).getD #[]
      let layer := offer (M i j) i j hit A one two
      acc := acc.set! (index i j) layer
  return acc.toList.map Array.toList

end Grid

end ProbeLimits.Rank.Bound
