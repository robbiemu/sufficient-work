module

public import CalibrationInformation.Normal.Bank

/-! Emit the sparse public bank and the full grid of admissible A8 cell
endpoints for an independent comparison with the archived construction.
Scalars use units of 2⁻²² and decoded products use units of 2⁻⁴⁴. -/

public section

namespace CalibrationInformation.Normal.BankReplay

private def rows : IO Unit := do
  for i in List.finRange 76 do
    for r in List.finRange 14 do
      if r.val == 13 && i.val != 0 then
        -- Every tile has a spare row. An all-zero row uses scale one.
        IO.println s!"R {i} {r} 1 {2^22} {2^22}"
      else
        IO.println s!"R {i} {r} {copies r} {wScale true r} {wScale false r}"
        for p in List.finRange 896 do
          let w := prototype i r p
          if w != 0 then
            IO.println s!"W {i} {r} {p} {w} {wLetters true i r p} {wLetters false i r p}"

private def columns : IO Unit := do
  for t in [false, true] do
    for c in List.finRange 32 do
      IO.println s!"C {t.toNat} {c} {aScale c} {aPeak c}"
      for p in List.finRange 896 do
        let a := aCode t c p
        if a != 0 then IO.println s!"A {t.toNat} {c} {p} {a}"
      for r in List.finRange 14 do
        IO.println s!"Q {t.toNat} {c} {r} {q true t r c} {q false t r c}"

private def cells : IO Unit := do
  for s in [ScaleClass.paired, .small, .medium, .high] do
    for j in [:255] do
      let a := (j : ℤ) - 127
      IO.println s!"{s.scale} {a} {cellLo s a} {cellHi s a}"

def emit : IO Unit := do
  rows
  columns
  cells

end CalibrationInformation.Normal.BankReplay
