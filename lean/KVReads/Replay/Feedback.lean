module

public import KVReads.RefineKV.Feedback.Ledger
meta import KVReads.RefineKV.Feedback.Ledger

/-! Replay the quartet's open-set condition and logical transfer charges. -/

public section

open KVReads.RefineKV.Feedback

private def passes (order : PageOrder) (w : Fin 4) (k : ℕ) : Bool :=
  let S := openingPrefix order k
  letI : Decidable (enough w S) := by unfold enough; infer_instance
  decide (enough w S)

/-- Reference counts and charges from the common-order figure and cost table. -/
private def reference (w : Fin 4) : ℕ × ℕ × ℕ :=
  match w.val with
  | 0 => (313, 320, 6296912)
  | 1 => (370, 384, 7332240)
  | 2 => (427, 432, 8108736)
  | _ => (484, 496, 9144064)

def main : IO Unit := do
  for w in List.finRange 4 do
    let k := firstPass w
    let g := gridPass w
    let bill := fixedBytes g
    unless (k, g, bill) == reference w do
      throw (IO.userError s!"cache {w.val} unexpected counts or bill {(k, g, bill)}")
    let commonChecks := [0, k - 1, k, g - 16, g, 512].map (passes serveInTurn w)
    let adaptiveChecks := [304, 320].map (passes (adaptiveOrder w) w)
    unless commonChecks == [false, false, true, false, true, true] &&
        adaptiveChecks == [false, true] do
      throw (IO.userError s!"cache {w.val} unexpected passes {commonChecks} {adaptiveChecks}")
    IO.println s!"cache={w.val} first={k} grid={g} common-bytes={bill} adaptive-grid=320"
  let refreshed := refreshBytes 320
  let matched := mean (fixedBytes ∘ gridPass)
  let raw := mean (rawBytes ∘ firstPass)
  unless mean firstPass == 797 / 2 && mean gridPass == 408 &&
      refreshed == 6369104 && matched == 7720488 && raw == 6529024 do
    throw (IO.userError "unexpected quartet mean or refresh bill")
  IO.println s!"mean-first={mean firstPass} mean-grid={mean gridPass} refresh-bytes={refreshed}"
  IO.println s!"matched-saving={matched - refreshed} raw-saving={raw - refreshed}"
