module

public import CalibrationInformation.Normal.Lower.Cells
public import CalibrationInformation.Normal.Lower.Gains

/-! The independent baseline adjustments in columns 0 through 12. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def baseline (t : Bool) (x : Batch) : ℤ := ∑ i, tileLoss false t x i

/-- Starting at the unadjusted baseline, the four-square seed and the nine
successive column fills cover these consecutive 256-unit positions. -/
def EarlyInterval : Prop :=
  ∀ (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared),
    (∀ j, (u j).Valid j) → (∀ i j k, |f i j k| ≤ 256) →
    ∀ n : Fin (1199*(52*76)*2^80+1),
      ∃ e : EarlyAdjust, e.Valid ∧
        baseline t (source t d f u e) =
          baseline t (source t d f u earlyZero) + 256*(n.val : ℤ)

end CalibrationInformation.Normal.Lower
