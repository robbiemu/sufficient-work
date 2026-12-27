module

public import CalibrationInformation.Normal.Lower.IntervalSpec
public import CalibrationInformation.Normal.Lower.Words
public import CalibrationInformation.Normal.Service

/-! The 513 configurations along every fixed-gain path each carry an aligned
early-column interval. The endpoint travel is a signed sum over all labelled
words, so individual paths may travel in either direction. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

structure Paths (t : Bool) where
  source : Word → Fin 513 → Batch
  consistent : ∀ w k, Consistent t (source w k)
  gains : ∀ w k, gain t (source w k) = labelledGain t w
  interval : ∀ w k (n : Fin (1199*(52*76)*2^80+1)), ∃ x, Consistent t x ∧
    gain t x = labelledGain t w ∧ baseline t x = baseline t (source w k) + 256*(n.val : ℤ)
  adjacent : ∀ w (k : Fin 512),
    |baseline t (source w k.succ) - baseline t (source w (k.castAdd 1))| ≤ 700*(52*76)*2^88
  mean : (Fintype.card Word : ℚ)*(7282*(52*76)*2^88) ≤
    ∑ w, ((baseline t (source w 512) - baseline t (source w 0) : ℤ) : ℚ)

end CalibrationInformation.Normal.Lower
