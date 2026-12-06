module

public import KVReads.RefineKV.Switching.Counts
public import KVReads.RefineKV.Feedback.Ledger
import Mathlib.Tactic

/-! Byte charges for a refresh after 160 exact pages. The fixed and
switching lower bounds charge only their original prompt pages. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

open Feedback (fixedBytes rawBytes rawBytes_mean mean)
open Feedback.Ledger (heads pages pageBytes rankBytes)

def outputBytes : ℕ := 2 * heads * 128

def refreshBytes (k : ℕ) : ℕ :=
  fixedBytes k + 8 * heads * (pages + k) + rankBytes 352 + outputBytes

theorem refreshBytes_at_224 : refreshBytes 224 = 4824944 := rfl

theorem raw_switch_attained : refreshBytes 224 + 336016 = rawBytes 315 := rfl

theorem raw_switch_gap {k : ℕ} (h : 315 ≤ k) :
    refreshBytes 224 + 336016 ≤ rawBytes k := by
  rw [raw_switch_attained]
  exact Nat.mul_le_mul_left pageBytes h

theorem raw_fixed_attained :
    (refreshBytes 224 : ℚ) + 213136 = mean (rawBytes ∘ firstPass) := by
  rw [rawBytes_mean, firstPass_mean, refreshBytes_at_224]
  norm_num

theorem raw_fixed_gap (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) :
    (refreshBytes 224 : ℚ) + 213136 ≤ mean (rawBytes ∘ K) := by
  rw [raw_fixed_attained, rawBytes_mean, rawBytes_mean, firstPass_mean]
  exact mul_le_mul_of_nonneg_left (fixed_mean_lower order K h) (by norm_num)

end KVReads.RefineKV.Switching
