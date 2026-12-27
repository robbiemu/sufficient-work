module

public import ProbeLimits.Rank.Bound.Odds.Pivots
public import ProbeLimits.Rank.Bound.Odds.Neighbors
import Mathlib.Tactic.Ring

/-! Conditional estimates for the product-weighted fixed-size sampler in the
ranking certificate. Each estimate is multiplied by the mass being conditioned on. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

/-- The pivot lower bound, two-half avoidance, and the joint hit bound all
hold at the integer rates used by the recurrence. -/
theorem odds : Odds Odds.light Odds.avoid Odds.hit where
  lower := Odds.light_lower
  localAvoid := by
    intro a b N v s k l ha hb hd hv hN _ _ hk hl
    have cap := ha.card
    have hpos := card_pos.mpr ⟨v,hv⟩
    exact Odds.avoid_neighbors (ha.mono (erase_subset ..)) hb (hd.mono_left (erase_subset ..)) hN
      (i := 0) (j := 0) (by rw [card_erase_of_mem hv]; omega) (by simpa using hb.card)
      (by omega) hl
  markedHit := by
    intro a b N v i j ha hb hd hv hN hi hj depth
    have cap : i+1+(a.erase v).card ≤ 32 := by
      have hpos := card_pos.mpr ⟨v,hv⟩
      rw [card_erase_of_mem hv]
      omega
    let q := Odds.neighbors i j N.card 7
    let p := Odds.pivot i
    have avoid : volume (a.erase v \ N) (b \ N) 6 7 ≤ rate q * volume (a.erase v) b 6 7 :=
      Odds.avoid_neighbors (ha.mono (erase_subset ..)) hb (hd.mono_left (erase_subset ..)) hN
        cap hj.le le_rfl le_rfl
    have hit : wt v * size (a.erase v) 6 ≤ rate p * size a 7 :=
      Odds.pivot_upper ha hv hi (by omega)
    calc
      wt v * volume (a.erase v \ N) (b \ N) 6 7 ≤ wt v * (rate q * volume (a.erase v) b 6 7) :=
        mul_le_mul_of_nonneg_left avoid (wt_nn _)
      _ = (wt v * size (a.erase v) 6) * (rate q * size b 7) := by unfold volume; ring
      _ ≤ (rate p * size a 7) * (rate q * size b 7) :=
        mul_le_mul_of_nonneg_right hit (mul_nonneg (rate_nonneg _) (size_nn ..))
      _ = (rate p * rate q) * volume a b 7 7 := by unfold volume; ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (Odds.round_product p q) (vol_nn ..)

end ProbeLimits.Rank.Bound
