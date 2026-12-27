module

public import ProbeLimits.Rank.Bound.Odds.Slots
public import ProbeLimits.Rank.Bound.Odds.Rounding
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! The lightest pivot among all slots minimizes inclusion. A heaviest pivot
with the lightest possible competitors maximizes inclusion after deletions. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

open Finset

private theorem pivot_mass {p : Pool} {v : Row} (h : Inside p) (hv : v ∈ p) (k : ℕ) :
    (es (weight (level v) :: weights (p.erase v)) (k+1) : ℚ) = size p (k+1) := by
  rw [es_cons,Nat.cast_add,Nat.cast_mul,es_weights (h.mono (erase_subset ..)),
    es_weights (h.mono (erase_subset ..)), ← wt_level,size_add hv]

theorem light_lower {p : Pool} {v : Row} {s k : ℕ} (h : Inside p) (hv : v ∈ p)
    (hs : 1 ≤ s) (hs' : s ≤ 7) (hk : s ≤ k+1) :
    rate (light s) * size p (k+1) ≤ wt v * size (p.erase v) k := by
  cases s with
  | zero => omega
  | succ r =>
    have inside := h.mono (erase_subset v p)
    have cap := h.card
    have count := card_erase_of_mem hv
    have posCount := card_pos.mpr ⟨v,hv⟩
    let actual := weights (p.erase v)
    let reference := block 1 31
    let w := weight (level v)
    have ordered : Ordered actual reference := upper_block inside (start := 1) (by omega)
    have coefficient : es actual (k+1) * es reference r ≤ es actual k * es reference (r+1) :=
      ordered r k 1 (by omega)
    have comparison := Nat.mul_le_mul (weight_mono (Nat.zero_le (level v))) coefficient
    have raw : (weight 0 * es reference r) * es (w :: actual) (k+1) ≤
        (w * es actual k) * es (block 0 32) (r+1) := by
      change weight 0 * es reference r * es (w :: actual) (k+1) ≤
        w * es actual k * es (weight 0 :: reference) (r+1)
      rw [es_cons,es_cons]
      change weight 0 * _ ≤ w * _ at comparison
      nlinarith only [comparison]
    have den := es_positive (block_positive 0 32) (r+1) (by simp; omega)
    rw [← pivot_mass h hv,wt_level, ← es_weights inside]
    simpa only [light,Nat.add_sub_cancel,Nat.mul_assoc,Nat.cast_mul] using round_lower den raw

theorem pivot_upper {p : Pool} {v : Row} {i : ℕ} (h : Inside p) (hv : v ∈ p)
    (hcount : i + p.card = 32) (hi : i ≤ 15) :
    wt v * size (p.erase v) 6 ≤ rate (pivot i) * size p 7 := by
  have inside := h.mono (erase_subset v p)
  have n : (p.erase v).card = 31-i := by rw [card_erase_of_mem hv]; omega
  let actual := weights (p.erase v)
  let reference := block 0 (31-i)
  let w := weight (level v)
  have ordered : Ordered reference actual := by simpa only [n] using lower_block inside
  have coefficient : es reference 7 * es actual 6 ≤ es reference 6 * es actual 7 :=
    ordered 6 6 1 le_rfl
  have comparison := Nat.mul_le_mul (weight_mono (show level v ≤ 31 from Nat.le_of_lt_succ
    (level_lt _))) coefficient
  have raw : (w * es actual 6) * es (weight 31 :: reference) 7 ≤
      (weight 31 * es reference 6) * es (w :: actual) 7 := by
    rw [es_cons,es_cons]
    change w * _ ≤ weight 31 * _ at comparison
    nlinarith only [comparison]
  have den : 0 < es (weight 31 :: reference) 7 := by
    apply es_positive
    · intro x hx
      rcases List.mem_cons.mp hx with rfl | hx
      · unfold weight
        positivity
      · exact block_positive _ _ x hx
    · simp only [List.length_cons,reference,block_length]
      omega
  rw [← pivot_mass h hv,wt_level, ← es_weights inside]
  simpa only [pivot,Nat.mul_assoc,Nat.cast_mul] using round_upper den raw

end ProbeLimits.Rank.Bound.Odds
