module

public import KVReads.Li.Cost.Ledger
public import KVReads.Li.Cost.Oracle.Score
public import KVReads.Li.Cost.Oracle.Rational

/-! # Pricing the choice made before sampling

Control the cross products before reduction, not just the final
threshold. Each grid sum has a common denominator, and taking a maximum
of rounded candidates never multiplies two unrelated denominators. -/

@[expose] public section

namespace KVReads.Li.Cost

open Finset
open Halfspace (precision)

variable {B m H b : ℕ} [NeZero B] [NeZero m] {K : Keys B m} {Q : Queries H}
  {f : Policy H} {v : Summary B H}

theorem evaluation_paid (hk : ∀ a, Index.Fits b (K a)) (hq : ∀ h, Index.Fits b (Q h))
    (hv : Sound (scores K Q) v) (e : ℕ) (h : Fin H) (a : Address B m) :
    let w := tariffBits B m H b e
    evaluate w (precision (B*m)) (v.shift h - scores K Q h a) ≤ w^degree := by
  obtain ⟨hn,hd⟩ := deficit_bounds hk hq hv h a
  apply packet_fee (minimum_tariff ..)
  apply (Weight.frame_bound hn hd _).trans
  unfold tariffBits operandBits precision
  omega

private theorem partial_le (hv : Sound (scores K Q) v) (b e : ℕ)
    (h : Fin H) (J : Finset (Fin B)) :
    ∑ j ∈ J, v.upper j h ≤ 2^operandBits B m H b e := by
  apply le_trans (b := v.total h) (sum_le_sum_of_subset (subset_univ J))
  have hs := (grid_bounds hv .paid b h).1
  rw [freeze_paid] at hs
  exact hs.trans (Nat.pow_le_pow_right (by decide) (by simp [operandBits, Policy.bits]))

private theorem ceiling_bound {u k s p : ℕ} (hs : 0 < s) :
    ⌈Grid.ratio u ⟨s,k⟩ * (2:ℚ)^p⌉₊ ≤ u * k * 2^p := by
  rw [Nat.ceil_le, Grid.ratio]
  push_cast
  exact mul_le_mul_of_nonneg_right (div_le_self (by positivity)
    (show 1 ≤ (s:ℚ) by exact_mod_cast hs)) (by positivity)

structure Selection (B m b : ℕ) (v : Summary B H) (f : Policy H) : Prop where
  partialSum : ∀ h (J : Finset (Fin B)), ∑ j ∈ J, v.upper j h ≤ 2^operandBits B m H b f.bits
  threshold : ∀ h, let a := freeze m v f h
    a.s ≤ 2^operandBits B m H b f.bits ∧ a.k ≤ 2^operandBits B m H b f.bits
  beforeCeiling : ∀ j h, let a := freeze m v f h
    v.upper j h * a.k * 2^precision (B*m) ≤ 2^tariffBits B m H b f.bits
  operand : ∀ j h, let a := freeze m v f h
    Oracle.Small (tariffBits B m H b f.bits)
      (Grid.ratio (v.upper j h) a * 2^precision (B*m))
  ceiling : ∀ j h, let a := freeze m v f h
    ⌈Grid.ratio (v.upper j h) a * 2^precision (B*m)⌉₊ ≤ 2^tariffBits B m H b f.bits
  clipped : ∀ j, Grid.capNum v (freeze m v f) (precision (B*m)) j ≤ 2^precision (B*m)

theorem selection (hv : Sound (scores K Q) v) (hf : f.Valid) (b : ℕ) :
    Selection B m b v f := by
  let g := freeze m v f
  let p := precision (B*m)
  let u := operandBits B m H b f.bits
  let w := tariffBits B m H b f.bits
  have ha (j : Fin B) (h : Fin H) : v.upper j h ≤ 2^u := by
    simpa [u] using (partial_le hv b f.bits h {j})
  have hgrid (h) : (g h).s ≤ 2^u ∧ (g h).k ≤ 2^u := grid_bounds hv f b h
  have hpos (h) : 0 < (g h).s := (freeze_valid hv hf h).1
  have hl (j h) : v.upper j h * (g h).k * 2^p ≤ 2^w := by
    apply (Nat.mul_le_mul_right _ (Nat.mul_le_mul (ha j h) (hgrid h).2)).trans
    rw [← pow_add, ← pow_add]
    apply Nat.pow_le_pow_right (by decide)
    unfold p u w tariffBits operandBits precision
    omega
  refine ⟨partial_le hv b f.bits, hgrid, hl, ?_, ?_, fun j => Grid.capNum_le _ _ _ j⟩
  · intro j h
    have hw : (g h).s ≤ 2^w := (hgrid h).1.trans (Nat.pow_le_pow_right (by decide)
      (by unfold u w tariffBits; omega))
    have ho := Oracle.fraction (hpos h) (hl j h) hw
    dsimp only [Grid.ratio, g, p, w] at ho ⊢
    rw [div_mul_eq_mul_div]
    push_cast at ho
    exact ho
  · intro j h
    exact (ceiling_bound (s := (g h).s) (u := v.upper j h) (k := (g h).k)
      (p := p) (hpos h)).trans (hl j h)

end KVReads.Li.Cost
