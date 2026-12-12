module

public import KVReads.Halfspace.Sampling.Price
public import KVReads.SharedMarks.ChargedExpCost

/-! Register bounds for every branch of the finite-tape sampler, including
addresses in the reserved bit string and the base-m counter of the exhaustive
search. N is the live prefix length. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

open SharedMarks.ChargedExp (schoolbook schoolbook_le)

variable {N m s : ℕ}

theorem counterWidth_lower (N : ℕ) :
    64 + Nat.clog 2 N * 2 ≤ counterWidth N := by
  unfold counterWidth
  nlinarith [Nat.zero_le (sampleSize * (Nat.clog 2 N + 1))]

theorem source_fits (N : ℕ) : N ≤ 2^counterWidth N :=
  (Nat.le_pow_clog (by decide) N).trans (Nat.pow_le_pow_right (by decide)
    (by have := counterWidth_lower N; omega))

theorem group_fits (hN : m ≤ N) (x : BitVec (Nat.clog 2 m)) :
    x.toNat ≤ 2^counterWidth N :=
  x.isLt.le.trans (Nat.pow_le_pow_right (by decide)
    (by have := Nat.clog_mono_right 2 hN; have := counterWidth_lower N; omega))

theorem counter_fits (hN : m ≤ N) (hs : s ≤ sampleSize) :
    m^s ≤ 2^counterWidth N := by
  refine (tuple_width m s).trans (Nat.pow_le_pow_right (by decide) ?_)
  rw [Nat.mul_comm]
  exact Nat.mul_le_mul (by omega : s ≤ sampleSize + 65)
    ((Nat.clog_mono_right 2 hN).trans (Nat.le_succ _))

theorem roundCap_fits (hN : m ≤ N) (hs : s ≤ sampleSize) :
    roundCap m s ≤ 2^counterWidth N := by
  have hc : 4 * (s+1) ≤ 2^64 :=
    (Nat.mul_le_mul_left 4 (Nat.succ_le_succ hs)).trans (by decide)
  have hw := (Nat.clog_mono_right 2 hN).trans (Nat.lt_two_pow_self.le)
  refine (Nat.mul_le_mul hc hw).trans ?_
  rw [← pow_add]
  exact Nat.pow_le_pow_right (by decide) (by have := counterWidth_lower N; omega)

theorem bitBudget_fits (hN : m ≤ N) (hs : s ≤ sampleSize) :
    bitBudget m s ≤ 2^counterWidth N := by
  have hc : 112 * (s+1) * s ≤ 2^64 :=
    (Nat.mul_le_mul (Nat.mul_le_mul_left 112 (Nat.succ_le_succ hs)) hs).trans (by decide)
  have hw := (Nat.clog_mono_right 2 hN).trans (Nat.lt_two_pow_self.le)
  calc
    _ = 112 * (s+1) * s * (Nat.clog 2 m)^2 := by unfold bitBudget roundCap; ring
    _ ≤ 2^64 * (2^Nat.clog 2 N)^2 := Nat.mul_le_mul hc (Nat.pow_le_pow_left hw _)
    _ ≤ _ := by rw [← pow_mul, ← pow_add]; exact Nat.pow_le_pow_right (by decide) (counterWidth_lower N)

theorem sampler_arithmetic_le (hN : m ≤ N) {x : ℕ} (hx : x ≤ 2^counterWidth N) :
    schoolbook x m ≤ wordPrice N :=
  schoolbook_le hx (hN.trans (source_fits N))

theorem group_length_le (hN : m ≤ N) : Nat.clog 2 m ≤ wordPrice N := by
  refine (Nat.clog_mono_right 2 hN).trans ?_
  exact le_trans (b := counterWidth N + 2) (by have := counterWidth_lower N; omega)
    (Nat.le_self_pow (by decide) _)

end KVReads.Halfspace.Sampling
