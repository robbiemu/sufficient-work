module

public import KVReads.Halfspace.Sampling.Witness
public import Mathlib.Analysis.SpecialFunctions.Exp

/-! Fixed numerical constants for the writer's existence argument. Keeping
the powers symbolic avoids evaluating any exponentially large sample space. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

def sampleSize : ℕ := 2^27

private theorem union_constant {s t r : ℕ} (hs : s + t ≤ 2^28) (ht : t ≤ 258)
    (hr : 0 < r) (hfree : 8000 * r ≤ s - t) :
    ((s+t : ℕ) : ℝ)^t * (1 - (1:ℝ)/r)^(s-t) < 1/2 := by
  have hbase : ((s+t : ℕ) : ℝ) ≤ Real.exp 28 := by
    have htwo : 2 ≤ Real.exp 1 := by linarith only [Real.add_one_le_exp 1]
    calc
      _ ≤ (2:ℝ)^28 := by exact_mod_cast hs
      _ ≤ Real.exp 1 ^ 28 := pow_le_pow_left₀ (by norm_num) htwo _
      _ = _ := by rw [← Real.exp_nat_mul]; norm_num
  have hcount : ((s+t : ℕ) : ℝ)^t ≤ Real.exp 7224 := calc
    _ ≤ Real.exp 28 ^ t := pow_le_pow_left₀ (Nat.cast_nonneg _) hbase _
    _ ≤ _ := by
      rw [← Real.exp_nat_mul, Real.exp_le_exp]
      have h : (t:ℝ) ≤ 258 := by exact_mod_cast ht
      linarith
  have hmiss : (1 - (1:ℝ)/r)^(s-t) ≤ Real.exp (-8000) := calc
    _ ≤ Real.exp (-(1/(r:ℝ))) ^ (s-t) := by
      apply pow_le_pow_left₀ (miss_nonneg hr)
      linarith only [Real.add_one_le_exp (-(1/(r:ℝ)))]
    _ ≤ _ := by
      rw [← Real.exp_nat_mul, Real.exp_le_exp, mul_neg, neg_le_neg_iff, ← mul_div_assoc,
        mul_one, le_div_iff₀ (by positivity)]
      exact_mod_cast hfree
  refine (mul_le_mul hcount hmiss (pow_nonneg (miss_nonneg hr) _) (Real.exp_pos _).le).trans_lt ?_
  rw [← Real.exp_add, show (7224:ℝ) + -8000 = -776 by norm_num, Real.exp_neg, ← one_div]
  exact one_div_lt_one_div_of_lt (by norm_num) (by linarith only [Real.add_one_le_exp 776])

variable {m D : ℕ} {V : Type}

theorem union_bound_lt_half (hD : 0 < D) (hD' : D ≤ 129) :
    ((sampleSize + 2*D : ℕ) : ℝ) ^ (2*D) *
      (1 - 1 / ((2 * (D + 1).choose 2 : ℕ) : ℝ)) ^ (sampleSize - 2*D) < 1/2 := by
  have hr : 2 * (D + 1).choose 2 ≤ 16770 :=
    (Nat.mul_le_mul_left 2 (Nat.choose_le_choose 2 (show D+1 ≤ 130 by omega))).trans
      (by rw [Nat.choose_two_right])
  unfold sampleSize
  exact union_constant (by omega) (by omega) (pair_denominator_pos hD) (by omega)

/-- Independent uniform row indices with replacement pass with probability
strictly greater than one half for every admissible node dimension. -/
theorem reject_lt_half (hm : 0 < m) (hD : 0 < D) (hD' : D ≤ 129)
    (intersection : Basis D m → Option V) (sep : V → V → Fin m → Bool) :
    chance (fun ω : Draw m sampleSize => passes intersection sep ω = false) < 1/2 :=
  (reject_le hm hD sampleSize intersection sep).trans_lt (union_bound_lt_half hD hD')

/-- In particular, bounded exhaustive enumeration always has a witness. -/
theorem exists_passing (hm : 0 < m) (hD : 0 < D) (hD' : D ≤ 129)
    (intersection : Basis D m → Option V) (sep : V → V → Fin m → Bool) :
    ∃ ω : Draw m sampleSize, passes intersection sep ω = true := by
  have : Nonempty (Fin m) := ⟨⟨0, hm⟩⟩
  by_contra! h
  have hbad := reject_lt_half hm hD hD' intersection sep
  have ha : chance (fun ω : Draw m sampleSize => passes intersection sep ω = false) = 1 := by
    refine (chance_congr (Q := fun _ => True) ?_).trans chance_true
    intro ω
    simp [h ω]
  rw [ha] at hbad
  norm_num at hbad

end KVReads.Halfspace.Sampling
