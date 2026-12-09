module

public import KVReads.SharedMarks.ChargedReaderCost
public import KVReads.SharedMarks.ChargedCounts

/-!
# Charging a dense completion on the funded run

The cap trigger is an event of the actual run. A bound by the final
address-envelope count gives a length-uniform expected multiplier for a
dense pass through all original rows.
-/

@[expose] public section

open KVReads.Moments.Parity (FiniteBF16)
open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedReader

open ChargedAccuracy ChargedCounts ChargedDiscovery ChargedGrid ChargedRunCost

noncomputable section

def hasDense {Level Reply : Type*} : Run Level Reply → Bool
  | .finished => false
  | .overrun .. => true
  | .completed _ _ _ tail => hasDense tail

private theorem dense_cost_le_purchases {Level Reply : Type*} (run : Run Level Reply)
    (rows old : ℕ) (h : hasDense run = true) : rows ≤ keyPurchases rows old run := by
  induction run generalizing old with
  | finished => simp [hasDense] at h
  | overrun => simp [keyPurchases]
  | completed _ _ _ _ ih => exact ih _ h

variable {H κ : Type*} [Fintype H] [DecidableEq H] {n : ℕ}

def denseUsed (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16) (w : H → Fin n → ℝ)
    (k : ℕ) : Set (Fin n → ℝ) :=
  {u | hasDense (coupledRun p v w u k).1 = true}

theorem denseUsed_measurable (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) : MeasurableSet (denseUsed p v w k) :=
  measurable_runStatistic p v w k hasDense (measurableSet_singleton true)

theorem denseUsed_beyond_cap (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (hn : target p k ≤ n + 1) {u : Fin n → ℝ}
    (hu : u ∈ denseUsed p v w k) :
    addressCap (n + 1) (target p k) < finalCount (terminal (n + 1) (target p k)) u := by
  have hk := keyReads_le_rowBudget p v w k u hn
  have hd := dense_cost_le_purchases (coupledRun p v w u k).1 (n + 1) 0 hu
  let t := terminal (n + 1) (target p k)
  have hncard : finalCount t u ≤ n := by
    unfold finalCount
    simpa using (Set.ncard_le_ncard (Set.subset_univ (hitSet t u)) Set.finite_univ)
  by_contra! hcap
  have hc : ¬ addressCap (n + 1) (target p k) < finalCount t u := Nat.not_lt.mpr hcap
  simp only [keyReads, ite_eq_right (Nat.not_lt.mpr hn), rowBudget,
    Set.indicator_of_notMem (show u ∉ {v' | addressCap (n + 1) (target p k) <
      finalCount (terminal (n + 1) (target p k)) v'} from hc), add_zero] at hk
  exact (by
    have hnr : (finalCount t u : ℝ) ≤ n := by exact_mod_cast hncard
    have hdr : ((n + 1 : ℕ) : ℝ) ≤ (keyPurchases (n + 1) 0 (coupledRun p v w u k).1 : ℝ) :=
      Nat.cast_le.mpr hd
    push_cast at hk hdr
    linarith only [hk, hdr, hnr])

theorem denseUsed_measure (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (hK : 0 < target p k) (hn : target p k ≤ n + 1) :
    tapeLaw (Fin n) (denseUsed p v w k) ≤
      ENNReal.ofReal (1 / (((n + 1 : ℕ) : ℝ) + 1)^3) := by
  let t := terminal (n + 1) (target p k)
  have ht : (Fintype.card (Fin n) : ℝ) * (t : ℝ) ≤ 2 * target p k := by
    rw [Fintype.card_fin]
    refine (mul_le_mul_of_nonneg_right (show (n : ℝ) ≤ ((n + 1 : ℕ) : ℝ) by norm_cast; omega)
      t.2.1).trans ?_
    exact (terminal_bounds hK hn).2.le
  have hm := finalCount_cap (ι := Fin n) (n + 1) (target p k) t ht
  have hsub := measure_mono (μ := tapeLaw (Fin n))
    (s := denseUsed p v w k)
    (t := {u | addressCap (n + 1) (target p k) < finalCount t u})
    (fun _ => denseUsed_beyond_cap p v w k hn)
  exact hsub.trans <| by
    rw [← ENNReal.ofReal_toReal (measure_ne_top _ _)]
    exact ENNReal.ofReal_le_ofReal hm

theorem expected_denseCharge (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (hK : 0 < target p k) (hn : target p k ≤ n + 1)
    (perRow : ℝ≥0∞) :
    ∫⁻ u, (denseUsed p v w k).indicator (fun _ => ((n + 1 : ℕ) : ℝ≥0∞) * perRow) u
      ∂tapeLaw (Fin n) ≤ perRow := by
  rw [lintegral_indicator_const (denseUsed_measurable p v w k)]
  have hcap := denseUsed_measure p v w k hK hn
  let mass := ENNReal.ofReal (1 / (((n + 1 : ℕ) : ℝ) + 1)^3)
  have hm : ((n + 1 : ℕ) : ℝ≥0∞) * mass ≤ 1 := by
    unfold mass
    rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (by positivity)]
    apply ENNReal.ofReal_le_one.mpr
    rw [mul_one_div]
    apply (div_le_one (by positivity)).2
    have hx : (1 : ℝ) ≤ ((n + 1 : ℕ) : ℝ) + 1 := le_add_of_nonneg_left (by positivity)
    have hp : ((n + 1 : ℕ) : ℝ) + 1 ≤ (((n + 1 : ℕ) : ℝ) + 1)^3 := by
      simpa only [pow_one] using pow_le_pow_right₀ hx (show 1 ≤ 3 by decide)
    linarith
  calc
    _ ≤ ((n + 1 : ℕ) : ℝ≥0∞) * perRow * mass := mul_le_mul_right hcap _
    _ = ((n + 1 : ℕ) : ℝ≥0∞) * mass * perRow := by ac_rfl
    _ ≤ _ := mul_le_of_le_one_left bot_le hm

end
end KVReads.SharedMarks.ChargedReader
