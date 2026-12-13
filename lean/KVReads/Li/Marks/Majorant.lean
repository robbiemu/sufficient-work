module

public import KVReads.Li.Marks.Run
public import KVReads.Li.Marks.Count

/-!
# A measurable bound on the complete receipt

The first term pays for a sparse pass. Each reached retry can afford two
full passes at the later precision. This covers the first failure, every
intermediate failure, and the eventual success.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.Li.Marks

open SharedMarks ChargedBits

noncomputable section

variable {m H p d : ℕ} {c : ℚ} {z : Seed m}
  {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

def startRate (m H p d : ℕ) : ℝ≥0∞ :=
  2048 * (H+1:ℝ≥0∞) * (base m H p:ℝ≥0∞)^d

def retryScale (m H : ℕ) : ℝ≥0∞ :=
  2 * 2048 * (H+1:ℝ≥0∞) * (m+1:ℝ≥0∞)^2

def price (m H p d r : ℕ) : ℝ≥0∞ :=
  ENNReal.ofReal (((base m H p:ℝ)+r)^d)

def retries (c : ℚ) (p d : ℕ) (box : Boxes m H) : Seed m → ℝ≥0∞ :=
  retryWork (bad c box) (price m H p d)

def majorant (c : ℚ) (p d : ℕ) (box : Boxes m H) (z : Seed m) : ℝ≥0∞ :=
  startRate m H p d * (1 + m * count c z) + retryScale m H * retries c p d box z

theorem retries_measurable (c : ℚ) (p d : ℕ) (box : Boxes m H) :
    Measurable (retries c p d box) :=
  Measurable.tsum fun r => measurable_const.indicator <|
    MeasurableSet.iInter fun i : Fin (r+1) => bad_measurable c box i.val

theorem majorant_measurable (hv : Valid c p cut box) (d : ℕ) :
    Measurable (majorant c p d box) :=
  (measurable_const.mul (measurable_const.add
    (measurable_const.mul (count_measurable m hv.positive hv.unit)))).add
    (measurable_const.mul (retries_measurable c p d box))

private theorem initial_le (hz : Coupled c z) (cut : Fin m → Fin H → ℝ) (p d : ℕ) :
    (charge m H p d 0 (target c cut z).proposals.card : ℝ≥0∞) ≤
      startRate m H p d * (1 + m * count c z) := by
  rw [count_target hz cut, charge, rate, startRate]
  push_cast
  gcongr
  unfold width base
  omega

theorem price_eq (m H p d r : ℕ) : price m H p d r = (width m H p (r+1) : ℝ≥0∞)^d := by
  rw [width_succ, price, ENNReal.ofReal_pow (by positivity), ENNReal.ofReal_add
    (by positivity) (by positivity), ENNReal.ofReal_natCast, ENNReal.ofReal_natCast, Nat.cast_add]

private theorem full_le (m H p d r : ℕ) :
    2 * (charge m H p d (r+1) m : ℝ≥0∞) ≤ retryScale m H * price m H p d r := by
  have h : 1 + (m:ℝ≥0∞)*m ≤ ((m:ℝ≥0∞)+1)^2 := by
    exact_mod_cast (show 1 + m*m ≤ (m+1)^2 by nlinarith)
  rw [price_eq, charge, rate, retryScale]
  push_cast
  apply (mul_le_mul_right (mul_le_mul_right h _) _).trans
  exact le_of_eq (by ring)

private theorem before_le {k : ℕ} (hf : ∀ j < k, z ∈ bad c box j) (p d : ℕ) :
    ((2 * ∑ i ∈ Finset.range k, charge m H p d (i+1) m : ℕ) : ℝ≥0∞) ≤
      retryScale m H * retries c p d box z := by
  unfold retries retryWork
  rw [Nat.cast_mul, Nat.cast_ofNat, Nat.cast_sum, Finset.mul_sum, ← ENNReal.tsum_mul_left]
  apply le_trans _ (sum_le_tsum (Finset.range k))
  refine Finset.sum_le_sum fun i hi => ?_
  have hmem : z ∈ retryEvent (bad c box) i :=
    mem_iInter.mpr fun j => hf j.val (j.isLt.trans_le (Finset.mem_range.mp hi))
  rw [Set.indicator_of_mem hmem]
  exact full_le _ _ _ _ _

theorem bill_le_majorant (hz : Coupled c z) (cut : Fin m → Fin H → ℝ)
    {k : ℕ} (hf : ∀ j < k, z ∈ bad c box j) (p d : ℕ) :
    (bill m H p d k (target c cut z).proposals.card : ℝ≥0∞) ≤ majorant c p d box z := by
  have hn : (target c cut z).proposals.card ≤ m := by
    simpa only [Fintype.card_fin] using Finset.card_le_univ (target c cut z).proposals
  apply (Nat.cast_le (α := ℝ≥0∞)).mpr (bill_le m H p d k _ hn) |>.trans
  rw [Nat.cast_add]
  exact add_le_add (initial_le hz cut p d) (before_le hf p d)

end

end KVReads.Li.Marks
