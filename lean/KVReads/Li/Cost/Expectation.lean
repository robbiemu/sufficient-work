module

public import KVReads.Li.Cost.Bound

/-! # The expected bill for the whole grid

The bound is a measurable majorant of the very same eventual receipt.
No measurable choice of stopping times or of a successful receipt is
needed. Failure of an individual attempt is included in discovery. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li.Cost

open Finset
open SharedMarks.ChargedBits (geometricMoment)

variable {B m H b : ℕ}

noncomputable def capTotal (p : Plan B m H) : ℝ :=
  ∑ j, (caps p.summary p.grid m j:ℝ)

theorem sampleLimit_eq (w : ℕ) (p : Plan B m H) :
    expectedDiscovery m w p.summary p.grid = sampleLimit B m H w (capTotal p) := by
  unfold expectedDiscovery Marks.limit sampleLimit capTotal
  rw [← mul_sum, sum_add_distrib, sum_add_distrib, ← mul_sum, sum_const, sum_const,
    card_univ, Fintype.card_fin, nsmul_eq_mul, nsmul_eq_mul]
  ring

noncomputable def upper (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (f : Policy H) (p : Plan B m H) (z : Seeds B m) : ℝ≥0∞ :=
  let w := tariffBits B m H b f.bits
  (indexWork db Q p.searches:ℝ≥0∞) + (overhead H w:ℝ≥0∞) *
    (((B + (addresses R).card + 1:ℕ):ℝ≥0∞) +
      discovery (scores (source db) Q) p.summary p.grid w z)

theorem monotone {C C' : ℝ} {W W' : ℕ} (hC : C ≤ C') (hW : W ≤ W') (B m H b e : ℕ) :
    limit B m H b e W C ≤ limit B m H b e W' C' := by
  dsimp only [limit, sampleLimit]
  gcongr

variable [NeZero B] [NeZero m] {db : Cache b B m} {Q : Queries H}
  {f : Policy H} {p : Plan B m H} {z : Seeds B m} {r : Reports B m H}

theorem dominates (hp : Ready db Q f p) (hr : Matched (scores (source db) Q) p.summary p.grid z r)
    (he : (samplingFee r:ℝ≥0∞) ≤ discovery (scores (source db) Q) p.summary p.grid
      (tariffBits B m H b f.bits) z) (R : Window B m) (V : Values B m) :
    let result := finish (scores (source db) Q) R V (tariffBits B m H b f.bits) p r
    (work db Q R f result:ℝ≥0∞) ≤ upper db Q R f p z := by
  dsimp only [work, upper]
  rw [Nat.cast_add]
  apply add_le_add (le_refl _)
  apply (Nat.cast_le (α := ℝ≥0∞) |>.mpr (charged hp hr R V)).trans
  rw [Nat.cast_mul, Nat.cast_add]
  exact mul_le_mul_right (add_le_add le_rfl he) _

variable [NeZero H]

theorem upper_measurable (hp : Ready db Q f p) (R : Window B m) :
    Measurable (upper db Q R f p) := by
  have hm := discovery_measurable hp.sound hp.valid (precision_le B m H b f.bits)
  exact measurable_const.add (measurable_const.mul (measurable_const.add hm))

theorem expected (hp : Ready db Q f p) (R : Window B m) :
    (∫⁻ z, upper db Q R f p z ∂law B m) ≤
      ENNReal.ofReal (limit B m H b f.bits (addresses R).card (capTotal p)) := by
  let w := tariffBits B m H b f.bits
  let T := B + (addresses R).card + 1
  let D := discovery (scores (source db) Q) p.summary p.grid w
  have hm : Measurable D :=
    discovery_measurable hp.sound hp.valid (precision_le B m H b f.bits)
  have he := discovery_expectation hp.sound hp.valid (precision_le B m H b f.bits)
  have hn : 0 ≤ Index.queryLimit H m b := by
    have := Index.queryConstant_nonneg H
    unfold Index.queryLimit
    positivity
  have ht := ENNReal.ofReal_le_ofReal hp.bought.bill
  rw [ENNReal.ofReal_natCast] at ht
  have hu : 0 ≤ (T:ℝ) := by positivity
  have hd := expectedDiscovery_nonneg m w p.summary p.grid
  change (∫⁻ z, (indexWork db Q p.searches:ℝ≥0∞) +
    (overhead H w:ℝ≥0∞) * ((T:ℝ≥0∞) + D z) ∂law B m) ≤ _
  rw [lintegral_add_left measurable_const, lintegral_const_mul (f := fun z => (T:ℝ≥0∞) + D z) _
    (measurable_const.add hm), lintegral_add_left measurable_const,
    lintegral_const, lintegral_const, measure_univ, mul_one, mul_one]
  have hw : limit B m H b f.bits (addresses R).card (capTotal p) =
      (B:ℝ)*Index.queryLimit H m b + (overhead H w:ℝ) *
        ((T:ℝ) + expectedDiscovery m w p.summary p.grid) := by
    rw [sampleLimit_eq]
    simp only [limit, w, T, Nat.cast_add, Nat.cast_one]
  rw [hw, ENNReal.ofReal_add (by positivity) (by positivity),
    ENNReal.ofReal_mul (Nat.cast_nonneg (overhead H w)), ENNReal.ofReal_add hu hd,
    ENNReal.ofReal_natCast, ENNReal.ofReal_natCast]
  exact add_le_add ht (mul_le_mul_right (add_le_add le_rfl he) _)

end KVReads.Li.Cost
