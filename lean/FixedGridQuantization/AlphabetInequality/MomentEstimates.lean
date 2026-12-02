module

public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Moment estimates for the unit-ternary rank-one alphabet inequality. -/

@[expose] public section

namespace FixedGridQuantization.AlphabetInequality

def deficitMoment (a b p q c : ℝ) : ℝ :=
  1 - 8 * a * b + 4 * p * q + 3 * c

theorem deficitMoment_nonneg_of_nonpos
    {a b p q c : ℝ} (hab : a * b ≤ 0) (hp : 0 ≤ p) (hq : 0 ≤ q) (hc : -√(p * q) ≤ c) :
    0 ≤ deficitMoment a b p q c := by
  let w := √(p * q)
  have hw : w ^ 2 = p * q := Real.sq_sqrt (mul_nonneg hp hq)
  unfold deficitMoment
  change -w ≤ c at hc
  nlinarith [sq_nonneg (w - 3 / 8)]

theorem deficitMoment_nonneg_of_small
    {a b p q c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hp : a ≤ p) (hq : b ≤ q)
    (hc : -√(p * q) ≤ c) (hA : 8 * a + 4 * p ≤ 3) (hB : 8 * b + 4 * q ≤ 3) :
    0 ≤ deficitMoment a b p q c := by
  let h := √(a * b)
  let w := √(p * q)
  have hh2 : h ^ 2 = a * b := Real.sq_sqrt (mul_nonneg ha hb)
  have hw2 : w ^ 2 = p * q := Real.sq_sqrt (mul_nonneg (ha.trans hp) (hb.trans hq))
  have hh : 0 ≤ h := Real.sqrt_nonneg _
  have hw : 0 ≤ w := Real.sqrt_nonneg _
  have hhw : h ≤ w := Real.sqrt_le_sqrt (mul_le_mul hp hq hb (ha.trans hp))
  have hCS : (8 * h + 4 * w) ^ 2 ≤ (8 * a + 4 * p) * (8 * b + 4 * q) := by
    let x := √a
    let y := √b
    let u := √p
    let v := √q
    have hx : x ^ 2 = a := Real.sq_sqrt ha
    have hy : y ^ 2 = b := Real.sq_sqrt hb
    have hu : u ^ 2 = p := Real.sq_sqrt (ha.trans hp)
    have hv : v ^ 2 = q := Real.sq_sqrt (hb.trans hq)
    have hxy : h = x * y := Real.sqrt_mul ha b
    have huv : w = u * v := Real.sqrt_mul (ha.trans hp) q
    rw [hxy, huv, ← hx, ← hy, ← hu, ← hv]
    nlinarith [sq_nonneg (x * v - y * u)]
  have hsum : 8 * h + 4 * w ≤ 3 := by
    apply (sq_le_sq₀ (by positivity) (by norm_num)).mp
    have hn : 0 ≤ 8 * b + 4 * q :=
      add_nonneg (mul_nonneg (by norm_num) hb) (mul_nonneg (by norm_num) (hb.trans hq))
    exact hCS.trans (by
      simpa only [pow_two] using mul_le_mul hA hB hn (by norm_num : (0 : ℝ) ≤ 3))
  change -w ≤ c at hc
  unfold deficitMoment
  by_cases hs : w ≤ 1 / 4
  · have hsq := pow_le_pow_left₀ hh hhw 2
    have hprod : 0 ≤ (1 - 4 * w) * (1 + w) := mul_nonneg (by linarith) (by positivity)
    nlinarith
  · have hle : h ≤ (3 - 4 * w) / 8 := by linarith
    have hsq := pow_le_pow_left₀ hh hle 2
    have hw' : (1 / 4 : ℝ) ^ 2 ≤ w ^ 2 :=
      pow_le_pow_left₀ (by norm_num) (le_of_not_ge hs) 2
    nlinarith

end FixedGridQuantization.AlphabetInequality
