module

public import KVReads.Halfspace.Geometry.Systems
public import Mathlib.Data.Nat.Log
public import Mathlib.Data.Rat.Lemmas

/-!
# Canonical rational widths

Both numerator magnitude and positive denominator are charged. `Fits b x`
allows the endpoint 2^b, so a packet needs b+1 magnitude bits per field
and a sign. Bounds apply to the normalized values returned by the exact
operations, including after cancellation. The product and sum lemmas work
for every subset, hence also for intermediate folds in any order.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

def height (x : ℚ) : ℕ := max x.num.natAbs.log2 x.den.log2

structure Fits (b : ℕ) (x : ℚ) : Prop where
  num : x.num.natAbs ≤ 2^b
  den : x.den ≤ 2^b

theorem log_le {n b : ℕ} (h : n ≤ 2^b) : n.log2 ≤ b := by
  rw [Nat.log2_eq_log_two]
  exact (Nat.log_mono_right h).trans_eq (by rw [← Nat.log2_eq_log_two, Nat.log2_two_pow])

theorem fits_height (x : ℚ) : Fits (height x + 1) x := by
  refine ⟨Nat.lt_log2_self.le.trans (Nat.pow_le_pow_right (by decide) ?_),
    Nat.lt_log2_self.le.trans (Nat.pow_le_pow_right (by decide) ?_)⟩
  · exact Nat.add_le_add_right (le_max_left _ _) _
  · exact Nat.add_le_add_right (le_max_right _ _) _

namespace Fits

variable {b c : ℕ} {x y : ℚ}

theorem height_le (hx : Fits b x) : height x ≤ b :=
  max_le (log_le hx.num) (log_le hx.den)

theorem mono (hx : Fits b x) (h : b ≤ c) : Fits c x :=
  ⟨hx.num.trans (Nat.pow_le_pow_right (by decide) h),
   hx.den.trans (Nat.pow_le_pow_right (by decide) h)⟩

theorem zero (b : ℕ) : Fits b 0 := by
  constructor <;> simp [Nat.one_le_pow b 2 (by decide)]

theorem one (b : ℕ) : Fits b 1 := by
  constructor <;> simp [Nat.one_le_pow b 2 (by decide)]

theorem intCast {z : ℤ} (hz : z.natAbs ≤ 2^b) : Fits b (z : ℚ) := by
  rw [← Rat.num_intCast z] at hz
  exact ⟨hz, by rw [Rat.den_intCast]; exact Nat.one_le_pow b 2 (by decide)⟩

theorem neg (hx : Fits b x) : Fits b (-x) := by
  constructor
  · rw [Rat.neg_num, Int.natAbs_neg]
    exact hx.num
  · rw [Rat.neg_den]
    exact hx.den

theorem abs (hx : Fits b x) : Fits b |x| := by
  rcases le_total x 0 with h | h
  · rw [abs_of_nonpos h]; exact hx.neg
  · rw [abs_of_nonneg h]; exact hx

theorem inv (hx : Fits b x) : Fits b x⁻¹ := by
  constructor
  · rw [Rat.num_inv, Int.natAbs_mul, Int.natAbs_sign, Int.natAbs_natCast]
    split
    · simp
    · simpa using hx.den
  · rw [Rat.den_inv]
    split
    · exact Nat.one_le_pow b 2 (by decide)
    · exact hx.num

private theorem reduce_le (z : ℤ) (d : ℕ) :
    (z / (z.natAbs.gcd d : ℕ)).natAbs ≤ z.natAbs := by
  have hd : (z.natAbs.gcd d : ℤ) ∣ z := Int.natCast_dvd.mpr (Nat.gcd_dvd_left _ _)
  rw [Int.natAbs_ediv, ite_eq_left (.inr (.inr hd)), Nat.add_zero]
  exact Nat.div_le_self _ _

theorem mul (hx : Fits b x) (hy : Fits c y) : Fits (b + c) (x * y) := by
  constructor
  · rw [Rat.num_mul, pow_add]
    apply (reduce_le _ _).trans
    rw [Int.natAbs_mul]
    exact Nat.mul_le_mul hx.num hy.num
  · rw [Rat.den_mul, pow_add]
    exact (Nat.div_le_self _ _).trans (Nat.mul_le_mul hx.den hy.den)

theorem add (hx : Fits b x) (hy : Fits c y) : Fits (b + c + 1) (x + y) := by
  constructor
  · rw [Rat.num_add, pow_succ, pow_add, Nat.mul_two]
    apply (reduce_le _ _).trans
    apply (Int.natAbs_add_le _ _).trans
    rw [Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_natCast, Int.natAbs_natCast]
    exact Nat.add_le_add (Nat.mul_le_mul hx.num hy.den)
      ((Nat.mul_le_mul hy.num hx.den).trans_eq (Nat.mul_comm _ _))
  · rw [Rat.den_add]
    refine (Nat.div_le_self _ _).trans ?_
    exact ((Nat.mul_le_mul hx.den hy.den).trans_eq (pow_add _ _ _).symm).trans
      (Nat.pow_le_pow_right (by decide) (Nat.le_succ _))

variable {ι : Type} {f : ι → ℚ} {s : Finset ι}

theorem prod (hf : ∀ i ∈ s, Fits b (f i)) : Fits (s.card * b) (∏ i ∈ s, f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => rw [prod_empty]; exact one _
  | @insert i s hi ih =>
    rw [prod_insert hi, card_insert_of_notMem hi, Nat.succ_mul, add_comm]
    exact (hf i (mem_insert_self _ _)).mul (ih fun j hj => hf j (mem_insert_of_mem hj))

theorem sum (hf : ∀ i ∈ s, Fits b (f i)) : Fits (s.card * (b+1)) (∑ i ∈ s, f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => rw [sum_empty]; exact zero _
  | @insert i s hi ih =>
    rw [sum_insert hi, card_insert_of_notMem hi, Nat.succ_mul]
    apply ((hf i (mem_insert_self _ _)).add (ih fun j hj => hf j (mem_insert_of_mem hj))).mono
    omega

end Fits

end KVReads.Halfspace.Geometry
