module

public import WalshSigns.Scan.Outer.Rounding
import Mathlib.Data.Nat.Log
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! # Integer thresholds by doubling and comparisons

An exact-real register can also hold a natural threshold. Start with stride
one and double it until it exceeds the input. On the return path try adding
each saved stride, keeping it on equality. Fuel is a safety bound on the
recursion. The work proof uses the input's magnitude, independently of the
amount of unused fuel.
-/

@[expose] public section

namespace WalshSigns.Scan.Outer

/-- Search on magnitudes up to `N`, with at most `N.log2 + 1` binary positions. -/
def searchCost (N : ℕ) : ℕ := 32 * (N.log2 + 1 + 1)

namespace Search

structure Result (α : Type) where
  value : α
  work : ℕ

section Algorithm

variable {R : Type} [Ring R] [LinearOrder R]

/-- A stop charges for the tests and return. Each nonterminal step charges
for the tests, doubling and decrement, stack slots, trial addition, comparison
and the chosen return value. -/
def digits (x : R) : ℕ → ℕ → Result ℕ
  | 0, _ => ⟨0, 4⟩
  | n + 1, q =>
    if x < (q : R) then ⟨0, 4⟩
    else
      let prev := digits x n (q + q)
      let candidate := prev.value + q
      ⟨if (candidate : R) ≤ x then candidate else prev.value, prev.work + 16⟩

def floor (P : ℕ) (x : R) : Result ℕ := digits x P 1

def ceil (P : ℕ) (x : R) : Result ℕ :=
  let a := floor P x
  ⟨if x ≤ (a.value : R) then a.value else a.value + 1, a.work + 4⟩

def towardZero (P : ℕ) (x : R) : Result ℤ :=
  let a := floor P (if x < 0 then -x else x)
  ⟨if x < 0 then -(a.value : ℤ) else a.value, a.work + 6⟩

end Algorithm

noncomputable section

variable {P : ℕ} {x : ℝ}

private theorem doubled {x : ℝ} {n q : ℕ} (h : x < (q : ℝ) * 2 ^ (n + 1)) :
    x < ((q + q : ℕ) : ℝ) * 2 ^ n := by
  rw [Nat.cast_add]
  rw [pow_succ] at h
  linarith only [h]

theorem digits_spec (hx : 0 ≤ x) (n q : ℕ) (hb : x < (q : ℝ) * 2 ^ n) :
    ((digits x n q).value : ℝ) ≤ x ∧ x < ((digits x n q).value : ℝ) + q := by
  induction n generalizing q with
  | zero => simpa [digits, hx] using hb
  | succ n ih =>
    rw [digits]
    split
    next h => simpa [hx] using h
    next =>
      obtain ⟨hl, hu⟩ := ih (q + q) (doubled hb)
      rw [Nat.cast_add] at hu
      dsimp only
      split
      next h => exact ⟨h, by rw [Nat.cast_add]; linarith only [hu]⟩
      next h =>
        rw [Nat.cast_add] at h
        exact ⟨hl, lt_of_not_ge h⟩

theorem digits_work (n q : ℕ) (hb : x < (q : ℝ) * 2 ^ P) :
    (digits x n q).work ≤ 16 * P + 4 := by
  induction P generalizing n q with
  | zero =>
    have h : x < (q : ℝ) := by simpa using hb
    cases n <;> simp [digits, h]
  | succ P ih =>
    cases n with
    | zero => simp [digits]
    | succ n =>
      rw [digits]
      split
      · simp
      · have h := ih n (q + q) (doubled hb)
        dsimp only
        omega

theorem floor_spec (hx : 0 ≤ x) (hb : x < 2 ^ P) :
    (floor P x).value = ⌊x⌋₊ ∧ (floor P x).work ≤ 32 * (P + 1) := by
  have hu : x < ((1 : ℕ) : ℝ) * 2 ^ P := by simpa using hb
  have hw := digits_work P 1 hu
  unfold floor
  exact ⟨((Nat.floor_eq_iff hx).mpr (by simpa using digits_spec hx P 1 hu)).symm, by omega⟩

theorem ceil_work (n : ℕ) (hb : x < 2 ^ P) :
    (ceil n x).work ≤ 32 * (P + 1) := by
  have hw := digits_work n 1 (P := P) (x := x) (by simpa using hb)
  change (digits x n 1).work + 4 ≤ _
  omega

theorem ceil_spec (hx : 0 ≤ x) (hb : x < 2 ^ P) :
    (ceil P x).value = ⌈x⌉₊ ∧ (ceil P x).work ≤ 32 * (P + 1) := by
  refine ⟨?_, ceil_work P hb⟩
  simp only [ceil, (floor_spec hx hb).1]
  split
  next h => exact le_antisymm (Nat.floor_le_ceil _) (Nat.ceil_le.mpr h)
  next h =>
    exact le_antisymm (Nat.add_one_le_ceil_iff.mpr (lt_of_not_ge h))
      (Nat.ceil_le_floor_add_one _)

private theorem signed_value (hb : |x| < 2 ^ P) :
    (towardZero P x).value = truncate x := by
  have ha : (if x < 0 then -x else x) = |x| := by
    split
    · exact (abs_of_neg ‹x < 0›).symm
    · exact (abs_of_nonneg (le_of_not_gt ‹¬ x < 0›)).symm
  simp only [towardZero, ha, (floor_spec (abs_nonneg x) hb).1, truncate]

theorem signed_work (n : ℕ) (hb : |x| < 2 ^ P) :
    (towardZero n x).work ≤ 32 * (P + 1) := by
  have hw := digits_work n 1 (P := P) (x := |x|) (by simpa using hb)
  change (digits (if x < 0 then -x else x) n 1).work + 6 ≤ _
  split
  next h => rw [abs_of_neg h] at hw; omega
  next h => rw [abs_of_nonneg (le_of_not_gt h)] at hw; omega

theorem towardZero_spec (hb : |x| < 2 ^ P) :
    (towardZero P x).value = truncate x ∧ (towardZero P x).work ≤ 32 * (P + 1) :=
  ⟨signed_value hb, signed_work P hb⟩

/-- An integer magnitude bound itself suffices as fuel. Its logarithm is
used only in the proof of the work bound. -/
theorem fuel {N : ℕ} (h : x ≤ (N : ℝ)) : x < 2 ^ N :=
  h.trans_lt (by exact_mod_cast Nat.lt_two_pow_self (n := N))

theorem bounded_spec {N : ℕ} (h : |x| ≤ (N : ℝ)) :
    (towardZero N x).value = truncate x ∧ (towardZero N x).work ≤ searchCost N := by
  have hbits : N < 2 ^ (N.log2 + 1) := by
    rw [Nat.log2_eq_log_two]
    exact Nat.lt_pow_succ_log_self (by decide) _
  exact ⟨signed_value (fuel h), signed_work N
    (h.trans_lt (by exact_mod_cast hbits : (N : ℝ) < 2 ^ (N.log2 + 1)))⟩

def quantize (Q C : ℕ) (x : ℝ) : Result ℤ := towardZero (Q * C) (Q * x)

theorem quantize_spec {Q C : ℕ} (hx : |x| ≤ (C : ℝ)) :
    (quantize Q C x).value = numerator Q x ∧ (quantize Q C x).work ≤ searchCost (Q * C) := by
  apply bounded_spec
  rw [abs_mul, abs_of_nonneg (Nat.cast_nonneg Q), Nat.cast_mul]
  exact mul_le_mul_of_nonneg_left hx (Nat.cast_nonneg _)

end

/-- Exact comparisons exercise a tie on a power of two, the zero-width stop,
and truncation toward zero on a negative, nonintegral input. -/
theorem threshold_examples :
    (floor 3 (4 : ℚ)).value = 4 ∧ (ceil 3 (4 : ℚ)).value = 4 ∧
    (ceil 0 (0 : ℚ)).value = 0 ∧ (towardZero 3 (-9 / 2 : ℚ)).value = -4 := by
  norm_num [floor, ceil, towardZero, digits]

end Search
end WalshSigns.Scan.Outer
