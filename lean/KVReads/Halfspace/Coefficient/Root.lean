module

public import KVReads.SharedMarks.ChargedExpCost

/-!
# The paid square-root test

Use a half-open integer interval. The right end never passes the test.
Each iteration pays for the midpoint, square, product and comparison. The
mathematical square root appears only in the specification. The arithmetic
uses integer cross-products and has no real or integer root primitive.
-/

@[expose] public section

namespace KVReads.Halfspace.Coefficient

open SharedMarks.ChargedExp (schoolbook schoolbook_le)

/-- Payment for testing a proposed root of the quotient. -/
def trialCost (y d z : ℕ) : ℕ :=
  schoolbook z z + schoolbook (z^2) d + schoolbook (z^2*d) y

/-- Find the largest integer in [lo, lo + 2^k) whose square times d is at most y. -/
def floorRun (y d : ℕ) : ℕ → ℕ → ℕ × ℕ
  | 0, lo => (lo, 0)
  | k+1, lo =>
    let z := lo + 2^k
    let r := floorRun y d k (if z^2*d ≤ y then z else lo)
    (r.1, schoolbook lo (2^k) + trialCost y d z + r.2)

/-- One final test distinguishes an exact grid point from a strict lower endpoint. -/
def ceilingRun (x d : ℕ) : ℕ × ℕ :=
  let y := x^2
  let r := floorRun y d x.size 0
  (if r.1^2*d < y then r.1+1 else r.1,
    schoolbook x x + r.2 + trialCost y d r.1 + schoolbook r.1 1)

private theorem floor_exact {y d : ℕ} (hd : 0 < d) (k lo : ℕ)
    (hl : lo ≤ Nat.sqrt (y/d)) (hu : Nat.sqrt (y/d) < lo + 2^k) :
    (floorRun y d k lo).1 = Nat.sqrt (y/d) := by
  induction k generalizing lo with
  | zero => simp only [floorRun, pow_zero] at *; omega
  | succ k ih =>
    have ht (z : ℕ) : z^2 * d ≤ y ↔ z ≤ Nat.sqrt (y/d) := by
      rw [Nat.le_sqrt, Nat.le_div_iff_mul_le hd, sq]
    rw [pow_succ] at hu
    simp only [floorRun, ht]
    apply ih <;> split <;> omega

theorem ceilingRun_result (x : ℕ) {d : ℕ} (hd : 0 < d) :
    (ceilingRun x d).1 =
      let j := Nat.sqrt (x^2 / d)
      if j^2*d < x^2 then j+1 else j := by
  have hx : Nat.sqrt (x^2/d) ≤ x := by
    rw [← Nat.lt_succ_iff, Nat.sqrt_lt]
    exact (Nat.div_le_self _ _).trans_lt (by nlinarith)
  have hf := floor_exact (y := x^2) hd x.size 0 (Nat.zero_le _)
    (by simpa using hx.trans_lt (Nat.lt_size_self x))
  simp only [ceilingRun, hf]

private theorem trialCost_le {y z d w : ℕ} (hy : y ≤ 2^(w+w)) (hd : d ≤ 2^w)
    (hz : z ≤ 2^w) : trialCost y d z ≤ 3 * (3*w+2)^2 := by
  have h1 : 2^w ≤ 2^(3*w) := Nat.pow_le_pow_right (by decide) (by omega)
  have h2 : 2^(w+w) ≤ 2^(3*w) := Nat.pow_le_pow_right (by decide) (by omega)
  have hsq : z^2 ≤ 2^(w+w) := by rw [sq, pow_add]; exact Nat.mul_le_mul hz hz
  have hp : z^2*d ≤ 2^(3*w) := by
    rw [show 3*w = w+w+w by omega, pow_add]
    exact Nat.mul_le_mul hsq hd
  have ha := schoolbook_le (hz.trans h1) (hz.trans h1)
  have hb := schoolbook_le (hsq.trans h2) (hd.trans h1)
  have hc := schoolbook_le hp (hy.trans h2)
  unfold trialCost
  omega

private theorem floor_work {y d w : ℕ} (hy : y ≤ 2^(w+w)) (hd : d ≤ 2^w)
    (k lo : ℕ) (hu : lo + 2^k ≤ 2^w) :
    (floorRun y d k lo).1 ≤ 2^w ∧
    (floorRun y d k lo).2 ≤ k * (4 * (3*w+2)^2) := by
  induction k generalizing lo with
  | zero => simp only [floorRun, zero_mul, pow_zero] at *; omega
  | succ k ih =>
    rw [pow_succ] at hu
    have h : 2^w ≤ 2^(3*w) := Nat.pow_le_pow_right (by decide) (by omega)
    have ha := schoolbook_le ((show lo ≤ 2^w by omega).trans h)
      ((show 2^k ≤ 2^w by omega).trans h)
    have hb := trialCost_le (z := lo+2^k) hy hd (by omega)
    have hc := ih (if (lo+2^k)^2*d ≤ y then lo+2^k else lo) (by split <;> omega)
    rw [Nat.succ_mul k, floorRun]
    exact ⟨hc.1, by omega⟩

theorem ceilingRun_work {x d w : ℕ} (hx : x < 2^w) (hd : d ≤ 2^w) :
    (ceilingRun x d).2 ≤ (4*w+5) * (3*w+2)^2 := by
  have hy : x^2 ≤ 2^(w+w) := by rw [sq, pow_add]; exact Nat.mul_le_mul hx.le hx.le
  have he := Nat.size_le.mpr hx
  obtain ⟨hr, hw⟩ := floor_work hy hd x.size 0 (by
    simpa using Nat.pow_le_pow_right (by decide : 0 < 2) he)
  have h : 2^w ≤ 2^(3*w) := Nat.pow_le_pow_right (by decide) (by omega)
  have ha := schoolbook_le (hx.le.trans h) (hx.le.trans h)
  have hb := trialCost_le hy hd hr
  have hc := schoolbook_le (hr.trans h) (Nat.one_le_pow _ _ (by decide : 0 < 2))
  simp only [ceilingRun]
  nlinarith only [ha, hb, hc, hw, Nat.mul_le_mul_right (4 * (3*w+2)^2) he]

end KVReads.Halfspace.Coefficient
