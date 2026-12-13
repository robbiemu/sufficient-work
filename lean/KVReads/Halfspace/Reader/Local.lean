module

public import KVReads.Halfspace.Reader.Registers
public import KVReads.Halfspace.Tree.Wire

/-!
# The non-index part of the head bill

Reserve fixed packets for the header, query, scratch, output and control.
One packet covers a full vector update. The quadratic term in the probe
limit also pays for copying a growing trace, including repeated cutoffs.
The two data-dependent charges come from the actual coefficient and
conversion operations, with 4096 bits per elementary bit operation to
allow even three separate unstaged 128-byte transfers and the operation.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d b : ℕ}

theorem probes_le (n b : ℕ) : probes n b + 1 ≤ 100 * (queryBits n b + 1) := by
  unfold probes binCount queryBits
  omega

namespace Coefficient

private theorem scaled_cap (w : ℕ) : arithmeticCap (3*w) ≤ 32768*(w+1)^5 := by
  unfold arithmeticCap taylorCap
  linarith only [Nat.zero_le w, Nat.zero_le (w^2), Nat.zero_le (w^3),
    Nat.zero_le (w^4), Nat.zero_le (w^5)]

theorem cap_le (n b : ℕ) :
    arithmeticCap (frame (precision n)) ≤ 32768*(queryBits n b+1)^5 := by
  have h : frame (precision n) ≤ 3*queryBits n b := by unfold frame queryBits; omega
  refine le_trans ?_ (scaled_cap _)
  unfold arithmeticCap taylorCap
  gcongr

end Coefficient

theorem scan_price {v : ℝ} {ask : ℤ → Reply d}
    (hp : ProbesPaid n b v (issue ask n b)) :
    (issue ask n b).bins.coefficientWork ≤ 4194304 * (queryBits n b+1)^6 := by
  let p := precision n
  let a := (findPeak ask b).peak
  have ho := hp.occupied.trans hp.bins
  have hj : binCount p ≤ 128 * (queryBits n b + 1) := by
    unfold binCount queryBits p
    omega
  refine (Scan.coefficient_work ask a n p _ (le_refl (binCount p))).trans ?_
  refine (Nat.mul_le_mul (ho.trans hj) (Coefficient.cap_le n b)).trans_eq ?_
  ring

theorem conversion_price {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d}
    (ha : Answers s V ask) (hn : 0 < n) (hr : InRange s b) (hd : d ≤ 128)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    (issue ask n b).roundWork ≤ 262144 * (queryBits n b+1)^2 := by
  have h : n.size+precision n+564 ≤ 2*(queryBits n b+1) := by unfold queryBits; omega
  refine (issue_roundWork_le ha hn hr hv).trans ?_
  refine (Nat.mul_le_mul hd (Nat.mul_le_mul_left 404 (Nat.pow_le_pow_left h 2))).trans ?_
  rw [mul_pow, ← mul_assoc, ← mul_assoc]
  exact Nat.mul_le_mul_right _ (by decide)

/-- Fixed query and output packets, bounded loop control, vector operations
and complete traces. A wire packet of this width carries even the largest
of the accumulated work counters. -/
def control (n b : ℕ) :=
  8 * (probes n b+1)^2 * Wire.fixedCost (4*queryBits n b)

def controlConstant := 8*100^2 * (Wire.fixedConstant * 4^3)

theorem control_le (n b : ℕ) : control n b ≤ controlConstant * (queryBits n b+1)^5 := by
  have hw : 4*queryBits n b+1 ≤ 4*(queryBits n b+1) := by omega
  refine (Nat.mul_le_mul (Nat.mul_le_mul_left 8 (Nat.pow_le_pow_left (probes_le n b) 2))
    (Wire.fixedCost_le (le_refl (4*queryBits n b)))).trans ?_
  refine (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hw 3))).trans_eq ?_
  unfold controlConstant
  ring

namespace Receipt

/-- Work outside the adaptive calls, including every emitted coordinate. -/
def localWork (r : Receipt d) (n b : ℕ) :=
  control n b + 4096 * (r.bins.coefficientWork + r.roundWork)

/-- The two phases use a single call trace. The fee function is used
only to price that trace and is absent from the query implementation. -/
def work (r : Receipt d) (n b : ℕ) (fee : ℤ → ℕ) :=
  r.tally.cost fee + r.localWork n b

end Receipt

def localConstant := controlConstant + 4096 * (4194304 + 262144)

theorem local_bound {v : ℝ} {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d}
    (ha : Answers s V ask) (hn : 0 < n) (hr : InRange s b) (hd : d ≤ 128)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (hp : ProbesPaid n b v (issue ask n b)) :
    (issue ask n b).localWork n b ≤ localConstant * (queryBits n b+1)^6 := by
  have h : 0 < queryBits n b + 1 := Nat.succ_pos _
  have hc := (control_le n b).trans
    (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right h (by decide : 5 ≤ 6)))
  have hr' := (conversion_price ha hn hr hd hv).trans
    (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right h (by decide : 2 ≤ 6)))
  refine (Nat.add_le_add hc (Nat.mul_le_mul_left 4096
    (Nat.add_le_add (scan_price hp) hr'))).trans_eq ?_
  unfold localConstant
  ring

end KVReads.Halfspace
