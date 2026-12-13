module

public import KVReads.Halfspace.Coefficient.Work

/-!
# Executing the coefficient with its charge

The fixed setup charge pays for forming powers of two, the cutoff, tests,
and reduced integer operands. The nonlinear stages return their charges.
The coefficient exposed by the bin loop is the first field of this run.
-/

@[expose] public section

namespace KVReads.Halfspace.Coefficient

open SharedMarks.ChargedExp (schoolbook schoolbook_le)

def frame (p : ℕ) := 3*p + 540

theorem steps_le (p : ℕ) : steps p ≤ 2*p := Nat.size_le.mpr Nat.lt_two_pow_self

theorem bits_lt (p : ℕ) : bits p + 1 ≤ frame p := by
  unfold bits frame
  have := steps_le p
  omega

/-- Every right endpoint the scanner can request fits the setup width. -/
theorem edge_lt {p j : ℕ} (hj : j ≤ binCount p) : edge j < 2^(p+271) := by
  have hj' : j ≤ 2^(7+p) := by
    rw [pow_add]
    exact hj.trans (Nat.mul_le_mul (by decide : 96 ≤ 2^7) Nat.lt_two_pow_self.le)
  calc
    edge j ≤ 2^(7+p) * 2^263 := Nat.mul_le_mul_right _ hj'
    _ < 2^(p+271) := by
      rw [← pow_add]
      exact Nat.pow_lt_pow_right (by decide) (by omega)

theorem cutoff_le (p : ℕ) : 12*p*dotUnit ≤ 2^(p+270) := by
  rw [show p+270 = 4+p+266 by omega, pow_add, pow_add]
  exact Nat.mul_le_mul (Nat.mul_le_mul (by decide) Nat.lt_two_pow_self.le) le_rfl

private theorem root_input {a p : ℕ} (ha : a < 12*p*dotUnit) :
    a * 2^(p+3) < 2^frame p := by
  have h := Nat.mul_lt_mul_of_pos_right (ha.trans_le (cutoff_le p)) (by positivity : 0 < 2^(p+3))
  rw [← pow_add] at h
  exact h.trans_le (Nat.pow_le_pow_right (by decide) (by unfold frame; omega))

set_option exponentiation.threshold 539 in
private theorem divisor_le (p : ℕ) : 128 * dotUnit^2 ≤ 2^frame p := by
  rw [show 128 = (2:ℕ)^7 by decide, dotUnit, ← pow_mul, ← pow_add]
  exact Nat.pow_le_pow_right (by decide) (by unfold frame; omega)

/-- A fixed allocation for at most sixteen integer operations on the setup frame. -/
def setupCost (a p : ℕ) := 16 * (max a.size (frame p) + 2)^2

def core (a p : ℕ) : ℕ × ℕ :=
  let root := ceilingRun (a*2^(p+3)) (128*dotUnit^2)
  let b := bits p
  let s := polynomial root.1 b
  let u := squareRun (down s b) b (steps p)
  (truncate u.1 p, root.2 + downCost s b + u.2 + schoolbook u.1 (2^(steps p+3)))

def run (a p : ℕ) : ℕ × ℕ :=
  if a = 0 then (2^p, setupCost a p)
  else if 12*p*dotUnit ≤ a then (0, setupCost a p)
  else
    let r := core a p
    (r.1, setupCost a p + r.2)

theorem run_result (a p : ℕ) : (run a p).1 = slow a p := by
  unfold run slow
  split
  · rfl
  split
  · rfl
  simp only [core, squareRun_result]
  rfl

/-- A polynomial in the frame width, independent of the occupied bin. -/
def arithmeticCap (w : ℕ) : ℕ :=
  16*(w+2)^2 + ((4*w+5)*(3*w+2)^2 + taylorCap w + w*(2*(2*w+2)^2) + (w+2)^2)

private theorem setup_eq {a p : ℕ} (ha : a < 2^frame p) :
    setupCost a p = 16 * (frame p + 2)^2 := by
  rw [setupCost, max_eq_right (Nat.size_le.mpr ha)]

private theorem core_le {a p : ℕ} (ha : a < 12*p*dotUnit) :
    setupCost a p + (core a p).2 ≤ arithmeticCap (frame p) := by
  have hb := bits_lt p
  have rt := ceilingRun_work (root_input ha) (divisor_le p)
  have poly := downCost_le hb (reduced_bounds ha).2.2
  obtain ⟨hu, hs⟩ := squareRun_work (initial_le ha) (steps p)
  have hsteps : steps p ≤ frame p := by unfold bits at hb; omega
  have hshift : steps p + 3 ≤ frame p := by unfold bits at hb; omega
  have hs' : (squareRun (initial a p) (bits p) (steps p)).2 ≤
      frame p * (2*(2*frame p+2)^2) := by
    apply hs.trans
    have : bits p ≤ frame p := by omega
    gcongr
  have hd := schoolbook_le
    (hu.trans (Nat.pow_le_pow_right (by decide) (show bits p ≤ frame p by omega)))
    (Nat.pow_le_pow_right (by decide : 0 < 2) hshift)
  have h := ha.trans_le ((cutoff_le p).trans (Nat.pow_le_pow_right
    (by decide) (show p+270 ≤ frame p by unfold frame; omega)))
  rw [setup_eq h]
  exact Nat.add_le_add le_rfl (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add rt poly) hs') hd)

theorem run_work {a p : ℕ} (ha : a < 2^frame p) : (run a p).2 ≤ arithmeticCap (frame p) := by
  have h : setupCost a p ≤ arithmeticCap (frame p) := (setup_eq ha).trans_le (Nat.le_add_right ..)
  unfold run
  split
  · exact h
  split
  · exact h
  exact core_le (lt_of_not_ge ‹_›)

end KVReads.Halfspace.Coefficient

namespace KVReads.Halfspace

def binRun (j p : ℕ) : ℕ × ℕ := Coefficient.run (edge (j+1)) p

theorem binRun_result (j p : ℕ) : (binRun j p).1 = binWeight j p :=
  Coefficient.run_result _ _

theorem binRun_work {j p : ℕ} (hj : j < binCount p) :
    (binRun j p).2 ≤ Coefficient.arithmeticCap (Coefficient.frame p) := by
  refine Coefficient.run_work ((Coefficient.edge_lt hj).trans_le ?_)
  exact Nat.pow_le_pow_right (by decide) (by unfold Coefficient.frame; omega)

end KVReads.Halfspace
