module

public import LossGate.RoundTree

/-! Each loss leaf subtracts an exact decoded code dot from an ordinary
product, rounds that residual, and rounds its square. Nonnegative
binary additions then compute the center in units of 2^-532. -/

@[expose] public section

namespace LossGate.Radius

def square (v : Int) : Nat := v.natAbs * v.natAbs

/-- Scale integers have unit 2^-24. Their product times the signed code
dot has unit 2^-48, so a shift by 218 gives the common 2^-266 lattice. -/
structure Entry where
  dot : Dot
  codeDot : Int
  weightScale : Nat
  activationScale : Nat
  residual : Int
  roundedSquare : Nat

def Entry.decoded (e : Entry) : Int :=
  e.codeDot * e.weightScale * e.activationScale * 2^218

def Entry.ordinary (e : Entry) : Int := e.dot.value Factors.term - e.decoded
def Entry.original (e : Entry) : Int := e.dot.sum Factors.term - e.decoded

def RoundedNat (exact rounded : Nat) : Prop := gap rounded exact * 2^53 ≤ exact

def Entry.Local (w x k : Nat) (e : Entry) : Prop :=
  e.dot.count = k ∧ DotOK w x e.dot ∧ Rounded e.ordinary e.residual ∧
    RoundedNat (square e.residual) e.roundedSquare

abbrev Reduction := Tree Entry Nat

def Checked (w x k : Nat) (t : Reduction) : Prop :=
  t.Local Entry.roundedSquare (Entry.Local w x k) (fun a b z => RoundedNat (a+b) z)

def center (t : Reduction) : Nat := t.value Entry.roundedSquare
def nominal (t : Reduction) : Nat := t.sum (fun e => square e.ordinary)
def trueLoss (t : Reduction) : Nat := t.sum (fun e => square e.original)

/-- Difference of squares using magnitude of the second operand. -/
theorem squareGap (r s : Int) :
    gap (square r) (square s) ≤ gap r s * (2*s.natAbs + gap r s) := by
  change ((square r : Int) - (square s : Int)).natAbs ≤ _
  simp only [square, Int.natAbs_mul_self]
  rw [show r*r-s*s = (r-s)*(r+s) by grind, Int.natAbs_mul]
  apply Nat.mul_le_mul_left
  unfold gap; omega

private theorem squareRound {s r : Int} {q : Nat} (sub : Rounded s r)
    (sq : RoundedNat (square r) q) : gap q (square s) * 2^53 ≤ 7*square s := by
  have small : gap r s ≤ s.natAbs := Nat.le_trans (Nat.le_mul_of_pos_right _ (by decide)) sub
  have mag : r.natAbs ≤ 2*s.natAbs := by unfold gap at small; omega
  have roundedSq : square r ≤ 4*square s := by
    have h := Nat.mul_self_le_mul_self mag
    unfold square; grind
  have residualError : gap (square r) (square s) * 2^53 ≤ 3*square s := by
    calc
      _ ≤ (gap r s * (2*s.natAbs + gap r s)) * 2^53 := Nat.mul_le_mul_right _ (squareGap r s)
      _ = (gap r s * 2^53) * (2*s.natAbs + gap r s) := by grind
      _ ≤ s.natAbs * (3*s.natAbs) := Nat.mul_le_mul sub (by omega)
      _ = _ := by unfold square; grind
  have triangle : gap q (square s) ≤ gap q (square r) + gap (square r) (square s) := by
    unfold gap; omega
  calc
    _ ≤ gap q (square r) * 2^53 + gap (square r) (square s) * 2^53 := by
      simpa only [Nat.add_mul] using Nat.mul_le_mul_right (2^53) triangle
    _ ≤ 4*square s + 3*square s := Nat.add_le_add (Nat.le_trans sq roundedSq) residualError
    _ = _ := by grind

/-- A subtree with n leaves pays at most (2n+5) units of relative
roundoff. A leaf pays seven. Combining two nonempty subtrees leaves
two further units for the last addition. -/
private theorem mergeSquares {l r L R zl zr z : Nat} (hl : 0 < l) (hr : 0 < r)
    (size : l+r ≤ 2048)
    (left : gap zl L * 2^53 ≤ (2*l+5)*L) (right : gap zr R * 2^53 ≤ (2*r+5)*R)
    (step : RoundedNat (zl+zr) z) :
    gap z (L+R) * 2^53 ≤ (2*(l+r)+5)*(L+R) := by
  have weak {n a b : Nat} (h : gap a b * 2^53 ≤ (2*n+5)*b) (hn : n ≤ 2048) : a ≤ 2*b := by
    have hb := Nat.mul_le_mul_right b (show 2*n+5 ≤ 2^53 by omega)
    have e : gap a b ≤ b := Nat.le_of_mul_le_mul_right
      (Nat.le_trans h (by simpa only [Nat.mul_comm b] using hb)) (by decide)
    unfold gap at e; omega
  have lmag := weak left (by omega)
  have rmag := weak right (by omega)
  have charge : gap z (zl+zr) * 2^53 ≤ 2*(L+R) := Nat.le_trans step (by omega)
  have triangle : gap z (L+R) ≤ gap z (zl+zr) + gap zl L + gap zr R := by
    simpa only [Int.natCast_add] using addGap (z : Int) zl zr L R
  have lcoef := Nat.mul_le_mul_right L (show 2*l+5 ≤ 2*(l+r)+3 by omega)
  have rcoef := Nat.mul_le_mul_right R (show 2*r+5 ≤ 2*(l+r)+3 by omega)
  calc
    _ ≤ (gap z (zl+zr) + gap zl L + gap zr R) * 2^53 := Nat.mul_le_mul_right _ triangle
    _ ≤ _ := by grind

private theorem reductionInduction {w x k : Nat} (t : Reduction) (trace : Checked w x k t)
    (size : t.count ≤ 2048) :
    gap (center t) (nominal t) * 2^53 ≤ (2*t.count+5)*nominal t := by
  induction t with
  | leaf e => exact squareRound trace.2.2.1 trace.2.2.2
  | add l r _ ihl ihr =>
    obtain ⟨left, right, step⟩ := trace
    change l.count+r.count ≤ 2048 at size
    exact mergeSquares l.countPos r.countPos size (ihl left (by omega)) (ihr right (by omega)) step

/-- Convert the exact-norm relative bound to the center-based shift used
by the worker. This also covers a zero center. -/
theorem reductionBound {w x k : Nat} (t : Reduction) (trace : Checked w x k t)
    (size : t.count ≤ 2048) : gap (center t) (nominal t) ≤ ceilShift (center t) 39 := by
  have h := reductionInduction t trace size
  have cap := Nat.mul_le_mul_right (nominal t) (show 2*t.count+5 ≤ 8192 by omega)
  have e : gap (center t) (nominal t) * 2^40 ≤ nominal t := by
    apply Nat.le_of_mul_le_mul_right (c := 8192) _ (by decide)
    rw [Nat.mul_assoc, show 2^40 * 8192 = 2^53 by decide, Nat.mul_comm (nominal t)]
    exact Nat.le_trans h cap
  have back : nominal t ≤ center t + gap (center t) (nominal t) := by unfold gap; omega
  apply leCeilShift
  let d := gap (center t) (nominal t)
  apply Nat.le_of_add_le_add_right (b := d)
  calc
    d * 2^39 + d ≤ d * 2^39 + d * 2^39 := Nat.add_le_add_left (Nat.le_mul_of_pos_right _ (by decide)) _
    _ = d * 2^40 := by rw [← Nat.mul_add]
    _ ≤ center t + d := Nat.le_trans e back

end LossGate.Radius
