module

public import LossGate.LossReduction

/-! A cell's true loss differs from its rounded-dot norm by a term
linear in the sum of absolute residuals and a quadratic term. Discrete
Cauchy–Schwarz bounds the former from the center alone. -/

@[expose] public section

namespace LossGate.Radius

def magnitude (t : Reduction) : Nat := t.sum (fun e => e.ordinary.natAbs)

private theorem twiceProduct (a b : Nat) : 2*a*b ≤ a*a+b*b := by
  rcases Nat.le_total a b with h | h
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    grind
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    grind

private theorem scalarSum (a : Nat) (t : Reduction) :
    2*a*magnitude t ≤ t.count*a*a + nominal t := by
  induction t with
  | leaf e => simpa [magnitude, nominal, square, Tree.count, Tree.sum] using twiceProduct a e.ordinary.natAbs
  | add l r _ ihl ihr =>
    change 2*a*(magnitude l + magnitude r) ≤ (l.count+r.count)*a*a + (nominal l+nominal r)
    grind

/-- Sum 2 a b ≤ a² + b² over every ordered pair of leaves. -/
theorem cauchy (t : Reduction) : magnitude t * magnitude t ≤ t.count * nominal t := by
  have pairBound (s : Reduction) :
      2*magnitude s*magnitude t ≤ t.count*nominal s + s.count*nominal t := by
    induction s with
    | leaf e =>
      have h := scalarSum e.ordinary.natAbs t
      simpa [magnitude, nominal, square, Tree.count, Tree.sum, Nat.mul_assoc] using h
    | add l r _ ihl ihr =>
      change 2*(magnitude l + magnitude r)*magnitude t ≤
        t.count*(nominal l+nominal r) + (l.count+r.count)*nominal t
      grind
  have h := pairBound t
  grind

private theorem perturbation {w x k : Nat} (t : Reduction) (trace : Checked w x k t)
    (width : k ≤ 18944) :
    gap (trueLoss t) (nominal t) ≤
      2*dotRadius w x k*magnitude t + t.count*dotRadius w x k*dotRadius w x k := by
  let d := dotRadius w x k
  induction t with
  | leaf e =>
    obtain ⟨len, inputs, _, _⟩ := trace
    have rounded := dotBound e.dot inputs (len ▸ width)
    rw [len] at rounded
    have point : gap e.original e.ordinary ≤ d := by
      unfold Entry.original Entry.ordinary gap
      unfold gap at rounded
      omega
    have sq := squareGap e.original e.ordinary
    have bound := Nat.mul_le_mul point (Nat.add_le_add_left point (2*e.ordinary.natAbs))
    change gap (square e.original) (square e.ordinary) ≤ 2*d*e.ordinary.natAbs + 1*d*d
    grind
  | add l r _ ihl ihr =>
    obtain ⟨left, right, _⟩ := trace
    have hl := ihl left
    have hr := ihr right
    have tri : gap (trueLoss l + trueLoss r) (nominal l + nominal r) ≤
        gap (trueLoss l) (nominal l) + gap (trueLoss r) (nominal r) := by unfold gap; omega
    change gap (trueLoss l + trueLoss r) (nominal l + nominal r) ≤
      2*d*(magnitude l + magnitude r) + (l.count+r.count)*d*d
    exact Nat.le_trans tri (Nat.le_trans (Nat.add_le_add hl hr) (by dsimp only [d]; grind))

/-- Formula returned by bounded `_approx_rows` with center T and per-dot
radius d. `Nat.sqrt` computes the integer floor of the square root. -/
def lossRadius (T d : Nat) : Nat :=
  let a := ceilShift T 39
  a + 2*d*(1 + Nat.sqrt (2048*(T+a))) + 2048*d*d

/-- From the individual operations and their input maxima to both sides
of the worker's certificate. D is the loss of the exact source and
decoded products in squared ticks. -/
theorem enclosure {w x k : Nat} (t : Reduction) (trace : Checked w x k t)
    (width : k ≤ 18944) (size : t.count ≤ 2048) :
    gap (trueLoss t) (center t) ≤ lossRadius (center t) (dotRadius w x k) := by
  let a := ceilShift (center t) 39
  let d := dotRadius w x k
  have rounding : gap (center t) (nominal t) ≤ a := reductionBound t trace size
  have ceiling : nominal t ≤ center t + a := by unfold gap at rounding; omega
  have l1sq := Nat.le_trans (cauchy t) (Nat.mul_le_mul size ceiling)
  have root : magnitude t ≤ 1 + Nat.sqrt (2048*(center t+a)) := by
    have strict := Nat.lt_of_le_of_lt l1sq (Nat.lt_succ_sqrt _)
    have h := Nat.mul_self_lt_mul_self_iff.mp strict
    omega
  have cross := Nat.mul_le_mul_left (2*d) root
  have quad := Nat.mul_le_mul_right d (Nat.mul_le_mul_right d size)
  have delta := perturbation t trace width
  change gap (trueLoss t) (nominal t) ≤ 2*d*magnitude t + t.count*d*d at delta
  have tri : gap (trueLoss t) (center t) ≤ gap (trueLoss t) (nominal t) + gap (center t) (nominal t) := by
    unfold gap; omega
  change gap (trueLoss t) (center t) ≤ a + 2*d*(1+Nat.sqrt (2048*(center t+a))) + 2048*d*d
  omega

end LossGate.Radius
