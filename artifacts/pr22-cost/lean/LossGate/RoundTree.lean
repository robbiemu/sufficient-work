module

/-! Ordinary binary64 dot products in units of 2^-266. Each leaf is an
exact product of two signed inputs in units of 2^-133. An internal node
records the rounded sum. The tree permits any ordering and bracketing. -/

@[expose] public section

namespace LossGate.Radius

inductive Tree (α β : Type) where
  | leaf (entry : α)
  | add (left right : Tree α β) (rounded : β)

namespace Tree

variable {α β γ : Type}

/-- Sum a function of the leaves in exact arithmetic. -/
def sum [Add γ] (f : α → γ) : Tree α β → γ
  | .leaf x => f x
  | .add l r _ => l.sum f + r.sum f

def count (t : Tree α β) : Nat := t.sum (fun _ => 1)

theorem countPos (t : Tree α β) : 0 < t.count := by
  induction t with
  | leaf => exact Nat.zero_lt_one
  | add l r _ ih _ => exact Nat.add_pos_left ih _

/-- Read the value actually produced at a leaf or internal node. -/
def value (f : α → β) : Tree α β → β
  | .leaf x => f x
  | .add _ _ z => z

/-- Only the individual leaf operations and each immediate binary step
are constrained. -/
def Local (f : α → β) (leafOK : α → Prop) (addOK : β → β → β → Prop) : Tree α β → Prop
  | .leaf x => leafOK x
  | .add l r z => l.Local f leafOK addOK ∧ r.Local f leafOK addOK ∧ addOK (l.value f) (r.value f) z

end Tree

def gap (a b : Int) : Nat := (a - b).natAbs

/-- Relative error at one nearest-rounded, finite operation on the tick lattice. -/
def Rounded (exact rounded : Int) : Prop := gap rounded exact * 2^53 ≤ exact.natAbs

theorem addGap (z l r a b : Int) : gap z (a+b) ≤ gap z (l+r) + gap l a + gap r b := by
  unfold gap; omega

structure Factors where
  weight : Int
  activation : Int

def Factors.term (x : Factors) : Int := x.weight * x.activation

abbrev Dot := Tree Factors Int

def DotOK (w x : Nat) (d : Dot) : Prop :=
  d.Local Factors.term (fun p => p.weight.natAbs ≤ w ∧ p.activation.natAbs ≤ x)
    (fun l r z => Rounded (l+r) z)

private theorem mergeDot {l r m el er e : Nat} (hl : 0 < l) (hr : 0 < r)
    (hleft : el * 2^52 ≤ l*l*m) (hright : er * 2^52 ≤ r*r*m)
    (step : e * 2^53 ≤ 2*((l+r)*m)) :
    (e+el+er) * 2^52 ≤ (l+r)*(l+r)*m := by
  have one : e * 2^52 ≤ (l+r)*m := by
    rw [Nat.pow_succ 2 52, ← Nat.mul_assoc, Nat.mul_comm 2] at step
    exact Nat.le_of_mul_le_mul_right step (by decide)
  calc
    _ ≤ (l*l + r*r + (l+r))*m := by grind
    _ ≤ _ := by
      apply Nat.mul_le_mul_right
      have := Nat.le_mul_of_pos_right l hr
      have := Nat.le_mul_of_pos_left r hl
      grind

/-- Bound both the computed magnitude and its departure from the exact
dot. The magnitude bound pays for the local rounding at the parent. -/
private theorem dotInduction {w x : Nat} (d : Dot) (localOK : DotOK w x d)
    (width : d.count ≤ 18944) :
    (d.sum Factors.term).natAbs ≤ d.count*(w*x) ∧
    gap (d.value Factors.term) (d.sum Factors.term) * 2^52 ≤ d.count*d.count*(w*x) := by
  induction d with
  | leaf p =>
    obtain ⟨left, right⟩ := localOK
    simpa [Tree.count, Tree.sum, Tree.value, Factors.term, Int.natAbs_mul, gap] using
      (Nat.mul_le_mul left right)
  | add l r z ihl ihr =>
    obtain ⟨left, right, step⟩ := localOK
    change l.count + r.count ≤ 18944 at width
    obtain ⟨ml, el⟩ := ihl left (by omega)
    obtain ⟨mr, er⟩ := ihr right (by omega)
    let m := w*x
    have weak {n e : Nat} (h : e * 2^52 ≤ n*n*m) (hn : n ≤ 18944) : e ≤ n*m := by
      have h' := Nat.mul_le_mul_left (n*m) (show n ≤ 2^52 by omega)
      grind
    have inputs : (l.value Factors.term + r.value Factors.term).natAbs ≤ 2*((l.count+r.count)*m) := by
      have wl := weak el (by omega)
      have wr := weak er (by omega)
      dsimp [m] at wl wr ⊢
      rw [Nat.add_mul]
      unfold gap at wl wr
      omega
    have charge := mergeDot l.countPos r.countPos el er (Nat.le_trans step inputs)
    have combined := addGap z (l.value Factors.term) (r.value Factors.term)
      (l.sum Factors.term) (r.sum Factors.term)
    constructor
    · change (l.sum Factors.term + r.sum Factors.term).natAbs ≤ (l.count+r.count)*(w*x)
      rw [Nat.add_mul]
      exact Nat.le_trans (Int.natAbs_add_le ..) (Nat.add_le_add ml mr)
    · exact Nat.le_trans (Nat.mul_le_mul_right _ combined) charge

/-- The worker's outward rounding via an integer shift. -/
def ceilShift (v bits : Nat) : Nat := (v + (2^bits - 1)) >>> bits

def dotRadius (w x k : Nat) : Nat := ceilShift (w*x*k*k) 52

theorem leCeilShift {v u bits : Nat} (h : u * 2^bits ≤ v) : u ≤ ceilShift v bits := by
  rw [ceilShift, Nat.shiftRight_eq_div_pow, Nat.le_div_iff_mul_le (Nat.two_pow_pos _)]
  omega

theorem dotBound {w x : Nat} (d : Dot) (localOK : DotOK w x d) (width : d.count ≤ 18944) :
    gap (d.value Factors.term) (d.sum Factors.term) ≤ dotRadius w x d.count := by
  apply leCeilShift
  have h := (dotInduction d localOK width).2
  simpa only [Nat.mul_comm, Nat.mul_left_comm, Nat.mul_assoc] using h

end LossGate.Radius
