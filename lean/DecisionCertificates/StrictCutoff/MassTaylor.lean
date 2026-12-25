module

public import DecisionCertificates.StrictCutoff.MassChallenge

/-! A finite proof of the degree-16 approximation. On a nonnegative interval,
the increment of each monomial lies between the increments predicted by
its derivative at the two endpoints. A grid of 2^53 subintervals then
suffices. No limits, exponential evaluator or Taylor remainder are assumed. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mass

open Std Lean.Grind OrderedRing Field.IsOrdered

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

attribute [local instance 100] Semiring.natCast

/-- The nth monomial x^n/n!, defined in the order needed for Horner. -/
def term (x : α) : Nat → α
  | 0 => 1
  | n+1 => term x n * (x / ((n+1 : Nat) : α))

def polynomial (x : α) : Nat → α
  | 0 => 1
  | n+1 => polynomial x n + term x (n+1)

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
private theorem horner_tail (x : α) (k n : Nat) :
    term x k * horner id x k n + polynomial x k =
    term x k + polynomial x (k+n) := by
  induction n generalizing k with
  | zero => rw [horner, Semiring.mul_one, Nat.add_zero]
  | succ n ih =>
    have next := ih (k+1)
    rw [polynomial, term, show k+1+n = k+(n+1) by omega] at next
    rw [horner]
    dsimp only [id]
    grind

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
theorem horner_exact (x : α) (n : Nat) : horner id x 0 n = polynomial x n := by
  have h := horner_tail x 0 n
  rw [term, polynomial, Nat.zero_add] at h
  grind

variable {x h : α}

theorem term_nonneg (hx : 0 ≤ x) (n : Nat) : 0 ≤ term x n := by
  induction n with
  | zero => rw [term]; exact zero_le_one
  | succ n ih =>
    rw [term, Field.div_eq_mul_inv]
    exact mul_nonneg ih (mul_nonneg hx (inv_nonneg_iff.mpr natCast_nonneg))

theorem polynomial_one_le (hx : 0 ≤ x) (n : Nat) : 1 ≤ polynomial x n := by
  induction n with
  | zero => rw [polynomial]; exact le_refl _
  | succ n ih =>
    rw [polynomial]
    have := term_nonneg hx (n+1)
    grind

private theorem times_index (x : α) (n : Nat) :
    term x (n+1) * ((n+1 : Nat) : α) = term x n * x := by
  have hk : 0 < ((n+1 : Nat) : α) := by grind
  rw [term, Semiring.mul_assoc, Field.div_mul_cancel (Preorder.ne_of_gt hk)]

/-- The derivative bounds for one monomial by induction, after clearing
the positive integer denominator of the next monomial. -/
theorem term_increment (hx : 0 ≤ x) (hh : 0 ≤ h) (n : Nat) :
    h * term x n ≤ term (x+h) (n+1) - term x (n+1) ∧
    term (x+h) (n+1) - term x (n+1) ≤ h * term (x+h) n := by
  induction n with
  | zero =>
    have a := times_index x 0
    have b := times_index (x+h) 0
    simp only [term.eq_1] at a b ⊢
    grind
  | succ n ih =>
    have hpos : 0 < ((n+1+1 : Nat) : α) := by grind
    have hs := mul_nonneg hh (term_nonneg hx n)
    have mono := mul_le_mul_of_nonneg_left
      (show term x (n+1) ≤ term (x+h) (n+1) by grind) hh
    have ax := times_index x (n+1)
    have bx := times_index (x+h) (n+1)
    constructor <;> rw [← mul_le_mul_iff_of_pos_right hpos]
    · have al := mul_le_mul_of_nonneg_right ih.1 hx
      have a := congrArg (h * ·) (times_index x n)
      grind
    · have bl := mul_le_mul_of_nonneg_right ih.2 (show 0 ≤ x+h by grind)
      have b := congrArg (h * ·) (times_index (x+h) n)
      grind

theorem polynomial_increment (hx : 0 ≤ x) (hh : 0 ≤ h) (n : Nat) :
    h * polynomial x n ≤ polynomial (x+h) (n+1) - polynomial x (n+1) ∧
    polynomial (x+h) (n+1) - polynomial x (n+1) ≤ h * polynomial (x+h) n := by
  induction n with
  | zero =>
    have inc := term_increment hx hh 0
    simp only [term.eq_1] at inc
    simp only [polynomial]
    grind
  | succ n ih =>
    have inc := term_increment hx hh (n+1)
    simp only [polynomial.eq_2] at ih ⊢
    grind

/-- 2^n n! clears the monomial at the endpoint x = 1/2. -/
def scale : Nat → Nat
  | 0 => 1
  | n+1 => scale n * (2*(n+1))

private theorem scaled (hx : 0 ≤ x) (hx' : x ≤ 1/2) (n : Nat) :
    term x n * (scale n : α) ≤ 1 := by
  induction n with
  | zero => rw [term, scale]; grind
  | succ n ih =>
    have h := times_index x n
    have hs := mul_nonneg (term_nonneg hx n)
      (show (0 : α) ≤ (scale n : α) from natCast_nonneg)
    have hv := mul_le_mul_of_nonneg_left (show 2*x ≤ 1 by grind) hs
    have eq := congrArg (fun z => z * (scale n : α) * 2) h
    rw [scale, Semiring.natCast_mul, Semiring.natCast_mul 2]
    grind

/-- The last retained term is already smaller than binary64 roundoff. -/
theorem term16 (hx : 0 ≤ x) (hx' : x ≤ 1/2) : term x 16 ≤ u α := by
  have h := scaled hx hx' 16
  have hs : 9007199254740992 ≤ scale 16 := by decide +kernel
  have hi := mul_le_mul_of_nonneg_left (natCast_le_natCast_of_le _ _ hs) (term_nonneg hx 16)
  unfold u
  grind

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
private theorem polynomial_zero (n : Nat) : polynomial (0 : α) n = 1 := by
  induction n with
  | zero => rw [polynomial]
  | succ n ih =>
    rw [polynomial, term, ih, Field.div_eq_mul_inv, Semiring.zero_mul, Semiring.mul_zero,
      Semiring.add_zero]

/-- One comparison direction. The same argument applies to either order
of the polynomial and the exponential. A step loses at most 2hu. -/
private theorem advance {p q p' q' : α}
    (hx : 0 ≤ x) (hx' : x ≤ 1/2) (hh : 0 ≤ h) (hh' : h ≤ u α)
    (unit : 1 ≤ q') (inv : (1-2*x*u α)*q ≤ p)
    (prev : (1-h)*q' ≤ q) (next : (1+h)*p ≤ p' + h*u α) :
    (1-2*(x+h)*u α)*q' ≤ p' := by
  have pos : 0 ≤ 1-2*x*u α := by unfold u; grind
  have cost := mul_nonneg hh (le_of_lt u_pos)
  have coeff : (1-2*(x+h)*u α) + h*u α ≤ (1+h)*(1-2*x*u α)*(1-h) := by
    have hsq := mul_le_mul_of_nonneg_left hh' hh
    have hx0 := mul_nonneg (mul_nonneg hx (le_of_lt u_pos)) (mul_nonneg hh hh)
    grind
  have hprev := le_trans (mul_le_mul_of_nonneg_left prev pos) inv
  have main := le_trans (mul_le_mul_of_nonneg_left hprev (show 0 ≤ 1+h by grind)) next
  have gain := mul_le_mul_of_nonneg_right coeff (le_trans zero_le_one unit)
  have budget := mul_le_mul_of_nonneg_left unit cost
  grind

private def Accurate (E : Exp α) (x : α) : Prop :=
  (1-2*x*u α)*E.exp x ≤ polynomial x 16 ∧ (1-2*x*u α)*polynomial x 16 ≤ E.exp x

private theorem advance_both (E : Exp α)
    (hx : 0 ≤ x) (hh : 0 ≤ h) (hh' : h ≤ u α) (stop : x+h ≤ 1/2)
    (ih : Accurate E x) : Accurate E (x+h) := by
  have hx' : x ≤ 1/2 := by grind
  have hxh : 0 ≤ x+h := by grind
  have pp : (1-h)*polynomial (x+h) 16 ≤ polynomial x 16 ∧
      (1+h)*polynomial x 16 ≤ polynomial (x+h) 16 + h*u α := by
    have inc := polynomial_increment hx hh 15
    have drop := mul_le_mul_of_nonneg_left (term_nonneg hxh 16) hh
    have tail := mul_le_mul_of_nonneg_left (term16 hx hx') hh
    have p := congrArg (h * ·) (polynomial.eq_2 x 15)
    have p' := congrArg (h * ·) (polynomial.eq_2 (x+h) 15)
    grind
  have prev : (1-h)*E.exp (x+h) ≤ E.exp x := by
    have m := mul_le_mul_of_nonneg_right (E.tangent (-h)) (le_of_lt (E.pos (x+h)))
    rw [← E.add, show -h + (x+h) = x by grind, ← Ring.sub_eq_add_neg] at m
    exact m
  have next : (1+h)*E.exp x ≤ E.exp (x+h) + h*u α := by
    have m := mul_le_mul_of_nonneg_right (E.tangent h) (le_of_lt (E.pos x))
    rw [← E.add, Semiring.add_comm h] at m
    have := mul_nonneg hh (le_of_lt u_pos)
    grind
  exact ⟨advance hx hx' hh hh' (E.one_le hxh) ih.1 prev pp.2,
    advance hx hx' hh hh' (polynomial_one_le hxh 16) ih.2 pp.1 next⟩

private theorem grid (E : Exp α) (hh : 0 ≤ h) (hh' : h ≤ u α) (k : Nat)
    (stop : (k : α)*h ≤ 1/2) : Accurate E ((k : α)*h) := by
  induction k with
  | zero =>
    rw [Semiring.natCast_zero, Semiring.zero_mul]
    unfold Accurate
    rw [polynomial_zero, E.zero]
    grind
  | succ k ih =>
    rw [Semiring.natCast_succ, Semiring.right_distrib, Semiring.one_mul] at stop ⊢
    exact advance_both E (mul_nonneg natCast_nonneg hh) hh hh' stop (ih (by grind))

/-- Partition [0,x] into 2^53 intervals of width h=x·u. Every step
loses at most 2hu, giving a loss of 2xu ≤ u at the endpoint. -/
theorem taylor (E : Exp α) (hx : 0 ≤ x) (hx' : x ≤ 1/2) :
    Near E (horner id x 0 16) (E.exp x) (δ α) := by
  have hh := mul_nonneg hx (le_of_lt u_pos)
  have hh' : x*u α ≤ u α := by unfold u; grind
  have endpt : ((9007199254740992 : Nat) : α) * (x*u α) = x := by unfold u; grind
  have g := grid E hh hh' 9007199254740992 (by rwa [endpt])
  rw [endpt] at g
  rw [horner_exact]
  have pt := le_trans zero_le_one (polynomial_one_le hx 16)
  have pe := le_of_lt (E.pos x)
  have hsmall : 1-u α ≤ 1-2*x*u α := by unfold u; grind
  exact Near.of_loss E pt pe (le_trans (mul_le_mul_of_nonneg_right hsmall pt) g.2)
    (le_trans (mul_le_mul_of_nonneg_right hsmall pe) g.1)

/-- Exact rational endpoint fixture for the last monomial and the full
polynomial, corresponding to a logit span of exactly 256. -/
theorem endpoint :
    term (1/2 : Rat) 16 = 1 / 1371195958099968000 ∧
    horner id (1/2 : Rat) 0 16 = 753573314139152971 / 457065319366656000 := by
  simp only [term, horner, id_eq]
  decide +kernel

end DecisionCertificates.StrictCutoff.Mass
