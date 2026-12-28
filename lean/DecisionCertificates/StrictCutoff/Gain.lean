module

public import DecisionCertificates.StrictCutoff.Reduction

/-! Lower bound for the computed guard in the dense and compact replays.
Five squarings turn a one-step exponential bound into a logit allowance.
The extra slack pays for rounding the guard itself and the positive terms. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Guard

open Std Lean.Grind OrderedRing Field.IsOrdered Mass

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
    [LawfulOrderLT α] [OrderedRing α] {E : Exp α} {r : α → α}
    {x y a b c : α}

def slack (α : Type) [Field α] : α := 1 + 1 / 4294967296
def reserve (α : Type) [Field α] : α := 1 / 8589934592

private theorem exp_lower (E : Exp α) {x z : α}
    (h : 1 ≤ z * E.exp (-x)) : E.exp x ≤ z := by
  have k := mul_le_mul_of_nonneg_right h (le_of_lt (E.pos x))
  rwa [Semiring.mul_assoc, ← E.add, Ring.neg_add_cancel, E.zero, Semiring.one_mul, Semiring.mul_one] at k

private theorem slack_covers (E : Exp α) : E.exp (reserve α) ≤ slack α := by
  have pos : (0 : α) ≤ slack α := by unfold slack; grind
  apply exp_lower E
  have k := mul_le_mul_of_nonneg_left (E.tangent (-reserve α)) pos
  unfold slack reserve at *
  grind

private theorem under (h : Near E y x c) (hx : E.exp a ≤ x) :
    E.exp (a-c) ≤ y := by
  apply (mul_le_mul_iff_of_pos_right (E.pos c)).mp
  rw [← E.add, show a-c+c=a by grind]
  exact le_trans hx h.lower

private theorem under_product (hx : E.exp a ≤ x) (hy : E.exp b ≤ y)
    (h : Rounded r (x*y)) : E.exp (a+b-δ α) ≤ r (x*y) := by
  have px := le_trans (le_of_lt (E.pos a)) hx
  have py := le_trans (le_of_lt (E.pos b)) hy
  apply under (h.near E (mul_nonneg px py))
  rw [E.add]
  exact le_trans (mul_le_mul_of_nonneg_right hx (le_of_lt (E.pos b)))
    (mul_le_mul_of_nonneg_left hy px)

private theorem start (E : Exp α) (hx : x < 16)
    (hd : Rounded r (1-x/32)) (hi : Rounded r (1/r (1-x/32))) :
    E.exp (x/32-2*δ α) ≤ r (1/r (1-x/32)) := by
  have pos : 0 < 1-x/32 := by grind
  have t : E.exp (x/32) ≤ 1/(1-x/32) := by
    apply (mul_le_mul_iff_of_pos_right pos).mp
    rw [Field.div_mul_cancel (Preorder.ne_of_gt pos)]
    have k := mul_le_mul_of_nonneg_left (E.tangent (-(x/32))) (le_of_lt (E.pos (x/32)))
    rw [← E.add, show x/32 + -(x/32) = 0 by grind, E.zero] at k
    grind
  have j := (Near.refl E zero_le_one).div (hd.near E (le_of_lt pos)) pos
  have k := under ((hi.near E j.left).trans j) t
  rwa [show δ α + (0 + δ α) = 2 * δ α by grind] at k

def base (r : α → α) (x : α) := r (1 / r (1-x/32))
def factor (r : α → α) (x : α) := r (slack α * squares r (base r x) 5)

structure FactorSteps (r : α → α) (x : α) : Prop where
  small : x < 16
  subtract : Rounded r (1-x/32)
  reciprocal : Rounded r (1/r (1-x/32))
  square : SquareSteps r (base r x) 5
  margin : Rounded r (slack α * squares r (base r x) 5)

theorem factor_bound (E : Exp α) (h : FactorSteps r x) :
    E.exp (x + reserve α - 96 * δ α) ≤ factor r x := by
  have h0 : E.exp (x/32-2*δ α) ≤ squares r (base r x) 0 :=
    start E h.small h.subtract h.reciprocal
  have h1 := under_product h0 h0 h.square.1.1.1.1.2
  have h2 := under_product h1 h1 h.square.1.1.1.2
  have h3 := under_product h2 h2 h.square.1.1.2
  have h4 := under_product h3 h3 h.square.1.2
  have h5 := under_product h4 h4 h.square.2
  have hb := under_product (slack_covers E) h5 h.margin
  unfold factor
  exact le_trans (E.mono (by grind)) hb

def pair (r : α → α) (x y : α) := r (factor r x * factor r y)
def denseGain (r : α → α) (x y : α) := r (pair r x y * pair r x y)

/-- The dense scorer uses the rounded square directly. The compact scorer
performs one further multiplication, including its rounding. -/
structure GainSteps (r : α → α) (x y g : α) : Prop where
  first : FactorSteps r x
  second : FactorSteps r y
  multiply : Rounded r (factor r x * factor r y)
  square : Rounded r (pair r x y * pair r x y)
  used : g = denseGain r x y ∨
    (g = r (denseGain r x y * slack α) ∧ Rounded r (denseGain r x y * slack α))

/-- The full score allowance covers two separately normalized
probabilities or totals and the final reduction on products. -/
theorem gain_bound (E : Exp α) {g : α} (h : GainSteps r x y g) :
    E.exp (scoreCost x y) ≤ g := by
  have hp := under_product (factor_bound E h.first) (factor_bound E h.second) h.multiply
  have hd := under_product hp hp h.square
  rcases h.used with hg | ⟨hg, hm⟩
  · rw [hg, denseGain]
    refine le_trans (E.mono ?_) hd
    unfold scoreCost entryCost reductionCost tolerance δ reserve
    grind
  · rw [hg]
    refine le_trans (E.mono ?_) (under_product hd (slack_covers E) hm)
    unfold scoreCost entryCost reductionCost tolerance δ reserve
    grind

/-- Sufficient spare exponent even if the rounded operations lose their
full charge. The comparison uses the smaller dense margin. -/
theorem spare :
    let m := (4 : Rat) * reserve Rat - 387 * δ Rat
    let n := scoreCost (0 : Rat) 0
    n < m ∧ 1 / 4294967296 < m - n ∧
      (1 - (16 : Rat) / 32) = 1 / 2 ∧ (1 - (32 : Rat) / 32) = 0 := by
  decide +kernel

end DecisionCertificates.StrictCutoff.Guard
