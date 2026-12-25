module

public import DecisionCertificates.StrictCutoff.MassTaylor

/-! An implementation-level error bound conditional on the scalar arithmetic
model in MassChallenge. Nonnegative addition uses the larger input budget.
Squaring doubles the previous budget before charging its own rounding. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mass

open Std Lean.Grind OrderedRing Field.IsOrdered

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

attribute [local instance 100] Semiring.natCast

variable {r : α → α} {a m low z x radius : α} {k n : Nat}

/-- The guarded span is rounded before comparison. The exact difference
need not be ≤ 256. Its perturbation after scaling is at most u. -/
theorem Guarded.bounds (g : Guarded r m low z) :
    let b := argument r m z
    0 ≤ b ∧ b ≤ 1/2 ∧ (m-z)/512 ≤ b + u α ∧ b ≤ (m-z)/512 + u α := by
  have h := le_trans g.mono g.span
  have hmax := g.max
  obtain ⟨hl, hu⟩ := g.subtract
  dsimp only
  rw [g.scale]
  unfold u at hl hu ⊢
  grind

/-- Each pass adds one division, one product and one addition to the
longest path. The constant summand is exact before the final addition. -/
theorem horner_bound (E : Exp α) (ha : 0 ≤ a) (steps : HornerSteps r a k n) :
    Near E (horner r a k n) (horner id a k n) (3*(n : α)*δ α) := by
  induction n generalizing k with
  | zero =>
    rw [horner, horner, Semiring.natCast_zero, Semiring.mul_zero, Semiring.zero_mul]
    exact Near.refl E zero_le_one
  | succ n ih =>
    rw [HornerSteps] at steps
    obtain ⟨tail, divOp, mulOp, addOp⟩ := steps
    have p := ih tail
    have ratio := divOp.near E (by
      rw [Field.div_eq_mul_inv]
      exact mul_nonneg ha (inv_nonneg_iff.mpr natCast_nonneg))
    have product := (mulOp.near E (mul_nonneg ratio.left p.left)).trans (ratio.mul p)
    have sum := ((Near.refl E zero_le_one).weaken product.cost).add product
    have final := (addOp.near E sum.left).trans sum
    rw [horner, horner]
    dsimp only [id]
    rw [show 3*((n+1 : Nat) : α)*δ α = δ α + (δ α + (δ α + 3*(n : α)*δ α)) by grind]
    exact final

/-- 48 Horner roundings followed by one reciprocal. -/
theorem reciprocal_bound (E : Exp α) (ha : 0 ≤ a) (steps : KernelSteps r a) :
    Near E (r (1 / horner r a 0 16)) (1 / horner id a 0 16) (49*δ α) := by
  have p := horner_bound E ha steps.polynomial
  have hp : 0 < horner id a 0 16 := by
    rw [horner_exact]
    exact lt_of_lt_of_le zero_lt_one (polynomial_one_le ha _)
  have inv := (Near.refl E zero_le_one).div p hp
  have rounded := (steps.reciprocal.near E inv.left).trans inv
  rw [show 49*δ α = δ α + (0 + 3*((16 : Nat) : α)*δ α) by grind]
  exact rounded

/-- n squarings multiply the input charge by 2^n and add 2^n - 1
elementary charges. This includes rounding the final product. -/
theorem square_bound {E : Exp α} {c : α} (initial : Near E z (E.exp x) c)
    (steps : SquareSteps r z n) :
    Near E (squares r z n) (E.exp (2^n*x)) (2^n*c + (2^n-1)*δ α) := by
  induction n with
  | zero =>
    rw [squares, Semiring.pow_zero, Semiring.one_mul, show 1*c + (1-1)*δ α = c by grind]
    exact initial
  | succ n ih =>
    rw [SquareSteps] at steps
    have p := ih steps.1
    have product := p.mul p
    have sq := (steps.2.near E product.left).trans product
    rw [← E.add] at sq
    rw [squares, Semiring.pow_succ,
      show 2^n*2*x = 2^n*x + 2^n*x by grind,
      show 2^n*2*c + (2^n*2-1)*δ α =
        δ α + ((2^n*c + (2^n-1)*δ α) + (2^n*c + (2^n-1)*δ α)) by grind]
    exact sq

/-- One charge for the finite Taylor approximation and one for the
argument perturbation, on top of the 49-operation path. -/
theorem initial_bound (E : Exp α) (hg : Guarded r m low z)
    (steps : KernelSteps r (argument r m z)) :
    Near E (r (1 / horner r (argument r m z) 0 16)) (E.exp ((z-m)/512)) (51*δ α) := by
  obtain ⟨ha, ha', lo, hi⟩ := hg.bounds
  have start := reciprocal_bound E ha steps
  have approx := (Near.refl E zero_le_one).div (taylor E ha ha') (E.pos _)
  rw [Field.div_eq_mul_inv (a := 1) (b := E.exp _), Semiring.one_mul, ← E.inv] at approx
  have bud : u α ≤ δ α := δ_ge
  have shift : Near E (E.exp (-(argument r m z))) (E.exp ((z-m)/512)) (δ α) :=
    Near.exp E (by grind) (by grind)
  rw [show 51*δ α = 49*δ α + (0 + δ α) + δ α by grind]
  exact (start.trans approx).trans shift

/-- 512 copies of the initial charge and 511 further roundings. -/
theorem mass_bound (E : Exp α) (hg : Guarded r m low z)
    (steps : KernelSteps r (argument r m z)) :
    Near E (mass r m z) (E.exp (z-m)) (26623*δ α) := by
  have bound := square_bound (initial_bound E hg steps) steps.squaring
  rw [show 2^9*((z-m)/512) = z-m by grind,
    show 2^9*(51*δ α) + (2^9-1)*δ α = 26623*δ α by grind] at bound
  exact bound

theorem scalar_budget (E : Exp α) : E.exp (26623*δ α) < 1 + tolerance α := by
  have slack : 1 < (1 + tolerance α)*(1 + -(26623*δ α)) := by
    unfold tolerance δ
    grind
  have pos : 0 ≤ 1 + tolerance α := by unfold tolerance; grind
  rw [← mul_lt_mul_iff_of_pos_right (E.pos (-(26623*δ α))), ← E.add,
    show 26623*δ α + -(26623*δ α) = 0 by grind, E.zero]
  exact lt_of_lt_of_le slack (mul_le_mul_of_nonneg_left (E.tangent _) pos)

theorem logit_bound (E : Exp α) (hg : Guarded r m low z)
    (steps : KernelSteps r (argument r m z)) (hx : x ≤ z + radius) (hz : z ≤ x + radius) :
    Near E (mass r m z) (E.exp (x-m)) (tolerance α + radius) := by
  have h := mass_bound E hg steps
  have budget : 26623*δ α ≤ tolerance α := by unfold δ tolerance; grind
  exact (h.weaken budget).trans (Near.exp E (by grind) (by grind))

theorem solve : Challenge α := by
  intro E r m low z hg steps
  have b := mass_bound E hg steps
  have hx := E.pos (z-m)
  have hv := b.pos hx
  exact ⟨hv, lt_of_le_of_lt b.upper (mul_lt_mul_of_pos_left (scalar_budget E) hx),
    lt_of_le_of_lt b.lower (mul_lt_mul_of_pos_left (scalar_budget E) hv),
    fun _ _ => logit_bound E hg steps⟩

/-- Exact checks for the aggregate scalar constants. -/
theorem budget_checks :
    512 * (51 : Nat) + 511 = 26623 ∧
    51*δ Rat < 55*u Rat ∧
    26623*δ Rat < tolerance Rat ∧
    1 < (1+tolerance Rat)*(1-26623*δ Rat) := by decide +kernel

end DecisionCertificates.StrictCutoff.Mass
