module

public import WordBudget.Challenge

@[expose] public section

open Std Lean.Grind

namespace WordBudget

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- A list of three field values from one Boolean book must repeat a value. -/
theorem third {T : Type} (g : Bool → T) (a b c : Bool) (h : g a ≠ g b) :
    g c = g a ∨ g c = g b := by
  cases a <;> cases b <;> cases c <;> simp_all

theorem other {T : Type} [OfNat T 0] (g : Bool → T) (a b c : Bool)
    (h : g a = 0) (hb : g b ≠ 0) (hc : g c ≠ 0) : g b = g c := by
  have := third g a b c (by grind)
  grind

theorem four_nonnegative (a b c d : R) : 0 ≤ a^2 + b^2 + c^2 + d^2 := by
  have ha := OrderedRing.sq_nonneg (a := a)
  have hb := OrderedRing.sq_nonneg (a := b)
  have hc := OrderedRing.sq_nonneg (a := c)
  have hd := OrderedRing.sq_nonneg (a := d)
  grind

theorem four_zero {a b c d : R} (h : a^2 + b^2 + c^2 + d^2 = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  have ha := OrderedRing.sq_nonneg (a := a)
  have hb := OrderedRing.sq_nonneg (a := b)
  have hc := OrderedRing.sq_nonneg (a := c)
  have hd := OrderedRing.sq_nonneg (a := d)
  have vanishes {x : R} (hx : x^2 ≤ 0) : x = 0 := by
    apply Classical.byContradiction
    intro hw
    have := OrderedRing.sq_pos hw
    grind
  exact ⟨vanishes (by grind), vanishes (by grind), vanishes (by grind), vanishes (by grind)⟩

theorem first_zero {b : Books R} {e : Encoding} (h : firstSum b e = 0) :
    (b.u e.u.z = 0 ∨ b.v e.v.z = 0) ∧ b.u e.u.l * b.v e.v.l = 4 ∧
      b.u e.u.p * b.v e.v.p = 8 ∧ b.u e.u.q * b.v e.v.q = 8 := by
  unfold firstSum at h
  obtain ⟨hz, hl, hp, hq⟩ := four_zero h
  exact ⟨Field.of_mul_eq_zero hz, by grind, by grind, by grind⟩

theorem second_zero {b : Books R} {e : Encoding} (h : secondSum b e = 0) :
    (b.u e.u.z = 0 ∨ b.w e.w.z = 0) ∧ (b.u e.u.l = 0 ∨ b.w e.w.l = 0) ∧
      b.u e.u.p * b.w e.w.p = 4 ∧ b.u e.u.q * b.w e.w.q = 8 := by
  unfold secondSum at h
  obtain ⟨hz, hl, hp, hq⟩ := four_zero h
  exact ⟨Field.of_mul_eq_zero hz, Field.of_mul_eq_zero hl, by grind, by grind⟩

theorem double {x y z : R} (h : x*y = 4) (k : z*y = 8) : z = 2*x := by grind

end WordBudget
