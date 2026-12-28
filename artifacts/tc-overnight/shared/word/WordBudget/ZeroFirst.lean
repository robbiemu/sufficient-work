module

public import WordBudget.Basic

@[expose] public section

open Std Lean.Grind

namespace WordBudget

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- Second targets 0, 4, 8 pay at least eight if two share a prediction. -/
theorem three_centers (x y z : R) (h : x = y ∨ y = z ∨ z = x) :
    8 ≤ x^2 + (y-4)^2 + (z-8)^2 := by
  have hx := OrderedRing.sq_nonneg (a := x)
  have hy := OrderedRing.sq_nonneg (a := y-4)
  have hz := OrderedRing.sq_nonneg (a := z-8)
  rcases h with h|h|h
  · subst y
    have := OrderedRing.sq_nonneg (a := x-2)
    grind
  · subst z
    have := OrderedRing.sq_nonneg (a := y-6)
    grind
  · subst z
    have := OrderedRing.sq_nonneg (a := x-4)
    grind

theorem zero_weight {b : Books R} {e : Encoding} (hz : b.u e.u.z = 0)
    (hl : b.u e.u.l * b.v e.v.l = 4)
    (hp : b.u e.u.p * b.v e.v.p = 8)
    (hq : b.u e.u.q * b.v e.v.q = 8) : 8 ≤ secondSum b e := by
  have eqp := other b.u e.u.z e.u.l e.u.p hz (by grind) (by grind)
  have eqq := other b.u e.u.z e.u.l e.u.q hz (by grind) (by grind)
  unfold secondSum
  rw [← eqp, ← eqq]
  let g := fun i => b.u e.u.l * b.w i
  have choice : g e.w.l = g e.w.p ∨ g e.w.p = g e.w.q ∨ g e.w.q = g e.w.l := by
    by_cases h : g e.w.l = g e.w.p
    · exact .inl h
    · have := third g e.w.l e.w.p e.w.q h
      grind
  have lower := three_centers _ _ _ choice
  dsimp [g] at lower
  have hz2 := OrderedRing.sq_nonneg (a := b.u e.u.z * b.w e.w.z)
  grind

/-- If the first private book spends one word on zero, the positive
    weights are x and 2x. The zero state has weight x or 2x. -/
theorem two_weights {b : Books R} {e : Encoding}
    (hp : b.u e.u.p = 2 * b.u e.u.l)
    (hq : b.u e.u.q = 2 * b.u e.u.l)
    (hz : b.u e.u.z = b.u e.u.l ∨ b.u e.u.z = 2 * b.u e.u.l) :
    16 ≤ 3 * secondSum b e := by
  let g := fun i => b.u e.u.l * b.w i
  have hzt : (g e.w.z)^2 ≤ (b.u e.u.z*b.w e.w.z)^2 := by
    have := OrderedRing.sq_nonneg (a := g e.w.z)
    dsimp [g] at *
    rcases hz with h|h <;> rw [h] <;> grind
  suffices 16 ≤ 3 * ((g e.w.z)^2 + (g e.w.l)^2 +
      (2*g e.w.p-4)^2 + (2*g e.w.q-8)^2) by
    unfold secondSum
    rw [hp,hq]
    dsimp [g] at *
    grind
  have h0 := OrderedRing.sq_nonneg (a := g e.w.z)
  have h1 := OrderedRing.sq_nonneg (a := g e.w.l)
  have h2 := OrderedRing.sq_nonneg (a := 2*g e.w.p-4)
  have h3 := OrderedRing.sq_nonneg (a := 2*g e.w.q-8)
  by_cases same : g e.w.p = g e.w.q
  · have := OrderedRing.sq_nonneg (a := 2*g e.w.p-6)
    rw [← same] at *
    grind
  have hzq := third g e.w.p e.w.q e.w.z same
  have hlq := third g e.w.p e.w.q e.w.l same
  rcases hzq with a|a <;> rcases hlq with c|c
  · rw [a, c]
    have := OrderedRing.sq_nonneg (a := 3*g e.w.p-4)
    grind
  all_goals
    rw [a, c]
    have := OrderedRing.sq_nonneg (a := 5*g e.w.q-16)
    have := OrderedRing.sq_nonneg (a := g e.w.q)
    have := OrderedRing.sq_nonneg (a := g e.w.p)
    grind

theorem separate_first {b : Books R} {e : Encoding} (h : firstSum b e = 0)
    (hloc : e.allowed .separate) : 8 ≤ secondSum b e := by
  obtain ⟨hz, hl, hp, hq⟩ := first_zero h
  obtain ⟨_,ev,_,_⟩ := hloc
  exact zero_weight (by grind) hl hp hq

theorem joint_first {b : Books R} {e : Encoding} (h : firstSum b e = 0) :
    16 ≤ 3 * secondSum b e := by
  obtain ⟨hz, hl, hp, hq⟩ := first_zero h
  rcases hz with a|a
  · have := zero_weight a hl hp hq
    grind
  · have ep := other b.v e.v.z e.v.l e.v.p a (by grind) (by grind)
    have eq := other b.v e.v.z e.v.l e.v.q a (by grind) (by grind)
    rw [← ep] at hp
    rw [← eq] at hq
    have dp := double hl hp
    have dq := double hl hq
    have := third b.u e.u.l e.u.p e.u.z (by grind)
    exact two_weights dp dq (by grind)

end WordBudget
