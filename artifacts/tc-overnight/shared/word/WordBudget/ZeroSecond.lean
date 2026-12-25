module

public import WordBudget.Basic

@[expose] public section

open Std Lean.Grind

namespace WordBudget

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- Two private centers. One state pays for center x relative to 0.
Another pays for y relative to 8. The low and last states must also
use these two centers when x and y differ. -/
theorem fit_first {x y l q : R} (hl : x ≠ y → l = x ∨ l = y)
    (hq : x ≠ y → q = x ∨ q = y) (d : R) (hd : d = l ∨ d = 2*l) :
    40 ≤ 3 * (x^2 + (d - 4)^2 + (y - 8)^2 + (2*q - 8)^2) := by
  have dx := OrderedRing.sq_nonneg (a := x)
  have dd := OrderedRing.sq_nonneg (a := d-4)
  have dy := OrderedRing.sq_nonneg (a := y-8)
  have dq := OrderedRing.sq_nonneg (a := 2*q-8)
  by_cases same : x = y
  · subst y
    have := OrderedRing.sq_nonneg (a := x-4)
    grind
  rcases hq same with h|h <;> rcases hl same with a|a <;> subst q <;> subst l
  · have := OrderedRing.sq_nonneg (a := 3*x-10)
    have := OrderedRing.sq_nonneg (a := 3*x-8)
    rcases hd with v|v <;> subst d <;> grind
  · have := OrderedRing.sq_nonneg (a := 5*x-16)
    have := OrderedRing.sq_nonneg (a := y-6)
    have := OrderedRing.sq_nonneg (a := 5*y-16)
    rcases hd with v|v <;> subst d <;> grind
  · have := OrderedRing.sq_nonneg (a := 5*y-24)
    have := OrderedRing.sq_nonneg (a := x-2)
    have := OrderedRing.sq_nonneg (a := 5*x-8)
    rcases hd with v|v <;> subst d <;> grind
  · have := OrderedRing.sq_nonneg (a := 3*y-14)
    have := OrderedRing.sq_nonneg (a := 9*y-32)
    rcases hd with v|v <;> subst d <;> grind

theorem lost_low {b : Books R} {e : Encoding} (h : b.u e.u.l = 0) :
    16 ≤ firstSum b e := by
  have := OrderedRing.sq_nonneg (a := b.u e.u.z * b.v e.v.z)
  have := OrderedRing.sq_nonneg (a := b.u e.u.p * b.v e.v.p - 8)
  have := OrderedRing.sq_nonneg (a := b.u e.u.q * b.v e.v.q - 8)
  unfold firstSum
  rw [h]
  grind

theorem second_weights {b : Books R} {e : Encoding}
    (hq : b.u e.u.q = 2*b.u e.u.p) (hne : b.u e.u.p ≠ b.u e.u.q) :
    40 ≤ 3 * firstSum b e := by
  let g := fun i => b.u e.u.p * b.v i
  let d := b.u e.u.l * b.v e.v.l
  have hl := third b.u e.u.p e.u.q e.u.l hne
  have hz := third b.u e.u.p e.u.q e.u.z hne
  rw [hq] at hl hz
  have hdl : d = g e.v.l ∨ d = 2 * g e.v.l := by
    dsimp [g,d]
    rcases hl with a|a <;> rw [a] <;> grind
  have hzz : (g e.v.z)^2 ≤ (b.u e.u.z * b.v e.v.z)^2 := by
    have := OrderedRing.sq_nonneg (a := g e.v.z)
    dsimp [g] at *
    rcases hz with a|a <;> rw [a] <;> grind
  have lower := fit_first (third g e.v.z e.v.p e.v.l) (third g e.v.z e.v.p e.v.q) d hdl
  unfold firstSum
  rw [hq]
  dsimp [g, d] at *
  grind

theorem joint_second {b : Books R} {e : Encoding} (h : secondSum b e = 0) :
    40 ≤ 3 * firstSum b e := by
  obtain ⟨_, hl, hp, hq⟩ := second_zero h
  rcases hl with a|a
  · have := lost_low a
    grind
  · have hw := other b.w e.w.l e.w.p e.w.q a (by grind) (by grind)
    rw [← hw] at hq
    exact second_weights (double hp hq) (by grind)

theorem separate_second {b : Books R} {e : Encoding} (h : secondSum b e = 0)
    (hloc : e.allowed .separate) : 16 ≤ firstSum b e := by
  obtain ⟨_, hl, hp, hq⟩ := second_zero h
  obtain ⟨hu,_,_,_⟩ := hloc
  rcases hl with a|a
  · exact lost_low a
  · have hw := other b.w e.w.l e.w.p e.w.q a (by grind) (by grind)
    grind

end WordBudget
