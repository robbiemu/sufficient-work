module

public import Positive.Challenge

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

open Draw

theorem distSq_nonnegative (a b : Vec R) : 0 ≤ distSq a b := by
  have := OrderedRing.sq_nonneg (a := a.x-b.x)
  have := OrderedRing.sq_nonneg (a := a.y-b.y)
  unfold distSq
  grind

theorem distSq_zero {a b : Vec R} (h : distSq a b = 0) : a = b := by
  have := OrderedRing.sq_nonneg (a := a.x-b.x)
  have := OrderedRing.sq_nonneg (a := a.y-b.y)
  have no {x : R} (hx : x^2 ≤ 0) : x = 0 := by
    apply Classical.byContradiction
    intro hn
    have := OrderedRing.sq_pos hn
    grind
  unfold distSq at h
  have := no (x := a.x-b.x) (by grind)
  have := no (x := a.y-b.y) (by grind)
  cases a
  cases b
  grind

theorem sum_nonnegative (f g : Draw → Vec R) :
    0 ≤ sumFour (fun d => distSq (f d) (g d)) := by
  have p (d : Draw) := distSq_nonnegative (f d) (g d)
  have := p l₁
  have := p l₂
  have := p h₁
  have := p h₂
  unfold sumFour
  grind

theorem first_zero {b : Books R} {e : Encoding} (h : firstSum b e = 0) :
    ∀ d, out₁ b (e d) = first d := by
  have p (d : Draw) := distSq_nonnegative (out₁ b (e d)) (first d)
  have := p l₁
  have := p l₂
  have := p h₁
  have := p h₂
  unfold firstSum sumFour at h
  intro d
  apply distSq_zero
  cases d <;> grind

end Positive
