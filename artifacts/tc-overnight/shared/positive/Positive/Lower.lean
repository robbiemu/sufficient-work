module

public import Positive.Source
public import Positive.Prices

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

open Draw

/-- A zero first loss forces a positive second cost under *any* assignment.
    Locality forces both low draws to use the same row, at extra cost. -/
theorem exact_first {b : Books R} {e : Encoding} (h : firstSum b e = 0) :
    1565/1813 ≤ secondSum b e ∧ ((e l₁).i = (e l₂).i → 4 ≤ secondSum b e) := by
  have z := first_zero h
  have ij (i : Bool) : i ≠ (!i) := by cases i <;> simp
  have lo : (Mat.mk (first l₁) (first (R := R) h₁)).det ≠ 0 := by
    dsimp [first,Mat.det]
    grind
  have hi : (Mat.mk (first l₁) (first (R := R) h₂)).det ≠ 0 := by
    dsimp [first,Mat.det]
    grind
  have h12 : (Mat.mk (first h₁) (first (R := R) h₂)).det ≠ 0 := by
    dsimp [first,Mat.det]
    grind
  have h21 : (Mat.mk (first h₂) (first (R := R) h₁)).det ≠ 0 := by
    dsimp [first,Mat.det]
    grind
  dsimp [secondSum, sumFour, second]
  rcases exact_layouts z with a|a|a|a|a|a
  · have := transfer a (z l₁) (z l₂) (z h₁) (z h₂) (.inr h12) (pure_price _)
    grind
  · have := transfer a (z l₁) (z l₂) (z h₂) (z h₁) (.inr h21) (pure_price _)
    grind
  · have := transfer a (z l₁) (z h₁) (z l₂) (z h₂) (.inl lo) mixed₁
    have := a.2.1
    have := ij (e l₁).i
    grind
  · have := transfer a (z l₁) (z h₁) (z h₂) (z l₂) (.inl lo) mixed₂
    have := a.2.2.1
    have := ij (e l₁).i
    grind
  · have := transfer a (z l₁) (z h₂) (z l₂) (z h₁) (.inl hi) mixed₃
    have := a.2.1
    have := ij (e l₁).i
    grind
  · have := transfer a (z l₁) (z h₂) (z h₁) (z l₂) (.inl hi) mixed₄
    have := a.2.2.1
    have := ij (e l₁).i
    grind

def cutOf {F : Type} [Field F] : Access → F
  | .joint => 1565/7252
  | .separate => 1

theorem deterministic_bound {m : Access} {b : Books R} {e : Encoding}
    (he : Allowed R e m) (h : firstSum b e = 0) : 4 * cutOf m ≤ secondSum b e := by
  cases m with
  | joint =>
    have := (exact_first h).1
    dsimp [cutOf]
    grind
  | separate =>
    have := (exact_first h).2 (local_row he)
    dsimp [cutOf]
    grind

end Positive
