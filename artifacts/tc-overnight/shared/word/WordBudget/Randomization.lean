module

public import WordBudget.ZeroFirst
public import WordBudget.ZeroSecond

@[expose] public section

open Std Lean.Grind

namespace WordBudget

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- Separate inequalities for each supporting face. Costs are in
probability units, x and y in unnormalized sums. -/
structure Bounds (cost cut x y : R) : Prop where
  first : 0 ≤ x
  second : 0 ≤ y
  costAtZero : y = 0 → 4 * cost ≤ x
  cutAtZero : x = 0 → 4 * cut ≤ y

def costOf {F : Type} [Field F] : Access → F
  | .separate => 4
  | .joint => 10/3

def cutOf {F : Type} [Field F] : Access → F
  | .separate => 2
  | .joint => 4/3

theorem pure_bounds (b : Books R) (e : Encoding) {m : Access}
    (h : e.allowed m) :
    Bounds (costOf m) (cutOf m) (firstSum b e) (secondSum b e) := by
  constructor
  · exact four_nonnegative _ _ _ _
  · exact four_nonnegative _ _ _ _
  · intro hy
    cases m with
    | joint =>
      have := joint_second hy
      dsimp [costOf, cutOf]
      grind
    | separate =>
      have := separate_second hy h
      dsimp [costOf, cutOf]
      grind
  · intro hx
    cases m with
    | joint =>
      have := joint_first hx
      dsimp [costOf, cutOf]
      grind
    | separate =>
      have := separate_first hx h
      dsimp [costOf, cutOf]
      grind

theorem average_le {p x y z : R} (hp : 0 < p) (hq : p < 1) (h : z ≤ x) (g : z ≤ y) :
    z ≤ p*x+(1-p)*y := by
  have := OrderedRing.mul_le_mul_of_nonneg_left h (Preorder.le_of_lt hp)
  have := OrderedRing.mul_le_mul_of_nonneg_left g (show 0 ≤ 1-p by grind)
  grind

theorem average_zero {p x y : R} (hp : 0 < p) (hq : p < 1) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : p*x+(1-p)*y = 0) : x = 0 ∧ y = 0 := by
  have ha : 0 < 1-p := by grind
  have := OrderedRing.mul_nonneg (Preorder.le_of_lt hp) hx
  have := OrderedRing.mul_nonneg (Preorder.le_of_lt ha) hy
  have h1 := Field.of_mul_eq_zero (show p*x = 0 by grind)
  have h2 := Field.of_mul_eq_zero (show (1-p)*y = 0 by grind)
  grind

theorem Bounds.mix {cost cut x y x' y' p : R} (hp : 0 < p) (hq : p < 1)
    (a : Bounds cost cut x y) (c : Bounds cost cut x' y') :
    Bounds cost cut (p*x+(1-p)*x') (p*y+(1-p)*y') := by
  refine ⟨average_le hp hq a.first c.first, average_le hp hq a.second c.second, ?_, ?_⟩
  · intro h
    obtain ⟨h₁, h₂⟩ := average_zero hp hq a.second c.second h
    exact average_le hp hq (a.costAtZero h₁) (c.costAtZero h₂)
  · intro h
    obtain ⟨h₁, h₂⟩ := average_zero hp hq a.first c.first h
    exact average_le hp hq (a.cutAtZero h₁) (c.cutAtZero h₂)

theorem sums_bounds {b : Books R} {m : Access} {x y : R}
    (h : Sums b m x y) :
    Bounds (costOf m) (cutOf m) x y := by
  induction h with
  | pure e he => exact pure_bounds b e he
  | mix _ hp hq _ _ a c => exact Bounds.mix hp hq a c

end WordBudget
