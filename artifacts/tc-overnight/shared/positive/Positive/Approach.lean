module

public import Positive.Endpoints

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- The strictly positive construction, expanded with t = 1/A and
    perturbation 12 t². The second word for the lows has entry A. -/
def approachBooks (A t : R) : Books R :=
  ⟨pair ⟨⟨A/6,A/6⟩,⟨t,3*t⟩⟩ ⟨⟨A/6,A/6⟩,⟨A/2-t,A-t⟩⟩,
    pair ⟨6*t+36*t^3,6*t⟩ ⟨12*t+108*t^3,18*t⟩,
    pair ⟨6*t,A⟩ ⟨36*t^3,6*t⟩⟩

theorem fits {A t : R} (hA : 16 ≤ A) (ht : 0 < t) (hinv : A*t = 1) :
    (approachBooks A t).fits A := by
  have top := OrderedRing.mul_le_mul_of_nonneg_right hA (Preorder.le_of_lt ht)
  have small : t ≤ 1 := by grind
  have sq := OrderedRing.sq_pos (show t ≠ 0 by grind)
  have cube := OrderedRing.mul_pos sq ht
  have := OrderedRing.mul_le_mul_of_nonneg_left small (Preorder.le_of_lt ht)
  have := OrderedRing.mul_le_mul_of_nonneg_left small (Preorder.le_of_lt sq)
  have := OrderedRing.sq_pos (show A ≠ 0 by grind)
  intro i
  cases i <;> dsimp [approachBooks, pair, Mat.det, Vec.fits] <;>
    (repeat' apply And.intro) <;> grind

theorem approach_losses {A t : R} (h : A*t = 1) :
    firstSum (approachBooks A t) localBits = 4*(1800*t^4) ∧
    secondSum (approachBooks A t) localBits = 0 := by
  constructor <;>
    dsimp [firstSum, secondSum, sumFour, distSq, out₁, out₂, Mat.mul, localBits,
      approachBooks, pair, first, second, low, high] <;> grind

theorem positive_family : PositiveFamily R := by
  intro A hA
  have pt := Field.IsOrdered.inv_pos_iff.mpr (show 0 < A by grind)
  have h := Field.mul_inv_cancel (show A ≠ 0 by grind)
  obtain ⟨x,y⟩ := approach_losses h
  refine ⟨approachBooks A A⁻¹, localBits, fits hA pt h, local_allowed _, ?_, y⟩
  have nz : A^4 ≠ 0 := by grind
  grind

/-- Strict improvement needs no Archimedean hypothesis. Choose the
    reciprocal cap small compared with the requested error. -/
theorem small_positive {ε : R} (hε : 0 < ε) :
    ∃ (A x : R) (b : Books R), 16 ≤ A ∧ b.fits A ∧
      firstSum b localBits = 4*x ∧ secondSum b localBits = 0 ∧ x < ε := by
  have : ∃ t : R, 0 < t ∧ 16*t ≤ 1 ∧ 1800*t < ε := by
    by_cases h : ε ≤ 1
    · exact ⟨ε/3600, by grind⟩
    · exact ⟨1/3600, by grind⟩
  obtain ⟨t, pt, small, budget⟩ := this
  have h : t⁻¹*t = 1 := by grind
  have hA : 16 ≤ t⁻¹ := by
    apply Classical.byContradiction
    intro bad
    have := OrderedRing.mul_lt_mul_of_pos_right (show t⁻¹ < 16 by grind) pt
    grind
  have t1 : t ≤ 1 := by grind
  have sq := OrderedRing.sq_pos (show t ≠ 0 by grind)
  have := OrderedRing.mul_le_mul_of_nonneg_left t1 (Preorder.le_of_lt pt)
  have := OrderedRing.mul_le_mul_of_nonneg_left (show t^2 ≤ 1 by grind) (Preorder.le_of_lt sq)
  obtain ⟨x,y⟩ := approach_losses h
  exact ⟨t⁻¹,1800*t^4,approachBooks t⁻¹ t,hA,fits hA pt h,x,y,by grind⟩

theorem approach (m : Access) {ε : R} (hε : 0 < ε) :
    ∃ x, Attains m x 0 ∧ x < ε := by
  obtain ⟨A,x,b,_,_,hx,hy,hlt⟩ := small_positive hε
  exact ⟨x,deterministic (local_allowed m) hx (by rw [hy]; grind),hlt⟩

end Positive
