module

public import Positive.Approach
public import Positive.Kernel

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem frontier (m : Access) : Answer m (cutOf m : R) := by
  constructor
  · intro B x h
    exact ⟨(bounds h).1, (bounds h).2.1⟩
  · exact approach m
  · intro B
    constructor
    · intro h
      exact (bounds h).2.2 rfl
    · intro h
      refine ⟨cutOf m, ?_, h⟩
      cases m with
      | joint => exact joint_endpoint
      | separate => exact local_endpoint

theorem solution : Challenge R :=
  ⟨source, positive_family, covers_kernels, frontier .separate, frontier .joint⟩

theorem kernel_threshold {p : Kernel R} (h : ∀ d, Valid (p d)) {b : Books R}
    (hx : kernelSum p (out₁ b) first = 0) :
    1565/7252 ≤ kernelSum p (out₂ b) second / 4 := by
  obtain ⟨t,ht,hm,h1,h2⟩ := covers_kernels b p h
  have := (table_bounds b ht).2.2 (h1.trans hx)
  rw [hm,h2] at this
  dsimp [cutOf] at this
  grind

theorem no_zero_pair (m : Access) : ¬Attains m (0 : R) 0 := by
  intro h
  have := ((frontier m).threshold (0 : R)).mp ⟨0,h,by grind⟩
  cases m <;> dsimp [cutOf] at this <;> grind

/-- For every budget below threshold, including zero, a strictly
    better feasible code can always be chosen with exact second output. -/
theorem no_minimum {m : Access} {B : R} (hb : 0 ≤ B) (hc : B < cutOf m) :
    (∃ x, Feasible m B x) ∧
    (∀ x, Feasible m B x → ∃ y, Attains m y 0 ∧ y < x) := by
  obtain ⟨x,hx,_⟩ := approach m (show (0 : R) < 1 by grind)
  refine ⟨⟨x,0,hx,hb⟩, ?_⟩
  intro y hy
  obtain ⟨_,h,k⟩ := bounds hy
  exact approach m (by grind)

end Positive
