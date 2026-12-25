module

public import Positive.Lower

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- Bounds for an unnormalized probability table. The implication allows
    zero-mass entries to be arbitrary, even when the first loss vanishes. -/
theorem table_bounds (b : Books R) {m : Access} {t : Table R} (ht : Legal m t) :
    0 ≤ total (firstSum b) t ∧ 0 ≤ total (secondSum b) t ∧
    (total (firstSum b) t = 0 → 4 * cutOf m * mass t ≤ total (secondSum b) t) := by
  induction t with
  | nil => dsimp [mass, total]; grind
  | cons a t ih =>
    obtain ⟨p,e⟩ := a
    have hp : 0 ≤ p := (ht (p,e) (by simp)).1
    have he : Allowed R e m := (ht (p,e) (by simp)).2
    obtain ⟨hx,hy,hz⟩ := ih (fun a ha => ht a (by simp [ha]))
    have f : 0 ≤ firstSum b e := sum_nonnegative (fun d => out₁ b (e d)) first
    have g : 0 ≤ secondSum b e := sum_nonnegative (fun d => out₂ b (e d)) second
    have := OrderedRing.mul_nonneg hp f
    have := OrderedRing.mul_nonneg hp g
    rw [mass,total,total]
    refine ⟨by grind, by grind, ?_⟩
    intro zero
    have tail := hz (by grind)
    rcases Field.of_mul_eq_zero (show p * firstSum b e = 0 by grind) with h|h
    · subst p
      grind
    · have := OrderedRing.mul_le_mul_of_nonneg_left (deterministic_bound he h) hp
      grind

theorem bounds {m : Access} {B x : R} (h : Feasible m B x) :
    0 ≤ B ∧ 0 ≤ x ∧ (x = 0 → cutOf m ≤ B) := by
  obtain ⟨y,⟨b,t,ht,mass1,hx,hy⟩,hyb⟩ := h
  obtain ⟨f,g,k⟩ := table_bounds b ht
  rw [hx] at f
  rw [hy] at g
  rw [hx,hy,mass1] at k
  grind

theorem deterministic {m : Access} {b : Books R} {e : Encoding} {x y : R}
    (h : Allowed R e m) (hx : firstSum b e = 4*x) (hy : secondSum b e = 4*y) :
    Attains m x y := by
  refine ⟨b,[(1,e)],?_,?_,?_,?_⟩
  · intro a ha
    have eq : a = (1,e) := by simpa using ha
    rw [eq]
    exact ⟨by dsimp; grind, h⟩
  all_goals dsimp [mass,total] <;> grind

end Positive
