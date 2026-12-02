module

public import FixedGridQuantization.Coupled.EndpointSigns
public import FixedGridQuantization.Coupled.Floor
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Strict and inclusive endpoint thresholds on the positive two-by-two sector. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

private theorem clears_mul {g h : Bool} {t s x y : ℝ} (ht : 0 < t) (hs : 0 < s)
    (hx : Clears g t x) (hy : Clears h s y) : Clears (g && h) (t*s) (x*y) := by
  have hxp := ht.trans_le hx.le
  have hyp := hs.trans_le hy.le
  cases g <;> cases h
  · exact (mul_lt_mul_of_pos_right hx hs).trans (mul_lt_mul_of_pos_left hy hxp)
  · exact (mul_lt_mul_of_pos_right hx hs).trans_le (mul_le_mul_of_nonneg_left hy hxp.le)
  · exact (mul_le_mul_of_nonneg_right hx hs.le).trans_lt (mul_lt_mul_of_pos_left hy hxp)
  · exact mul_le_mul hx hy hs.le hxp.le

/-- Closed endpoint cells allow rescaling the least coefficient of each first
factor column exactly onto its boundary. -/
private theorem rescale_closed (X Y : Mat₂) {s t : ℝ} (hs : 0 < s) (hX : Above X 0)
    (hm : ∀ i j l, s*t ≤ X i j * Y j l) :
    ∃ P Q : Mat₂, P*Q=X*Y ∧ (∀ i j, s ≤ P i j) ∧ (∀ j l, t ≤ Q j l) := by
  classical
  have hh (j : Fin 2) : ∃ i, ∀ k, X i j ≤ X k j := Finite.exists_min (fun i ↦ X i j)
  choose i₀ hi₀ using hh
  let r (j : Fin 2) := s / X (i₀ j) j
  have hr (j : Fin 2) : 0 < r j := div_pos hs (hX _ _)
  refine ⟨Matrix.of (fun i j ↦ r j * X i j), Matrix.of (fun j l ↦ Y j l / r j), ?_, ?_, ?_⟩
  · ext i l
    simp only [Matrix.mul_apply, Matrix.of_apply]
    apply Finset.sum_congr rfl
    intro j _
    field_simp [(hr j).ne']
  · intro i j
    have he : r j * X (i₀ j) j = s := div_mul_cancel₀ _ (hX _ _).ne'
    exact he.symm.le.trans (mul_le_mul_of_nonneg_left (hi₀ j i) (hr j).le)
  · intro j l
    apply (le_div_iff₀ (hr j)).2
    change t * (s / X (i₀ j) j) ≤ Y j l
    rw [← mul_div_assoc, div_le_iff₀ (hX _ _)]
    linarith only [hm (i₀ j) j l]

/-- For arbitrary signed quantizers with the specified endpoint cells, both
closed boundaries give a weak comparison. Every other combination is strict. -/
theorem fixed_endpoint_thresholds {a b c d : ℝ} (hK : Sector a b c d) (g h : EndpointGrid) :
    EndpointAttainable g h (!![a, b; c, d] : Mat₂) ↔
      Clears (g.closed && h.closed) (g.threshold*h.threshold) (gamma a b c d) := by
  rw [endpoint_signs]
  constructor
  · rintro ⟨X,Y,he,hX,hY⟩
    have xpos : Above X 0 := fun i j ↦ g.threshold_pos.trans_le (hX i j).le
    have ypos : Above Y 0 := fun j l ↦ h.threshold_pos.trans_le (hY j l).le
    obtain ⟨⟨i,j,l⟩, hmin⟩ := Finite.exists_min
      (fun z : Fin 2 × Fin 2 × Fin 2 ↦ X z.1 z.2.1 * Y z.2.1 z.2.2)
    have hbound := factor_floor_le hK X Y he xpos ypos (fun i' j' l' ↦ hmin ⟨i',j',l'⟩)
    have hh := clears_mul g.threshold_pos h.threshold_pos (hX i j) (hY j l)
    by_cases hc : g.closed && h.closed
    · simpa [Clears, hc] using hh.le.trans hbound
    · have ht : g.threshold*h.threshold < X i j*Y j l := by simpa [Clears, hc] using hh
      exact clears_of_lt (ht.trans_le hbound)
  · intro ht
    obtain ⟨X,Y,he,hX,hY,hm⟩ := squareRoot_attains hK
    by_cases hc : g.closed && h.closed
    · obtain ⟨hg, hh⟩ := Bool.and_eq_true_iff.mp hc
      obtain ⟨P,Q,hpq,hp,hq⟩ := rescale_closed X Y g.threshold_pos hX
        (fun i j l ↦ ht.le.trans (hm i j l))
      exact ⟨P,Q,hpq.trans he, by simpa [Clears, hg] using hp,
        by simpa [Clears, hh] using hq⟩
    · have hopen : g.threshold*h.threshold < gamma a b c d := by simpa [Clears, hc] using ht
      obtain ⟨P,Q,hpq,hp,hq⟩ := rescaleToEndpoints X Y g.threshold h.threshold
        g.threshold_pos h.threshold_pos hX hY (fun i j l ↦ hopen.trans_le (hm i j l))
      exact ⟨P,Q,hpq.trans he, fun i j ↦ clears_of_lt (hp i j), fun j l ↦ clears_of_lt (hq j l)⟩

end FixedGridQuantization.Coupled
