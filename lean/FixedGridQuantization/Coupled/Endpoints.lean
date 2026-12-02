module

public import FixedGridQuantization.Coupled.EndpointSigns
public import FixedGridQuantization.Coupled.Floor

/-! Strict and inclusive endpoint thresholds on the positive two-by-two sector. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

/-- For arbitrary signed quantizers with the specified endpoint cells, both
closed boundaries give a weak comparison. Every other combination is strict. -/
theorem fixed_endpoint_thresholds {a b c d : ℝ} (hK : Sector a b c d) (g h : EndpointGrid) :
    EndpointAttainable g h (!![a, b; c, d] : Mat₂) ↔
      Clears (g.closed && h.closed) (g.threshold*h.threshold) (gamma a b c d) := by
  rw [endpoint_channel_iff]
  constructor
  · rintro ⟨X, Y, he, hX, hY, hm⟩
    obtain ⟨⟨i,j,l⟩, hmin⟩ := Finite.exists_min
      (fun z : Fin 2 × Fin 2 × Fin 2 ↦ X z.1 z.2.1 * Y z.2.1 z.2.2)
    have hbound := factor_floor_le hK X Y he hX hY (fun i' j' l' ↦ hmin ⟨i',j',l'⟩)
    exact (hm i j l).trans_le hbound
  · intro ht
    obtain ⟨X,Y,he,hX,hY,hm⟩ := squareRoot_attains hK
    exact ⟨X, Y, he, hX, hY, fun i j l ↦ ht.trans_le (hm i j l)⟩

end FixedGridQuantization.Coupled
