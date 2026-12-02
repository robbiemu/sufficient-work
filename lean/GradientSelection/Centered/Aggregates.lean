module

public import GradientSelection.Centered.Plane
public import GradientSelection.Conditioned.Gram

/-! The two centered updates in the three aggregate rows, their affine Gram forms,
and the monotonicity used to reduce positive cosine to a plane. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Matrix
open scoped InnerProductSpace Matrix BigOperators

variable {E V H : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup V] [InnerProductSpace ℝ V] [NormedAddCommGroup H] [InnerProductSpace ℝ H]

def update (a b : ℝ) (r : Fin 3 → E) : E := a • r 0 + b • r 1 + r 2

def gramForm (a b c d : ℝ) (Q : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  ![a,b,1] ⬝ᵥ Q *ᵥ ![c,d,1]

theorem gramForm_gram (a b c d : ℝ) (r : Fin 3 → E) :
    gramForm a b c d (gram ℝ r) = ⟪update a b r, update c d r⟫_ℝ := by
  simpa [gramForm, update, Fin.sum_univ_three] using
    star_dotProduct_gram_mulVec (𝕜 := ℝ) r ![a,b,1] ![c,d,1]

/-- Visible parts `p,q` are orthogonal to the common unread block. -/
def totalDot (p q : H) (a b : ℝ) (Q : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  ⟪p, q⟫_ℝ + gramForm a b b a Q

def totalNormSq (p : H) (a b : ℝ) (Q : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  ‖p‖ ^ 2 + gramForm a b a b Q

def totalCosine (p q : H) (a b : ℝ) (Q : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  totalDot p q a b Q / (√(totalNormSq p a b Q) * √(totalNormSq q b a Q))

private theorem update_inner (a b c d : ℝ) (r : Fin 3 → E) :
    ⟪update a b r, update c d r⟫_ℝ =
      a*c*‖r 0‖ ^ 2 + b*d*‖r 1‖ ^ 2 + ‖r 2‖ ^ 2 + (a+c)*⟪r 0, r 2⟫_ℝ +
      (b+d)*⟪r 1, r 2⟫_ℝ + (a*d+b*c)*⟪r 0, r 1⟫_ℝ := by
  simp only [update, inner_add_left, inner_add_right, real_inner_smul_left,
    real_inner_smul_right, real_inner_self_eq_norm_sq]
  rw [← real_inner_comm (r 1) (r 0), ← real_inner_comm (r 2) (r 0), ← real_inner_comm (r 2) (r 1)]
  ring

private theorem flattened_shift {r : Fin 3 → E} {v : Fin 3 → V}
    (h : Flattened (r 0) (r 1) (r 2) (v 0) (v 1) (v 2)) (a b c d : ℝ) :
    gramForm a b c d (gram ℝ v) - gramForm a b c d (gram ℝ r) =
      (a*d+b*c) * (⟪v 0, v 1⟫_ℝ - ⟪r 0, r 1⟫_ℝ) := by
  simp only [gramForm_gram, update_inner, h.norm_x, h.norm_y, h.norm_z, h.xz, h.yz]
  ring

theorem flattened_dot_le (p q : H) (a b : ℝ) {r : Fin 3 → E} {v : Fin 3 → V}
    (h : Flattened (r 0) (r 1) (r 2) (v 0) (v 1) (v 2)) :
    totalDot p q a b (gram ℝ v) ≤ totalDot p q a b (gram ℝ r) := by
  apply add_le_add_right
  apply sub_nonpos.mp
  rw [flattened_shift h]
  exact mul_nonpos_of_nonneg_of_nonpos (add_nonneg (mul_self_nonneg a) (mul_self_nonneg b)) (sub_nonpos.mpr h.xy)

omit [InnerProductSpace ℝ H] in
theorem flattened_normSq_ge (p : H) {a b : ℝ} (hab : a*b ≤ 0) {r : Fin 3 → E} {v : Fin 3 → V}
    (h : Flattened (r 0) (r 1) (r 2) (v 0) (v 1) (v 2)) :
    totalNormSq p a b (gram ℝ r) ≤ totalNormSq p a b (gram ℝ v) := by
  apply add_le_add_right
  apply sub_nonneg.mp
  rw [flattened_shift h, mul_comm b a]
  exact mul_nonneg_of_nonpos_of_nonpos (add_nonpos hab hab) (sub_nonpos.mpr h.xy)

private theorem normSq_pos_of_dot_pos (p q : H) (a b : ℝ) (r : Fin 3 → E)
    (hpos : 0 < totalDot p q a b (gram ℝ r)) :
    0 < totalNormSq p a b (gram ℝ r) ∧ 0 < totalNormSq q b a (gram ℝ r) := by
  simp only [totalDot, totalNormSq, gramForm_gram, real_inner_self_eq_norm_sq] at *
  constructor
  · by_contra! hn
    have hp : p = 0 := norm_eq_zero.mp (by nlinarith [sq_nonneg ‖update a b r‖, norm_nonneg p])
    have hu : update a b r = 0 := norm_eq_zero.mp (by nlinarith [sq_nonneg ‖p‖, norm_nonneg (update a b r)])
    simp [hp, hu] at hpos
  · by_contra! hn
    have hq : q = 0 := norm_eq_zero.mp (by nlinarith [sq_nonneg ‖update b a r‖, norm_nonneg q])
    have hu : update b a r = 0 := norm_eq_zero.mp (by nlinarith [sq_nonneg ‖q‖, norm_nonneg (update b a r)])
    simp [hq, hu] at hpos

theorem denom_pos_of_dot_pos (p q : H) (a b : ℝ) (r : Fin 3 → E)
    (hpos : 0 < totalDot p q a b (gram ℝ r)) :
    0 < √(totalNormSq p a b (gram ℝ r)) * √(totalNormSq q b a (gram ℝ r)) := by
  obtain ⟨hx, hy⟩ := normSq_pos_of_dot_pos p q a b r hpos
  exact mul_pos (Real.sqrt_pos.mpr hx) (Real.sqrt_pos.mpr hy)

/-- Pushing the exchange rows apart lowers the dot and raises both squared norms.
For positive dot this gives the comparison of the actual cosine values. -/
theorem flattened_cosine_le (p q : H) {a b : ℝ} (hab : a*b ≤ 0) {r : Fin 3 → E} {v : Fin 3 → V}
    (h : Flattened (r 0) (r 1) (r 2) (v 0) (v 1) (v 2))
    (hpos : 0 < totalDot p q a b (gram ℝ r)) :
    totalCosine p q a b (gram ℝ v) ≤ totalCosine p q a b (gram ℝ r) := by
  exact div_le_div₀ hpos.le (flattened_dot_le p q a b h) (denom_pos_of_dot_pos p q a b r hpos)
    (mul_le_mul (Real.sqrt_le_sqrt (flattened_normSq_ge p hab h))
      (Real.sqrt_le_sqrt (flattened_normSq_ge q (mul_comm b a ▸ hab) h))
      (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))

end GradientSelection.Centered
