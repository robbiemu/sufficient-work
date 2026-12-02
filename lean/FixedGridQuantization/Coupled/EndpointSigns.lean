module

public import FixedGridQuantization.Coupled.Coordinates
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Sign normalization for signed endpoint grids with either boundary convention. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

/-- The sign-symmetric tie rule chooses whether the endpoint cell includes its boundary. -/
def Clears (closed : Bool) (threshold coefficient : ℝ) : Prop :=
  if closed then threshold ≤ coefficient else threshold < coefficient

theorem Clears.le {c : Bool} {t x : ℝ} (h : Clears c t x) : t ≤ x := by
  cases c
  · exact le_of_lt h
  · exact h

theorem clears_of_lt {c : Bool} {t x : ℝ} (h : t < x) : Clears c t x := by
  cases c
  · exact h
  · exact h.le

/-- Only these properties of a component quantizer enter the endpoint theorem. -/
structure EndpointGrid where
  quantize : ℝ → ℝ
  level : ℝ
  threshold : ℝ
  closed : Bool
  level_pos : 0 < level
  threshold_pos : 0 < threshold
  bound : ∀ x, |quantize x| ≤ level
  odd : ∀ x, quantize (-x) = -quantize x
  endpoint : ∀ x, quantize x = level ↔ Clears closed threshold x

/-- The actual rounded product must reach its positive endpoint in every entry. -/
def EndpointAttainable (g h : EndpointGrid) (K : Mat₂) : Prop :=
  ∃ X Y : Mat₂, X*Y=K ∧ X.map g.quantize * Y.map h.quantize =
    Matrix.of fun _ _ ↦ 2*g.level*h.level

private theorem product_cap {x y L M : ℝ} (hx : |x| ≤ L) (hy : |y| ≤ M) :
    x*y ≤ L*M :=
  (le_abs_self _).trans <| (abs_mul x y).le.trans <|
    mul_le_mul hx hy (abs_nonneg _) ((abs_nonneg _).trans hx)

private theorem endpoint_pair {x y L M : ℝ} (hL : 0 < L) (hM : 0 < M)
    (hx : |x| ≤ L) (hy : |y| ≤ M) (he : x*y=L*M) :
    (x=L ∧ y=M) ∨ (x = -L ∧ y = -M) := by
  have habs : L*M ≤ |x| * M := by
    calc
      _ = |x*y| := by rw [he, abs_of_pos (mul_pos hL hM)]
      _ ≤ _ := (abs_mul x y).le.trans (mul_le_mul_of_nonneg_left hy (abs_nonneg _))
  have hex := hx.antisymm (le_of_mul_le_mul_right habs hM)
  by_cases hsign : 0 ≤ x
  · rw [abs_of_nonneg hsign] at hex
    exact Or.inl ⟨hex, mul_left_cancel₀ hL.ne' (hex ▸ he)⟩
  · rw [abs_of_nonpos (le_of_not_ge hsign)] at hex
    have ex : x = -L := by linarith only [hex]
    refine Or.inr ⟨ex, mul_left_cancel₀ hL.ne' ?_⟩
    rw [ex] at he
    linarith only [he]

private theorem EndpointGrid.positive_input (g : EndpointGrid) {x : ℝ}
    (h : g.quantize x = g.level) : 0 < x :=
  g.threshold_pos.trans_le ((g.endpoint _).1 h).le

private theorem EndpointGrid.negative_input (g : EndpointGrid) {x : ℝ}
    (h : g.quantize x = -g.level) : x < 0 := by
  have he : g.quantize (-x) = g.level := by rw [g.odd, h, neg_neg]
  have hp := g.positive_input he
  linarith only [hp]

private theorem EndpointGrid.abs_clears (g : EndpointGrid) {x : ℝ}
    (h : g.quantize x = g.level ∨ g.quantize x = -g.level) : Clears g.closed g.threshold |x| := by
  apply (g.endpoint _).1
  rcases h with h | h
  · rwa [abs_of_pos (g.positive_input h)]
  · rw [abs_of_neg (g.negative_input h), g.odd, h, neg_neg]

/-- Saturation forces matched signs in each channel. Taking absolute values
therefore preserves each real contribution and clears both endpoint cells. -/
theorem endpoint_signs (g h : EndpointGrid) (K : Mat₂) :
    EndpointAttainable g h K ↔ ∃ X Y : Mat₂, X*Y = K ∧
      (∀ i j, Clears g.closed g.threshold (X i j)) ∧ (∀ j l, Clears h.closed h.threshold (Y j l)) := by
  constructor
  · rintro ⟨X,Y,hK,hr⟩
    have cap (i j l : Fin 2) := product_cap (g.bound (X i j)) (h.bound (Y j l))
    have matched (i j l : Fin 2) :
        (g.quantize (X i j) = g.level ∧ h.quantize (Y j l) = h.level) ∨
        (g.quantize (X i j) = -g.level ∧ h.quantize (Y j l) = -h.level) := by
      apply endpoint_pair g.level_pos h.level_pos (g.bound _) (h.bound _)
      have s := congrArg (fun M : Mat₂ ↦ M i l) hr
      simp only [Matrix.mul_apply, Matrix.map_apply, Matrix.of_apply, Fin.sum_univ_two] at s
      fin_cases j <;> dsimp <;> linarith only [s, cap i 0 l, cap i 1 l]
    refine ⟨X.map abs, Y.map abs, ?_, ?_, ?_⟩
    · rw [← hK]
      ext i l
      simp only [Matrix.mul_apply, Matrix.map_apply]
      apply Finset.sum_congr rfl
      intro j _
      rw [← abs_mul]
      rcases matched i j l with ⟨hx,hy⟩ | ⟨hx,hy⟩
      · exact abs_of_pos (mul_pos (g.positive_input hx) (h.positive_input hy))
      · exact abs_of_pos (mul_pos_of_neg_of_neg (g.negative_input hx) (h.negative_input hy))
    · intro i j
      exact g.abs_clears ((matched i j 0).imp And.left And.left)
    · intro j l
      exact h.abs_clears ((matched 0 j l).imp And.right And.right)
  · rintro ⟨X,Y,hK,hX,hY⟩
    refine ⟨X,Y,hK,?_⟩
    ext i l
    simp only [Matrix.mul_apply, Matrix.map_apply, Matrix.of_apply, Fin.sum_univ_two,
      fun i j ↦ (g.endpoint _).2 (hX i j), fun j l ↦ (h.endpoint _).2 (hY j l)]
    ring

end FixedGridQuantization.Coupled
