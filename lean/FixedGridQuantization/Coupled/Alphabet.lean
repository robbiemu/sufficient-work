module

public import FixedGridQuantization.Coupled.Coordinates
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Algebraic restrictions on rounded two-by-two products. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

def FiveLevel (z : ℝ) : Prop := z = -2 ∨ z = -1 ∨ z = 0 ∨ z = 1 ∨ z = 2

private def Digit (x : ℝ) : Prop := x = -1 ∨ x = 0 ∨ x = 1

private theorem digit_mul {x y : ℝ} (hx : Digit x) (hy : Digit y) : Digit (x*y) := by
  rcases hx with rfl | rfl | rfl <;> rcases hy with rfl | rfl | rfl <;> norm_num [Digit]

private theorem digit_add {x y : ℝ} (hx : Digit x) (hy : Digit y) : FiveLevel (x+y) := by
  rcases hx with rfl | rfl | rfl <;> rcases hy with rfl | rfl | rfl <;> norm_num [FiveLevel]

theorem alphabet_entry {Z : Mat₂} (h : ProductAlphabet (k := Fin 2) Z) (i j : Fin 2) :
    FiveLevel (Z i j) := by
  obtain ⟨U, V, hU, hV, rfl⟩ := h
  rw [Matrix.mul_apply, Fin.sum_univ_two]
  exact digit_add (digit_mul (hU _ _) (hV _ _)) (digit_mul (hU _ _) (hV _ _))

private theorem digit_le_one {x : ℝ} (h : Digit x) : x ≤ 1 := by
  rcases h with rfl | rfl | rfl <;> norm_num

private theorem unit_match {x y : ℝ} (hx : Digit x) (hy : Digit y) (he : x*y=1) :
    x=y ∧ (x = -1 ∨ x = 1) := by
  rcases hx with rfl | rfl | rfl <;> rcases hy with rfl | rfl | rfl <;> norm_num at *

/-- Saturating both diagonals forces common off-diagonals equal to −2, 0, or 2. -/
theorem saturated_diagonals {Z : Mat₂} (h : ProductAlphabet (k := Fin 2) Z)
    (ha : Z 0 0 = 2) (hd : Z 1 1 = 2) :
    Z 0 1 = Z 1 0 ∧ (Z 0 1 = -2 ∨ Z 0 1 = 0 ∨ Z 0 1 = 2) := by
  obtain ⟨U, V, hU, hV, rfl⟩ := h
  have channel (i : Fin 2) (hi : (U*V) i i = 2) (j : Fin 2) :
      U i j = V j i ∧ (U i j = -1 ∨ U i j = 1) := by
    apply unit_match (hU _ _) (hV _ _)
    rw [Matrix.mul_apply, Fin.sum_univ_two] at hi
    have h0 := digit_le_one (digit_mul (hU i 0) (hV 0 i))
    have h1 := digit_le_one (digit_mul (hU i 1) (hV 1 i))
    fin_cases j <;> dsimp <;> linarith
  have signs (j : Fin 2) : U 0 j * U 1 j = -1 ∨ U 0 j * U 1 j = 1 := by
    rcases (channel 0 ha j).2 with h0 | h0 <;>
      rcases (channel 1 hd j).2 with h1 | h1 <;> rw [h0,h1] <;> norm_num
  simp only [Matrix.mul_apply, Fin.sum_univ_two, ← (channel 0 ha _).1, ← (channel 1 hd _).1]
  constructor
  · ring
  · rcases signs 0 with h0 | h0 <;> rcases signs 1 with h1 | h1 <;> rw [h0,h1] <;> norm_num

theorem allMaximum_alphabet : ProductAlphabet (k := Fin 2) (allMaximum (Fin 2)) := by
  let U : Mat₂ := Matrix.of fun _ _ ↦ 1
  have hu : TernaryMatrix U := fun _ _ ↦ Or.inr (Or.inr rfl)
  refine ⟨U, U, hu, hu, ?_⟩
  ext i j
  simp [U, Matrix.mul_apply, allMaximum]

theorem loss_two_entries (a b c d : ℝ) (Z : Mat₂) :
    matrixLoss (!![a, b; c, d] : Mat₂) Z =
      (a-Z 0 0)^2 + (b-Z 0 1)^2 + ((c-Z 1 0)^2 + (d-Z 1 1)^2) := by
  simpa only [eta_two] using loss_two a b c d (Z 0 0) (Z 0 1) (Z 1 0) (Z 1 1)

/-- An alphabet symbol is the strictly unique nearest one if all competitors have larger loss. -/
def UniqueNearest (K J : Mat₂) : Prop :=
  ProductAlphabet (k := Fin 2) J ∧ ∀ Z : Mat₂, ProductAlphabet (k := Fin 2) Z → Z ≠ J →
    matrixLoss K J < matrixLoss K Z

end FixedGridQuantization.Coupled
