module

public import FixedGridQuantization.Coupled.Alphabet
public import FixedGridQuantization.Coupled.Floor
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Alphabet bounds throughout the four-dimensional box, including both upper diagonal faces. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

structure Box (a b c d : ℝ) : Prop where
  a_lo : 3/2 < a
  a_hi : a ≤ 2
  b_lo : 1 < b
  b_hi : b < 3/2
  c_lo : 1 < c
  c_hi : c < 3/2
  d_lo : 3/2 < d
  d_hi : d ≤ 2

theorem Box.sector {a b c d : ℝ} (h : Box a b c d) : Sector a b c d :=
  ⟨by linarith [h.b_lo], by linarith [h.c_lo], h.b_hi.trans h.a_lo,
    h.c_hi.trans h.a_lo, h.b_hi.trans h.d_lo, h.c_hi.trans h.d_lo⟩

noncomputable def fullLoss (a b c d : ℝ) : ℝ :=
  (a-2)^2 + (b-2)^2 + ((c-2)^2 + (d-2)^2)

noncomputable def boxOtherLoss (a b c d : ℝ) : ℝ :=
  fullLoss a b c d + 2*min a d + 2*(b+c) - 9

theorem fullLoss_eq (a b c d : ℝ) :
    matrixLoss (!![a, b; c, d] : Mat₂) (allMaximum (Fin 2)) = fullLoss a b c d := by
  rw [maximum_two, loss_two, fullLoss]

private theorem diagonal_nearest {x z : ℝ} (hx : 3/2 < x) (hz : FiveLevel z) :
    (x-2)^2 ≤ (x-z)^2 := by
  rcases hz with rfl | rfl | rfl | rfl | rfl <;> linarith

private theorem diagonal_drop {x z : ℝ} (hx : 3/2 < x) (hz : FiveLevel z) (h : z ≠ 2) :
    (x-1)^2 ≤ (x-z)^2 := by
  rcases hz with rfl | rfl | rfl | rfl | rfl <;> first | contradiction | linarith

private theorem offdiag_nearest {x z : ℝ} (hx : 1 < x) (hx' : x < 3/2) (hz : FiveLevel z) :
    (x-1)^2 ≤ (x-z)^2 := by
  rcases hz with rfl | rfl | rfl | rfl | rfl <;> linarith

/-- Every alphabet element besides the saturated symbol costs at least the loss of
the chart that drops the smaller diagonal. -/
theorem box_other_bound {a b c d : ℝ} (h : Box a b c d) {Z : Mat₂}
    (hZ : ProductAlphabet (k := Fin 2) Z) (hne : Z ≠ allMaximum (Fin 2)) :
    boxOtherLoss a b c d ≤ matrixLoss (!![a, b; c, d] : Mat₂) Z := by
  rw [loss_two_entries, boxOtherLoss, fullLoss]
  have hb := offdiag_nearest h.b_lo h.b_hi (alphabet_entry hZ 0 1)
  have hc := offdiag_nearest h.c_lo h.c_hi (alphabet_entry hZ 1 0)
  by_cases ha : Z 0 0 = 2
  · by_cases hd : Z 1 1 = 2
    · obtain ⟨hoff, hcodes⟩ := saturated_diagonals hZ ha hd
      have hmin : min a d ≤ 2 := (min_le_left _ _).trans h.a_hi
      rcases hcodes with he | he | he
      · rw [ha, hd, ← hoff, he]
        linarith [h.b_lo, h.c_lo]
      · rw [ha, hd, ← hoff, he]
        linarith [h.b_lo, h.c_lo]
      · exfalso
        apply hne
        rw [← eta_two Z, maximum_two, ha, hd, ← hoff, he]
    · rw [ha]
      linarith only [hb, hc, diagonal_drop h.d_lo (alphabet_entry hZ 1 1) hd, min_le_right a d]
  · linarith only [hb, hc, diagonal_drop h.a_lo (alphabet_entry hZ 0 0) ha,
      diagonal_nearest h.d_lo (alphabet_entry hZ 1 1), min_le_left a d]

end FixedGridQuantization.Coupled
