module

public import FixedGridQuantization.Channels
import Mathlib.Tactic.Ring

/-! Positive rank-one channel banks are equivalent to the positive real factor model. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors

open FixedGridQuantization

variable {n : Type*} [Fintype n]

abbrev ChannelBank (n : Type*) := n → n → n → ℝ

def RealizesChannelBank (K : Matrix n n ℝ) (anchor : n) (t : ℝ) (C : ChannelBank n) : Prop :=
  (∀ l i j, t ≤ C l i j) ∧
    (∀ i j, ∑ l, C l i j = K i j) ∧
    (∀ l i j, C l i j * C l anchor anchor = C l i anchor * C l anchor j)

def FeasiblePositiveFloor (K : Matrix n n ℝ) (t : ℝ) : Prop :=
  ∃ X Y : Matrix n n ℝ, X * Y = K ∧ Above X 0 ∧ Above Y 0 ∧ ∀ i j l, t ≤ X i j * Y j l

theorem positive_floor_iff_channel_bank (K : Matrix n n ℝ) (anchor : n) {t : ℝ} (ht : 0 < t) :
    FeasiblePositiveFloor K t ↔ ∃ C, RealizesChannelBank K anchor t C := by
  constructor
  · rintro ⟨X, Y, hXY, _, _, htXY⟩
    refine ⟨fun l i j ↦ X i l * Y l j, fun l i j ↦ htXY i l j, ?_, ?_⟩
    · intro i j
      rw [← hXY, Matrix.mul_apply]
    · intro l i j
      ring
  · rintro ⟨C, hlo, hsum, hminor⟩
    let X : Matrix n n ℝ := Matrix.of fun i l ↦ C l i anchor
    let Y : Matrix n n ℝ := Matrix.of fun l j ↦ C l anchor j / C l anchor anchor
    have hpos (l i j : n) : 0 < C l i j := ht.trans_le (hlo l i j)
    have hentry (l i j : n) : X i l * Y l j = C l i j := by
      change C l i anchor * (C l anchor j / C l anchor anchor) = _
      rw [← mul_div_assoc]
      exact (div_eq_iff (hpos l anchor anchor).ne').2 (hminor l i j).symm
    refine ⟨X, Y, ?_, fun i l ↦ hpos l i anchor,
      fun l j ↦ div_pos (hpos l anchor j) (hpos l anchor anchor),
      fun i l j ↦ (hentry l i j).symm ▸ hlo l i j⟩
    ext i j
    rw [Matrix.mul_apply, ← hsum i j]
    exact Finset.sum_congr rfl fun l _ ↦ hentry l i j

end GaugeFloors
