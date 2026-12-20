module

public import WalshSigns.Scan.Packing.Polynomial
public import WalshSigns.Scan.Packing.Power
import Mathlib.Tactic.Ring

/-! # Sign tables and block labels

An explicit layout sends each axis of the input to its stored array indices.
The equalities below relate the two summation orders and restore the common
denominator after integer recovery.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {X Y J H : Type} {a b d n U V : ℕ}
  (ax : X ≃ Fin a) (ay : Y ≃ Fin b) (aj : J ≃ Fin d) (ah : H ≃ Fin n)

def reindex (ax : X ≃ Fin a) (aj : J ≃ Fin d) (C : Rows X J) : Rows (Fin a) (Fin d) :=
  ⟨fun i j => C.zero (ax.symm i) (aj.symm j), fun i j => C.one (ax.symm i) (aj.symm j)⟩

def relocate (aj : J ≃ Fin d) (ah : H ≃ Fin n) (s : Blocks J H) :
    Blocks (Fin d) (Fin n) :=
  ⟨fun j => ah (s.dest (aj.symm j)), fun j => s.sign (aj.symm j)⟩

theorem Rows.Bounded.reindex {C : Rows X J} (hC : C.Bounded U) :
    (reindex ax aj C).Bounded U := fun _ _ => hC _ _

theorem Blocks.Valid.relocate {s : Blocks J H} (hs : s.Valid) :
    (relocate aj ah s).Valid := fun _ => hs _

variable [Fintype J] [DecidableEq H]

theorem layout_sum (C : Rows X J) (D : Rows Y J) (s : Blocks J H) (i : X) (l : Y) (h : H) :
    (relocate aj ah s).sum ((reindex ax aj C).entry (reindex ay aj D) (ax i) (ay l)) (ah h) =
      s.sum (C.entry D i l) h := by
  unfold Blocks.sum
  rw [← aj.sum_comp]
  apply Finset.sum_congr rfl
  intro j _
  simp [Blocks.term, reindex, relocate, Rows.entry]

theorem layout_power [Fintype H] (C : Rows X J) (D : Rows Y J)
    (s : Blocks J H) (i : X) (l : Y) (k : ℕ) :
    (relocate aj ah s).power ((reindex ax aj C).entry (reindex ay aj D) (ax i) (ay l)) k =
      s.power (C.entry D i l) k := by
  unfold Blocks.power
  rw [← ah.sum_comp]
  simp only [layout_sum]

noncomputable section

def blockValue (C : Rows X J) (D : Rows Y J) (s : Blocks J H) (R : ℝ)
    (i : X) (l : Y) (h : H) : ℝ :=
  ∑ j, if s.dest j = h then ((C.entry D i l j : ℝ) / R) * (s.sign j : ℝ) else 0

theorem blockValue_swap (C : Rows X J) (D : Rows Y J) (s : Blocks J H) (R : ℝ)
    (i : X) (l : Y) :
    blockValue C D s R i l = blockValue D C s R l i := by
  funext h
  rw [blockValue, blockValue, C.entry_swap D i l]

variable (C : Rows X J) (D : Rows Y J) (s : Blocks J H) {R : ℝ}

theorem blockValue_mul (hR : R ≠ 0) (i : X) (l : Y) (h : H) :
    blockValue C D s R i l h * R = (s.sum (C.entry D i l) h : ℝ) := by
  rw [blockValue, Finset.sum_mul, Blocks.sum, Int.cast_sum]
  apply Finset.sum_congr rfl
  intro j _
  unfold Blocks.term
  split
  · rw [Int.cast_mul, mul_right_comm, div_mul_cancel₀ _ hR, mul_comm]
  · simp

variable [Fintype H]

theorem blockValue_power (hR : R ≠ 0) (i : X) (l : Y) (k : ℕ) :
    (∑ h, blockValue C D s R i l h ^ k) = (s.power (C.entry D i l) k : ℝ) / R^k := by
  rw [eq_div_iff (pow_ne_zero _ hR), Finset.sum_mul, Blocks.power, Int.cast_sum]
  apply Finset.sum_congr rfl
  intro h _
  rw [← mul_pow, blockValue_mul C D s hR, Int.cast_pow]

theorem sum_query (hR : R ≠ 0) (F : Query) (i : X) (l : Y) :
    (∑ h, F.eval (blockValue C D s R i l h)) =
      ∑ j, (F.coefficient j / R^(F.order j)) *
        (s.power (C.entry D i l) (F.order j) : ℝ) := by
  simp_rw [F.expansion]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  rw [← Finset.mul_sum, blockValue_power C D s hR]
  ring

end
end WalshSigns.Scan.Packing
