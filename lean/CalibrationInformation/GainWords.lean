module

public import Mathlib.Data.Fin.Tuple.Basic
public import Mathlib.Data.Fintype.BigOperators

/-! The fixed-bank construction chooses a common shift, a unique largest private
digit, and independent ordinary digits at all other labels. -/

@[expose] public section

namespace CalibrationInformation

namespace GainWords

/-- There are `other + 1` tiles. The distinguished digit equals `ordinary`, one above
the largest allowed ordinary digit. The same public translation was removed at every label. -/
abbrev Word (shifts ordinary other : ℕ) :=
  Fin shifts × (Fin (other + 1) × (Fin other → Fin ordinary))

variable {shifts ordinary other : ℕ}

def vector (w : Word shifts ordinary other) (i : Fin (other + 1)) : ℕ :=
  w.1.val + w.2.1.insertNth (α := fun _ ↦ ℕ) ordinary (fun j ↦ (w.2.2 j).val) i

@[simp] theorem at_top (w : Word shifts ordinary other) :
    vector w w.2.1 = w.1.val + ordinary := by simp [vector]

@[simp] theorem at_other (w : Word shifts ordinary other) (j : Fin other) :
    vector w (w.2.1.succAbove j) = w.1.val + (w.2.2 j).val := by simp [vector]

private theorem below_top (w : Word shifts ordinary other) {i : Fin (other + 1)}
    (hi : i ≠ w.2.1) : vector w i < w.1.val + ordinary := by
  obtain ⟨j, rfl⟩ := Fin.exists_succAbove_eq hi
  simp

private theorem le_top (w : Word shifts ordinary other) (i : Fin (other + 1)) :
    vector w i ≤ w.1.val + ordinary := by
  by_cases hi : i = w.2.1
  · simp [hi]
  · exact (below_top w hi).le

/-- The maximum recovers the shift, its unique location recovers the label, and
subtracting the shift recovers all other digits. -/
theorem vector_injective : Function.Injective (@vector shifts ordinary other) := by
  rintro ⟨x, i, u⟩ ⟨y, j, v⟩ heq
  have hxy := le_top (y, j, v) i
  have hyx := le_top (x, i, u) j
  rw [← congrFun heq i, at_top] at hxy
  rw [congrFun heq j, at_top] at hyx
  have hshift : x = y := Fin.ext (by simpa using le_antisymm hxy hyx)
  subst y
  have hlabel : i = j := by
    by_contra hne
    have hlt := below_top (x, j, v) hne
    rw [← congrFun heq i, at_top] at hlt
    exact (lt_irrefl _) hlt
  subst j
  have hdigits : u = v := by
    funext k
    apply Fin.ext
    simpa [vector] using congrFun heq (i.succAbove k)
  rw [hdigits]

theorem card_words (shifts ordinary other : ℕ) :
    Fintype.card (Word shifts ordinary other) = shifts * (other + 1) * ordinary ^ other := by
  simp [Word, Nat.mul_assoc]

end GainWords

end CalibrationInformation
