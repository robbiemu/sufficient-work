module

public import FixedGridQuantization.Ternary
import Mathlib.Tactic.NormNum

/-! A saturated entry exhausts the cap in every inner channel. In a ternary
block, saturation of all entries also fixes the common sign in each channel. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

variable {R m k n : Type*} [Ring R] [LinearOrder R] [IsStrictOrderedRing R] [Fintype k]

theorem channel_eq_of_saturated_entry {U : Matrix m k R} {V : Matrix k n R}
    (i : m) (j : k) (l : n) (cap : R) (hcap : ∀ a, U i a * V a l ≤ cap)
    (h : (U * V) i l = (Fintype.card k : R) * cap) :
    U i j * V j l = cap := by
  have hsum : ∑ a, U i a * V a l = ∑ _ : k, cap := by
    simpa [Matrix.mul_apply, nsmul_eq_mul] using h
  by_contra hne
  exact (Finset.sum_lt_sum (fun a _ ↦ hcap a)
    ⟨j, Finset.mem_univ _, lt_of_le_of_ne (hcap j) hne⟩).ne hsum

theorem ternary_channel_eq_of_saturated_entry {U : Matrix m k R} {V : Matrix k n R}
    (hU : ∀ i j, U i j = -1 ∨ U i j = 0 ∨ U i j = 1)
    (hV : ∀ j l, V j l = -1 ∨ V j l = 0 ∨ V j l = 1)
    (i : m) (j : k) (l : n) (h : (U * V) i l = Fintype.card k) :
    U i j * V j l = 1 := by
  apply channel_eq_of_saturated_entry i j l 1 _ (by simpa using h)
  intro a
  rcases hU i a with h₁ | h₁ | h₁ <;> rcases hV a l with h₂ | h₂ | h₂ <;>
    rw [h₁, h₂] <;> norm_num

theorem signs_of_saturated_block {U : Matrix m k R} {V : Matrix k n R}
    (hU : ∀ i j, U i j = -1 ∨ U i j = 0 ∨ U i j = 1)
    (hV : ∀ j l, V j l = -1 ∨ V j l = 0 ∨ V j l = 1)
    (h : ∀ i l, (U * V) i l = Fintype.card k) (i₀ : m) (l₀ : n) :
    ∃ s : k → R, (∀ j, s j = -1 ∨ s j = 1) ∧
      (∀ i j, U i j = s j) ∧ (∀ j l, V j l = s j) := by
  have hprod i j l := ternary_channel_eq_of_saturated_entry hU hV i j l (h i l)
  let s (j : k) := U i₀ j
  have hs (j : k) : s j = -1 ∨ s j = 1 := by
    rcases hU i₀ j with hneg | hzero | hpos
    · exact Or.inl hneg
    · have hp := hprod i₀ j l₀
      simp [hzero] at hp
    · exact Or.inr hpos
  have hsq (j : k) : s j * s j = 1 := by rcases hs j with hz | hz <;> simp [hz]
  have hright (j : k) (l : n) : V j l = s j := by
    have hp : s j * V j l = 1 := hprod i₀ j l
    calc
      _ = (s j * s j) * V j l := by rw [hsq, one_mul]
      _ = _ := by rw [mul_assoc, hp, mul_one]
  refine ⟨s, hs, ?_, hright⟩
  intro i j
  have hp := hprod i j l₀
  rw [hright] at hp
  calc
    _ = U i j * (s j * s j) := by rw [hsq, mul_one]
    _ = _ := by rw [← mul_assoc, hp, one_mul]

end FixedGridQuantization
