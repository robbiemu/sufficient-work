module

public import GaugeFloors.Stochastic.Law
import Mathlib.Tactic.NormNum

/-! A saturated product determines the signs of both endpoint code matrices channel by channel. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors.EndpointCoupling

open Stochastic

variable {n Ω : Type*} [Fintype n] [Fintype Ω]

def maximumCode : Matrix n n ℤ :=
  Matrix.of fun _ _ ↦ Fintype.card n

def IntegerTernary (U : Matrix n n ℤ) : Prop :=
  ∀ i j, U i j = -1 ∨ U i j = 0 ∨ U i j = 1

omit [Fintype n] in
theorem roundedCode_ternary {μ : Law Ω} {X : Matrix n n ℝ} (U : Rounding μ X) (a : Ω) :
    IntegerTernary (U.code a) := by
  intro i j
  rcases U.adjacent a i j with h | h | h
  · exact Or.inr (Or.inl h)
  · exact Or.inr (Or.inr h.1)
  · exact Or.inl h.1

theorem saturation_forces_channelProducts {U V : Matrix n n ℤ} (hU : IntegerTernary U)
    (hV : IntegerTernary V) (hUV : U * V = maximumCode) (i j l : n) : U i j * V j l = 1 := by
  have hsum : ∑ k, U i k * V k l = ∑ _ : n, (1 : ℤ) := by
    simpa [Matrix.mul_apply, maximumCode] using congrArg (fun M : Matrix n n ℤ ↦ M i l) hUV
  have hle (k : n) : U i k * V k l ≤ 1 := by
    rcases hU i k with h | h | h <;> rcases hV k l with h' | h' | h' <;>
      rw [h, h'] <;> norm_num
  by_contra hne
  exact (Finset.sum_lt_sum (fun k _ ↦ hle k) ⟨j, Finset.mem_univ _, lt_of_le_of_ne (hle j) hne⟩).ne hsum

theorem saturation_forces_channelSigns {U V : Matrix n n ℤ} (hU : IntegerTernary U)
    (hV : IntegerTernary V) (hUV : U * V = maximumCode) (anchor : n) :
    ∃ s : n → ℤ, (∀ j, s j = -1 ∨ s j = 1) ∧
      (∀ i j, U i j = s j) ∧ (∀ j l, V j l = s j) := by
  let s (j : n) := U anchor j
  have hs (j : n) : s j = -1 ∨ s j = 1 := by
    rcases hU anchor j with h | h | h
    · exact Or.inl h
    · have hprod := saturation_forces_channelProducts hU hV hUV anchor j anchor
      simp [h] at hprod
    · exact Or.inr h
  have hs2 (j : n) : s j * s j = 1 := by rcases hs j with he | he <;> simp [he]
  have hright (j l : n) : V j l = s j := by
    have h := saturation_forces_channelProducts hU hV hUV anchor j l
    change s j * V j l = 1 at h
    calc
      _ = (s j * s j) * V j l := by rw [hs2, one_mul]
      _ = _ := by rw [mul_assoc, h, mul_one]
  refine ⟨s, hs, ?_, hright⟩
  intro i j
  have h := saturation_forces_channelProducts hU hV hUV i j anchor
  rw [hright] at h
  calc
    _ = U i j * (s j * s j) := by rw [hs2, mul_one]
    _ = _ := by rw [← mul_assoc, h, one_mul]

end GaugeFloors.EndpointCoupling
