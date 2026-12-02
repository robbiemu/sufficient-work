module

public import GaugeFloors.Stochastic.Law
public import FixedGridQuantization.Saturation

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
    (hV : IntegerTernary V) (hUV : U * V = maximumCode) (i j l : n) : U i j * V j l = 1 :=
  FixedGridQuantization.ternary_channel_eq_of_saturated_entry hU hV i j l
    (by rw [hUV]; rfl)

theorem saturation_forces_channelSigns {U V : Matrix n n ℤ} (hU : IntegerTernary U)
    (hV : IntegerTernary V) (hUV : U * V = maximumCode) (anchor : n) :
    ∃ s : n → ℤ, (∀ j, s j = -1 ∨ s j = 1) ∧
      (∀ i j, U i j = s j) ∧ (∀ j l, V j l = s j) :=
  FixedGridQuantization.signs_of_saturated_block hU hV
    (fun i l ↦ by rw [hUV]; rfl) anchor anchor

end GaugeFloors.EndpointCoupling
