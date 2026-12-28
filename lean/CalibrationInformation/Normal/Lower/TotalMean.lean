module

public import CalibrationInformation.Normal.Lower.WordMean

/-! Convert the two uniform means on the common shifts and the conditional
mean over the private labels into the signed total over all words. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset
open scoped BigOperators

theorem total_travel {α β : Type*} [Fintype α] [Fintype β] [Nonempty α] [Nonempty β]
    (common privatePart : α → ℚ) (travel : α × β → ℚ)
    (hc : (Fintype.card α : ℚ)*(7057383/1000) ≤ ∑ s, common s)
    (hp : (Fintype.card α : ℚ)*(251730/1000) ≤ ∑ s, privatePart s)
    (h : ∀ s, common s+privatePart s-27 ≤ 𝔼 q : β, travel (s,q)) :
    (Fintype.card (α × β) : ℚ)*7282 ≤ ∑ w, travel w := by
  have cp : (0:ℚ) < Fintype.card α := by exact_mod_cast (Fintype.card_pos : 0 < Fintype.card α)
  have cprod : (0:ℚ) < Fintype.card (α × β) := by
    exact_mod_cast (Fintype.card_pos : 0 < Fintype.card (α × β))
  have mc : 7057383/1000 ≤ 𝔼 s, common s := by
    rw [Fintype.expect_eq_sum_div_card]
    exact (le_div_iff₀ cp).mpr (by rwa [mul_comm])
  have mp : 251730/1000 ≤ 𝔼 s, privatePart s := by
    rw [Fintype.expect_eq_sum_div_card]
    exact (le_div_iff₀ cp).mpr (by rwa [mul_comm])
  have all := expect_le_expect (s := (univ : Finset α)) (fun s _ ↦ h s)
  rw [expect_sub_distrib,expect_add_distrib,Fintype.expect_const,←expect_prod travel] at all
  have av : 7282 ≤ 𝔼 w, travel w := by linarith
  rw [Fintype.expect_eq_sum_div_card] at av
  simpa only [mul_comm (7282:ℚ)] using (le_div_iff₀ cprod).mp av

end CalibrationInformation.Normal.Lower
