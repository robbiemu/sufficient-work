import RelativeMenu.Costs

namespace RelativeMenu
open LossRectangles

/-- First grid position satisfying the test for two nonnegative cost differences. -/
def firstPosition (D a b : Nat) := if a + b = 0 then 0 else (D*a + (a+b-1)) / (a+b)

theorem firstPosition_le_iff (D j a b : Nat) (bound : j ≤ D) :
    firstPosition D a b ≤ j ↔ (D-j)*a ≤ j*b := by
  by_cases zero : a + b = 0
  · have ha : a = 0 := by omega
    have hb : b = 0 := by omega
    simp [firstPosition, ha, hb]
  · have positive : 0 < a+b := by omega
    have decomp : (D-j)*a + j*a = D*a := by rw [← Nat.add_mul, Nat.sub_add_cancel bound]
    rw [firstPosition, ite_eq_right zero, ← Nat.lt_succ_iff, Nat.div_lt_iff_lt_mul positive,
      Nat.succ_mul, Nat.mul_add]
    omega

theorem firstPositions_eq_iff (D a b c e : Nat) :
    firstPosition D a b = firstPosition D c e ↔
    ∀ j ≤ D, ((D-j)*a ≤ j*b ↔ (D-j)*c ≤ j*e) := by
  have within (u v : Nat) : firstPosition D u v ≤ D :=
    (firstPosition_le_iff D D u v (Nat.le_refl _)).mpr (by simp)
  constructor
  · intro eqn j hj
    rw [← firstPosition_le_iff D j a b hj, ← firstPosition_le_iff D j c e hj, eqn]
  · intro same
    have transfer (j : Nat) (hj : j ≤ D) : firstPosition D a b ≤ j ↔ firstPosition D c e ≤ j := by
      simpa only [firstPosition_le_iff D j _ _ hj] using same j hj
    exact Nat.le_antisymm ((transfer _ (within c e)).mpr (Nat.le_refl _))
      ((transfer _ (within a b)).mp (Nat.le_refl _))

/-- When the anchors bound a listed mask's costs, its differences are natural numbers. -/
theorem fits_iff_switch {n D j : Nat} (hj : j ≤ D) (cost : Values n) (r q m : Mask n)
    (low : total cost r ≤ total cost m) (high : total cost m ≤ total cost q) :
    fits (D-j) j cost r q m ↔
    firstPosition D (total cost m - total cost r) (total cost q - total cost m) ≤ j := by
  rw [firstPosition_le_iff D j _ _ hj]
  have l := congrArg (fun k => (D-j)*k) (Nat.sub_add_cancel low)
  have h := congrArg (fun k => j*k) (Nat.sub_add_cancel high)
  simp only [Nat.mul_add] at l h
  unfold fits
  omega

end RelativeMenu
