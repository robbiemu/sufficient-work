module

public import WalshCover.Minor.Entries
public import WalshCover.Observation
import Mathlib.Tactic.NormNum

/-!
# A graph that hits every support rectangle must see both signs

Only two columns need short labels. Even when the table is larger, the
neighbors stay unrestricted. The rows contribute just their low bits.
-/

@[expose] public section

namespace WalshCover

private theorem bit_cases : ∀ b : ZMod 2, b = 0 ∨ b = 1 := by decide

/-- Addition detects agreement (bit 0), subtraction detects disagreement (bit 1). -/
private theorem sign_test {u v b : ZMod 2}
    (hne : (-1 : ℝ) ^ u.val + (-1) ^ v.val * (-1) ^ b.val ≠ 0) :
    u + v = b := by
  rcases bit_cases u with rfl | rfl <;> rcases bit_cases v with rfl | rfl <;>
    rcases bit_cases b with rfl | rfl <;> first | decide | norm_num [ZMod.val_one] at hne

/-- Test the sum and the difference of the two coordinate vectors. -/
theorem Hits.both_signs {n a : ℕ} {N : Fin n → Finset (Fin n)}
    (hit : Hits (minor n) N) (x z : Fin n)
    (hx : x.val < 2 ^ a) (hz : z.val < 2 ^ a) (hxz : x ≠ z) (b : ZMod 2) :
    ∃ y, (y ∈ N x ∨ y ∈ N z) ∧
      (∑ i : Fin a, (bit x.val i.val + bit z.val i.val) * bit y.val i.val) = b := by
  let f : Fin n → ℝ := Pi.single x 1 + Pi.single z ((-1) ^ b.val)
  have hf : f ≠ 0 := by
    intro h
    simpa [f, Pi.single_eq_of_ne hxz] using congrFun h x
  obtain ⟨w, y, hy, hw, hout⟩ := hit f hf
  refine ⟨y, ?_, ?_⟩
  · by_cases h : w = x
    · exact Or.inl (h ▸ hy)
    by_cases h' : w = z
    · exact Or.inr (h' ▸ hy)
    exact (hw (by simp [f, Pi.single_eq_of_ne h, Pi.single_eq_of_ne h'])).elim
  · unfold f at hout
    rw [Matrix.mulVec_add, Matrix.mulVec_single_one,
      Matrix.mulVec_single] at hout
    change minor n y x + minor n y z * (-1) ^ b.val ≠ 0 at hout
    rw [minor_apply_low y x hx, minor_apply_low y z hz] at hout
    simp only [add_mul, Finset.sum_add_distrib]
    exact sign_test hout

end WalshCover
