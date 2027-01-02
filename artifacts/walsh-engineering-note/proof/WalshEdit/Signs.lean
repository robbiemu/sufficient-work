module

public import WalshCover
import Mathlib.Tactic.NormNum

/-!
# A missing parity forces a common sign on every watched row of the pair
-/

public section

namespace WalshEdit

open WalshCover

private theorem bit_cases : ∀ b : ZMod 2, b = 0 ∨ b = 1 := by decide

private theorem common_sign {u v b : ZMod 2} (h : u + v ≠ b) :
    (-1 : ℝ) ^ v.val * (if b = 0 then -1 else 1) = (-1) ^ u.val := by
  rcases bit_cases u with rfl | rfl <;> rcases bit_cases v with rfl | rfl <;>
    rcases bit_cases b with rfl | rfl <;> first | exact (h (by decide)).elim |
      norm_num [ZMod.val_one]

/-- Keep the first 1,609 columns but allow every row, even when n exceeds 2^11. -/
theorem missed_pair {n : ℕ} (hn : 1609 ≤ n) (N : Fin n → Finset (Fin n))
    (hdeg : ∀ x, (N x).card ≤ 2) (hne : ∀ x, (N x).Nonempty) :
    ∃ x z : Fin n, x ≠ z ∧ ∃ s : ℝ, (s = 1 ∨ s = -1) ∧
      ∀ y, (y ∈ N x ∨ y ∈ N z) → minor n y z * s = minor n y x := by
  let label (y : Fin n) (i : Fin 11) := bit y.val i.val
  let embed := Fin.castLE hn
  have short (x : Fin 1609) : (embed x).val < 2 ^ 11 :=
    x.isLt.trans_le (by decide : 1609 ≤ 2 ^ 11)
  have missing : ¬ ∀ x z : Fin 1609, x ≠ z → ∀ b : ZMod 2,
      ∃ y, (y ∈ N (embed x) ∨ y ∈ N (embed z)) ∧
        (∑ i, (label (embed x) i + label (embed z) i) * label y i) = b := by
    intro seen
    have h := twoSignBound (label ∘ embed) label (N ∘ embed)
      (fun x => hne (embed x)) (fun x => hdeg (embed x)) seen
    rw [Fintype.card_fin, eleven_bits] at h
    exact (by decide : ¬ 1609 ≤ 1608) h
  obtain ⟨x, hx⟩ := not_forall.mp missing
  obtain ⟨z, hz⟩ := not_forall.mp hx
  obtain ⟨hxz, h⟩ := not_imp.mp hz
  obtain ⟨b, hb⟩ := not_forall.mp h
  refine ⟨embed x, embed z, (Fin.castLE_injective hn).ne hxz,
    if b = 0 then -1 else 1, by split <;> simp, ?_⟩
  intro y hy
  rw [minor_apply_low y (embed z) (short z), minor_apply_low y (embed x) (short x)]
  apply common_sign
  intro heq
  apply hb
  refine ⟨y, hy, ?_⟩
  simp only [label, add_mul, Finset.sum_add_distrib]
  exact heq

end WalshEdit
