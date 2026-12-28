module

public import CalibrationInformation.Necessary.Subfamily.Codecs

/-! The post-proof corollary of Theorem 3 on the same physical BF16 bank.
For fixed-width, capped prefix-free and pointwise zero-error packets, freeing
the first offset costs exactly 1,038 bits for a priced reply and zero for a mask. -/

@[expose] public section

namespace CalibrationInformation.Necessary.Subfamily

set_option exponentiation.threshold 1200

variable {g k : ℕ}

def maskBits (g : ℕ) : ℕ := 1038 + 488*g + Nat.clog 2 g.factorial

theorem book_card (g : ℕ) : Fintype.card (Book g) = 2^(1038+488*g) * g.factorial := by
  change Fintype.card (Equiv.Perm (Fin g) × (Fin g → Word) × Offset) = _
  rw [Fintype.card_prod, Fintype.card_perm, Fintype.card_fin, Fintype.card_prod,
    Fintype.card_fun, word_card, Fintype.card_fin, Fintype.card_fin, ← pow_mul, pow_add]
  ac_rfl

private theorem price_card (g : ℕ) (released : Bool) :
    Fintype.card (Book g × FirstField released) = 2^(1038+488*g+firstBits released) * g.factorial := by
  rw [Fintype.card_prod, book_card, Fintype.card_fin, pow_add 2 _ (firstBits released)]
  ac_rfl

private theorem fits (g b n : ℕ) : 2^b * g.factorial ≤ 2^n ↔ b + Nat.clog 2 g.factorial ≤ n := by
  by_cases h : b ≤ n
  · obtain ⟨m,rfl⟩ := Nat.exists_eq_add_of_le h
    rw [pow_add, mul_le_mul_iff_right₀ (by positivity : (0 : ℕ) < 2^b),
      Nat.add_le_add_iff_left, Nat.clog_le_iff_le_pow (by decide : 1 < 2)]
  · have small : 2^n < 2^b := Nat.pow_lt_pow_right (by decide) (by omega)
    have many : 2^b ≤ 2^b * g.factorial := Nat.le_mul_of_pos_right _ (Nat.factorial_pos g)
    exact iff_of_false (not_le.mpr (small.trans_le many)) (by omega)

/-- Exact mask-only width for either first-offset choice. -/
theorem mask_width (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (released : Bool) :
    (masks hk released).ExactWidth (maskBits g) := by
  apply (maskCode hg₀ hg hk released).exactWidth
  intro bits
  rw [book_card, fits, maskBits]

/-- A priced reply additionally retains precisely the bits of the free first offset. -/
theorem priced_width (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (released : Bool) :
    (priced hk released).ExactWidth (maskBits g + firstBits released) := by
  apply (pricedCode hg₀ hg hk released).exactWidth
  intro bits
  rw [price_card, fits, maskBits]
  omega

/-- With the first words zero, a fixed zero offset costs neither service any
extra bits. Releasing it adds 1,038 bits to the priced service alone. -/
theorem first_offset_release (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) :
    (masks hk false).ExactWidth (maskBits g) ∧ (priced hk false).ExactWidth (maskBits g) ∧
    (masks hk true).ExactWidth (maskBits g) ∧ (priced hk true).ExactWidth (maskBits g + 1038) :=
  ⟨mask_width hg₀ hg hk false, priced_width hg₀ hg hk false,
    mask_width hg₀ hg hk true, priced_width hg₀ hg hk true⟩

end CalibrationInformation.Necessary.Subfamily
