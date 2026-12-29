module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! H1c. A distance bound for a table obtained by replacing three Hadamard rows. -/

@[expose] public section
noncomputable section

namespace WalshSigns.CoreDistance

open Finset Matrix

variable {d : ℕ}

abbrev Table (d : ℕ) := Matrix (Fin d) (Fin d) ℝ

def Signs (x : Fin d → ℝ) : Prop := ∀ j, |x j| = 1

def rowEdits (x y : Fin d → ℝ) : ℕ := #{j | x j ≠ y j}

/-- Hamming distance restricted to the rows in `S`. -/
def edits (D H : Table d) (S : Finset (Fin d)) : ℕ :=
  ∑ i ∈ S, rowEdits (D i) (H i)

private theorem dot_edit_bound {x y z : Fin d → ℝ} (hx : Signs x) (hy : Signs y)
    (hz : Signs z) : |x ⬝ᵥ z - y ⬝ᵥ z| ≤ 2 * (rowEdits x y : ℝ) := by
  rw [← sub_dotProduct, dotProduct, rowEdits, ← sum_boole, mul_sum]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum ?_)
  intro j _
  rw [Pi.sub_apply, abs_mul, hz, mul_one]
  by_cases h : x j = y j
  · simp [h]
  rw [ite_eq_left h, mul_one]
  simpa only [hx j, hy j, one_add_one_eq_two] using abs_sub (x j) (y j)

private theorem expand {K : Table d} (hK : Kᵀ * K = (d : ℝ) • (1 : Table d))
    (x s : Fin d → ℝ) :
    (d : ℝ) * (x ⬝ᵥ s) = ∑ r, (K r ⬝ᵥ x) * (K r ⬝ᵥ s) := by
  have h := dotProduct_mulVec x Kᵀ (K *ᵥ s)
  rw [mulVec_mulVec, hK, smul_mulVec, one_mulVec, dotProduct_smul, smul_eq_mul,
    vecMul_transpose] at h
  exact h

variable {q : ℝ} {T : Finset (Fin d)} {K H D : Table d} {s : Fin d → ℝ}

/-- On a marked row, the response of `H` is bounded by the edits outside `T`. -/
private theorem marked_bound (hd : (d : ℝ) = q ^ 2) (hq : 0 < q)
    (hK : Kᵀ * K = (d : ℝ) • (1 : Table d)) (hH : ∀ r, Signs (H r))
    (hortho : ∀ r i, r ≠ i → H r ⬝ᵥ H i = 0) (hD : ∀ r, Signs (D r))
    (hagree : ∀ r ∉ T, D r = K r) (hzero : ∀ r ∈ T, K r ⬝ᵥ s = 0)
    (hsmall : ∀ r ∉ T, |K r ⬝ᵥ s| ≤ 2 * q) {i : Fin d} (hi : i ∈ T) :
    |H i ⬝ᵥ s| ≤ 4 * (edits D H Tᶜ : ℝ) / q := by
  have bound : (d : ℝ) * |H i ⬝ᵥ s| ≤ q * (4 * (edits D H Tᶜ : ℝ)) := calc
    _ = |(d : ℝ) * (H i ⬝ᵥ s)| := by rw [abs_mul, Nat.abs_cast]
    _ = |∑ r ∈ Tᶜ, (K r ⬝ᵥ H i) * (K r ⬝ᵥ s)| := by
      rw [expand hK, ← sum_add_sum_compl T,
        sum_eq_zero (fun r hr => mul_eq_zero_of_right _ (hzero r hr)), zero_add]
    _ ≤ ∑ r ∈ Tᶜ, 2 * (rowEdits (D r) (H r) : ℝ) * (2 * q) := by
      refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum ?_)
      intro r hr
      have hr' := mem_compl.mp hr
      have hcross : |K r ⬝ᵥ H i| ≤ 2 * (rowEdits (D r) (H r) : ℝ) := by
        rw [← hagree r hr']
        have hri : r ≠ i := (ne_of_mem_of_not_mem hi hr').symm
        simpa only [hortho r i hri, sub_zero] using dot_edit_bound (hD r) (hH r) (hH i)
      rw [abs_mul]
      exact mul_le_mul hcross (hsmall r hr') (abs_nonneg _) ((abs_nonneg _).trans hcross)
    _ = _ := by
      rw [edits, Nat.cast_sum, ← sum_mul, ← mul_sum]
      ring
  rw [hd, sq, mul_assoc] at bound
  rw [le_div_iff₀ hq, mul_comm]
  exact le_of_mul_le_mul_left bound hq

/-- If `u` entries outside `T` differ, the total distance is at least
`3d/4 + (1 - 6/q)u`. The Gram identity suffices for `K` since its rows outside
`T` inherit the sign condition from `D`. -/
theorem localized_distance (hd : (d : ℝ) = q ^ 2) (hq : 8 ≤ q)
    (hK : Kᵀ * K = (d : ℝ) • (1 : Table d)) (hH : ∀ r, Signs (H r))
    (hortho : ∀ r i, r ≠ i → H r ⬝ᵥ H i = 0) (hD : ∀ r, Signs (D r))
    (hT : T.card = 3) (hagree : ∀ r ∉ T, D r = K r)
    (hs : Signs s) (hzero : ∀ r ∈ T, K r ⬝ᵥ s = 0)
    (hsmall : ∀ r ∉ T, |K r ⬝ᵥ s| ≤ 2 * q)
    (hpeak : ∀ i ∈ T, |D i ⬝ᵥ s| = (d : ℝ) / 2) :
    3 * (d : ℝ) / 4 + (1 - 6 / q) * edits D H Tᶜ ≤ (edits D H univ : ℝ) := by
  have hrow : ∀ i ∈ T, (d : ℝ) / 4 - 2 * (edits D H Tᶜ : ℝ) / q ≤
      (rowEdits (D i) (H i) : ℝ) := by
    intro i hi
    have hb := marked_bound hd (by linarith only [hq]) hK hH hortho hD hagree hzero hsmall hi
    have he := (abs_sub_abs_le_abs_sub _ _).trans (dot_edit_bound (hD i) (hH i) hs)
    rw [hpeak i hi] at he
    rw [div_eq_mul_inv _ q] at hb ⊢
    linarith only [hb, he]
  have ht := sum_le_sum hrow
  rw [sum_const, hT, nsmul_eq_mul, Nat.cast_ofNat, ← Nat.cast_sum] at ht
  unfold edits at *
  rw [← sum_add_sum_compl T, Nat.cast_add]
  rw [div_eq_mul_inv _ q] at ht ⊢
  linarith only [ht]

end WalshSigns.CoreDistance

#print axioms WalshSigns.CoreDistance.localized_distance
