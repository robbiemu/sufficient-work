module

public import WalshSigns.Scan
public import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # The joint bank in a matrix product

Use the rows of the first factor and columns of the second. The charge
includes copying both factors into the bank. This is selection after any
balancing. The factors need not be square or have a rank promise.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open Outer (Table Bank)
open CappedEnergy (IsSign)

variable {M N K : ℕ}

def productBank (X : Bank M K) (Y : Fin K → Fin N → ℝ) : Bank (M+N) K :=
  Fin.append X (fun j k => Y k j)

def selectProduct (hK : 0 < K) (h : K ≤ M+N) (T : Table K)
    (X : Bank M K) (Y : Fin K → Fin N → ℝ) : Packing.Run (Output K) :=
  let ans := selectTable (hK.trans_le h) hK T (productBank X Y)
  { ans with work := 12*((M+N)*K) + ans.work }

theorem product_selection :
    ∃ C k : ℕ, ∀ {M N K : ℕ} (hK : 0 < K) (h : K ≤ M+N) {A : Table K},
      (∀ i j, IsSign (A i j)) → ∀ (b : Bool) (X : Bank M K) (Y : Fin K → Fin N → ℝ),
      let r := selectProduct hK h (supplied A b) X Y
      let s := r.out.signs
      (∀ j, IsSign (s j)) ∧ r.out.checked = true ∧
      (∀ i p, |transform A (X i) s p| ≤ threshold (M+N) (X i)) ∧
      (∀ j p, |transform A (fun a => Y a j) s p| ≤ threshold (M+N) (fun a => Y a j)) ∧
      (r.work : ℝ) ≤ C * (((M+N : ℕ) : ℝ) * K) *
        Real.log (4 * ((M+N : ℕ) : ℝ) * K)^k := by
  obtain ⟨C,k,hc⟩ := large_bank
  refine ⟨12+C,k,?_⟩
  intro M N K hK h A hA b X Y
  obtain ⟨⟨⟨hs, hrows⟩, ok⟩, hw⟩ := hc (hK.trans_le h) hK h hA b (productBank X Y)
  refine ⟨hs, ok, ?_, ?_, ?_⟩
  · intro i p
    have hx := hrows (Fin.castAdd N i) p
    rwa [productBank, Fin.append_left] at hx
  · intro j p
    have hy := hrows (Fin.natAdd M j) p
    rwa [productBank, Fin.append_right] at hy
  · let n := M+N
    have hlog : 1 ≤ Real.log (4 * (n : ℝ) * K) := by
      rw [Real.le_log_iff_exp_le (by have : 0 < n := hK.trans_le h; positivity)]
      linarith only [Real.exp_one_lt_three, Parameters.md_one (hK.trans_le h) hK]
    rw [selectProduct]
    dsimp only
    rw [Nat.cast_add]
    conv_rhs => rw [Nat.cast_add, add_mul, add_mul]
    refine add_le_add ?_ hw
    rw [Nat.cast_mul, Nat.cast_mul]
    exact le_mul_of_one_le_right (by positivity) (one_le_pow₀ hlog)

/-- Product preservation is separate from the peak estimate. In this
step the normalized transform must have orthonormal columns. These are
the entries of the product of the two rotated factors. -/
theorem product_entry {A : Table K}
    (hH : ∀ j k, (∑ p, supplied A true p j * supplied A true p k) =
      if j = k then 1 else 0)
    {s : Fin K → ℝ} (hs : ∀ j, IsSign (s j))
    (x y : Fin K → ℝ) :
    (∑ p, transform A x s p * transform A y s p) = ∑ j, x j * y j := by
  let H := supplied A true
  have project (j : Fin K) : (∑ p, H p j * transform A y s p) = s j * y j := by
    change (∑ p, H p j * ∑ k, H p k * (s k * y k)) = _
    simp only [Finset.mul_sum, ← mul_assoc]
    rw [Finset.sum_comm]
    simp only [← Finset.sum_mul, H, hH, ite_mul, zero_mul, one_mul]
    simp
  change (∑ p, (∑ j, H p j * (s j * x j)) * transform A y s p) = _
  simp only [Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  calc
    _ = (∑ p, H p j * transform A y s p) * (s j * x j) := by
      rw [Finset.sum_mul]
      exact Finset.sum_congr rfl fun _ _ => mul_right_comm ..
    _ = _ := by rw [project]; rcases hs j with h | h <;> rw [h] <;> ring

end WalshSigns.Scan
