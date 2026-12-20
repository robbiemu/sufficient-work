module

public import WalshSigns.Scan.Rough.Greedy
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Fintype.Fin
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-! Closure rules for the identity used by the greedy loop. In a product indexed
by bins only the factor at the current bin changes. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough.Conditional

open Function (update)

variable {q : ℕ} {f g : (Fin q → ℝ) → ℝ}

theorem add (hf : Conditional f) (hg : Conditional g) :
    Conditional fun δ => f δ + g δ := by
  intro δ k h
  rw [add_add_add_comm, hf δ k h, hg δ k h, mul_add]

theorem scale (a : ℝ) (hf : Conditional f) : Conditional fun δ => a * f δ := by
  intro δ k h
  rw [← mul_add, hf δ k h]
  ring

theorem sum {T : Type} [Fintype T] (F : T → (Fin q → ℝ) → ℝ)
    (hF : ∀ i, Conditional (F i)) :
    Conditional fun δ => ∑ i, F i δ := by
  intro δ k h
  rw [← Finset.sum_add_distrib, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => hF i δ k h

theorem oneBin (k : Fin q) (F : ℝ → ℝ) (hF : F 1 + F (-1) = 2 * F 0) :
    Conditional fun δ => F (δ k) := by
  intro δ i h
  by_cases he : k = i
  · subst i
    simpa only [Function.update_self, h] using hF
  · simp only [Function.update_of_ne he, two_mul]

theorem product (F : Fin q → ℝ → ℝ) (hF : ∀ i, F i 1 + F i (-1) = 2 * F i 0) :
    Conditional fun δ => ∏ i, F i (δ i) := by
  intro δ k h
  let rest := ∏ i ∈ Finset.univ.erase k, F i (δ i)
  have split (b : ℝ) :
      (∏ i, F i (update δ k b i)) = F k b * rest := by
    rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ k), Function.update_self]
    congr 1
    exact Finset.prod_congr rfl fun i hi => by
      rw [Function.update_of_ne (Finset.mem_erase.mp hi).1]
  dsimp only
  rw [split, split, ← add_mul, hF k, mul_assoc,
    ← Finset.mul_prod_erase _ _ (Finset.mem_univ k), h]

end WalshSigns.Scan.Rough.Conditional
