module

public import KVReads.Halfspace.Tree.StructuralWork
public import KVReads.Halfspace.Tree.ExpectedBuild

/-!
# Full expected bill for the chronological writer

The geometric preparation includes the two small certified attempts, the
bounded random-bit sampler, its exhaustive fallback, the signature split
and all recursive child preparations. Structural work uses the counters
from the same writer receipt. The bound applies to the whole sequence of
appends through the current prefix. Individual carries can still be linear.
-/

@[expose] public section

namespace KVReads.Halfspace

open Finset
open scoped BigOperators Sampling KVReads.Halfspace.Tree

def preparationConstant : ℕ :=
  Tree.baseConstant + Sampling.samplerConstant * (Geometry.costConstant + 1)

def writerConstant : ℕ := preparationConstant + 9 * writerRecord

def writerExponent : ℕ := 8

namespace Tree

variable {n d B : ℕ}

theorem rates_monotone : rates.Monotone := by
  constructor <;> exact fun _ _ h =>
    Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Nat.add_le_add_right h 1) _)

private theorem prep_arithmetic (base sampler geometric : ℕ) (hn : n ≤ 2^B) :
    (B+1) * (base * (B+1)^4 + sampler * (B+1)^3 * (geometric * (B+1)^3 + 1)) *
      ((Nat.clog 2 n + 1) * n) ≤ n * (base + sampler * (geometric + 1)) * (B+1)^8 := by
  have extra : geometric * (B+1)^3 + 1 ≤ (geometric + 1) * (B+1)^3 := by
    rw [Nat.add_mul, Nat.one_mul]
    exact Nat.add_le_add le_rfl (Nat.one_le_pow _ _ (Nat.succ_pos _))
  calc
    _ ≤ (B+1) * (base * (B+1)^6 + sampler * (B+1)^3 * ((geometric+1) * (B+1)^3)) *
        ((B+1) * n) := by
      exact Nat.mul_le_mul (Nat.mul_le_mul_left _ (Nat.add_le_add
        (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (Nat.succ_pos _) (by decide)))
        (Nat.mul_le_mul_left _ extra)))
        (Nat.mul_le_mul_right _ (Nat.add_le_add_right (Nat.clog_le_of_le_pow hn) _))
    _ = _ := by ring

theorem expected_plans (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (hn : n ≤ 2^B) (hk : ∀ i j, (K i j).natAbs ≤ 2^B) :
    (𝔼 s : Tapes n, ((build K V hd s).paid.preparation : ℝ)) ≤
      ((n * preparationConstant * (B+1)^8 : ℕ) : ℝ) := by
  have average := average_builder K V hd rates_monotone (geometryFees d) hn hk
  exact (Forest.expected_preparation average n le_rfl).trans
    (Nat.cast_le.mpr (prep_arithmetic baseConstant Sampling.samplerConstant
      Geometry.costConstant hn))

private theorem add_prices (preparation record : ℕ) :
    ((n * preparation * (B+1)^8 : ℕ) : ℝ) + ((n * (9*record) * (B+1)^8 : ℕ) : ℝ) =
      ((n * (preparation + 9 * record) * (B+1)^8 : ℕ) : ℝ) := by
  rw [← Nat.cast_add, ← Nat.add_mul, ← Nat.mul_add]

/-- Both the final packed index bound and expected lifetime bill concern
the output of `build` on the original words. Only construction is averaged. -/
theorem writer_certificate (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (hn : n ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    (∀ s : Tapes n, (build K V hd s).state.space ≤ n * spaceConstant * (B+1)) ∧
    (𝔼 s : Tapes n, ((build K V hd s).writerWork : ℝ)) ≤
      ((n * writerConstant * (B+1)^writerExponent : ℕ) : ℝ) := by
  refine ⟨fun s => Forest.space_bound (build_published K V hd s) hd hn hk hv, ?_⟩
  simp only [Forest.Built.writerWork, Nat.cast_add, expect_add_distrib]
  have structural : (𝔼 s : Tapes n, ((build K V hd s).structural : ℝ)) ≤
      ((n * (9*writerRecord) * (B+1)^8 : ℕ) : ℝ) :=
    expect_le univ_nonempty fun s _ => Nat.cast_le.mpr
      (Forest.structural_bound (builder K V hd rates (geometryFees d) s) le_rfl hn hk)
  exact (add_le_add (expected_plans K V hd hn hk) structural).trans_eq
    (add_prices preparationConstant writerRecord)

theorem writer_bound (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (hn : n ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    (𝔼 s : Tapes n, ((build K V hd s).writerWork : ℝ)) ≤
      ((n * writerConstant * (B+1)^writerExponent : ℕ) : ℝ) :=
  (writer_certificate K V hd hn hk hv).2

end Tree

end KVReads.Halfspace
