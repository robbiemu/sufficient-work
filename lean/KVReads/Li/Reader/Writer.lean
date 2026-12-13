module

public import KVReads.Li.Reader.Writer.Expectation
public import KVReads.Li.Reader.Writer.Slots

/-!
# Paying for the whole chronological writer

Each block is constructed in its own slot, using local addresses.
One additional fixed tariff per block covers the outer counter and
forming the source and directory bases. Reserving the unused part of
a slot costs space, with no writes to that unoccupied tail.
-/

@[expose] public section

namespace KVReads.Li

open Halfspace.Wire (fixedCost fixedConstant fixedCost_le)
open scoped BigOperators KVReads.Halfspace.Sampling KVReads.Halfspace.Tree

variable {B m b : ℕ} {K : Keys B m}

noncomputable section

def publicationWork (b : ℕ) (K : Keys B m) (x : Writer B m) : ℕ :=
  writerWork b K x + B * fixedCost (publicationWidth B m b)

theorem publicationWork_eq (b : ℕ) (K : Keys B m) (x : Writer B m) :
    publicationWork b K x = ∑ j,
      (Index.writerWork b (blockKeys K j) (x j) + fixedCost (publicationWidth B m b)) := by
  simp [publicationWork, writerWork, Finset.sum_add_distrib]

/-- Block j can be placed as soon as it closes. Its own prefix width
suffices even when the writer does not know the final block count. -/
theorem live_setup (m b : ℕ) (j : Fin B) :
    (j.val+1) * Index.storageLimit m b <
      2^(Halfspace.Wire.wordBits (publicationWidth (j.val+1) m b) - 2) ∧
    fixedCost (publicationWidth (j.val+1) m b) ≤ fixedCost (publicationWidth B m b) := by
  refine ⟨publication_extent .., ?_⟩
  have hw : publicationWidth (j.val+1) m b ≤ publicationWidth B m b := by
    have := Nat.size_le_size (show j.val + 1 ≤ B from j.isLt)
    unfold publicationWidth
    omega
  unfold fixedCost Halfspace.Wire.fixedBits Halfspace.Wire.wordBits
  gcongr

theorem live_publication_le (b : ℕ) (K : Keys B m) (x : Writer B m) :
    (∑ j, (Index.writerWork b (blockKeys K j) (x j) +
      fixedCost (publicationWidth (j.val+1) m b))) ≤ publicationWork b K x := by
  rw [publicationWork_eq]
  exact Finset.sum_le_sum fun j _ => Nat.add_le_add le_rfl (live_setup m b j).2

def expectedPublication (b : ℕ) (K : Keys B m) : ℝ :=
  𝔼 x : Writer B m, (publicationWork b K x : ℝ)

theorem expectedPublication_eq (b : ℕ) (K : Keys B m) :
    expectedPublication b K = construction b K + ((B * fixedCost (publicationWidth B m b) : ℕ) : ℝ) := by
  rw [← expectedConstruction_eq]
  simp only [expectedPublication, expectedConstruction, publicationWork, Nat.cast_add,
    Finset.expect_add_distrib, Fintype.expect_const]

def publicationLimit (B m b : ℕ) : ℝ :=
  (Index.writerConstant + (fixedConstant:ℝ)) * B * m * ((publicationWidth B m b + 1 : ℕ):ℝ)^8

private theorem setup_bound (B w : ℕ) (hm : 0 < m) :
    B * fixedCost w ≤ fixedConstant * B * m * (w+1)^8 := by
  have hf : fixedCost w ≤ fixedConstant * (w+1)^8 :=
    (fixedCost_le le_rfl).trans
      (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (Nat.succ_pos _) (by decide)))
  exact ((Nat.mul_le_mul_left B hf).trans (Nat.le_mul_of_pos_right _ hm)).trans_eq (by ring)

theorem publication_bound [NeZero m] (ok : Maintained b K) :
    expectedPublication b K ≤ publicationLimit B m b := by
  let w := publicationWidth B m b
  have hw : ((b + m.size + 1 : ℕ):ℝ)^8 ≤ ((w+1 : ℕ):ℝ)^8 := by
    exact_mod_cast Nat.pow_le_pow_left (show b + m.size + 1 ≤ w+1 by
      unfold w publicationWidth
      omega) 8
  have main : (B:ℝ) * Index.writerLimit m b ≤
      B * (Index.writerConstant * m * ((w+1 : ℕ):ℝ)^8) := by
    have := Index.writerConstant_nonneg
    exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hw (by positivity)) (by positivity)
  rw [expectedPublication_eq]
  refine (add_le_add (ok.build.trans main)
    (Nat.cast_le (α := ℝ) |>.mpr (setup_bound B w (NeZero.pos m)))).trans_eq ?_
  unfold publicationLimit w
  push_cast
  ring

/-- The blockwise work, global placement and flat-address setup bound for
the same cache. The query correctness theorem needs no tape restriction. -/
structure WriterPaid (b : ℕ) (K : Keys B m) : Prop extends Maintained b K where
  expected : expectedConstruction b K = construction b K
  layout : ∀ x, Placement (publish b K x)
  publication : expectedPublication b K =
    construction b K + ((B * fixedCost (publicationWidth B m b) : ℕ) : ℝ)
  total : expectedPublication b K ≤ publicationLimit B m b

theorem writer_paid [NeZero m] (hk : ∀ a, Index.Fits b (K a)) : WriterPaid b K := by
  have ok := maintained hk
  exact ⟨ok, expectedConstruction_eq b K, ok.placement, expectedPublication_eq b K,
    publication_bound ok⟩

end
end KVReads.Li
