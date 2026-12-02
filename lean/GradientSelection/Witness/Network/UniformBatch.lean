module

public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Uniform sampling without replacement from a finite group. A batch is a
subset of the requested cardinality and each such subset has the same mass. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open scoped BigOperators InnerProductSpace

abbrev Batch (k b : ℕ) := {s : Finset (Fin k) // s.card = b}

theorem batch_nonempty {k b : ℕ} (hbk : b ≤ k) : Nonempty (Batch k b) := by
  obtain ⟨B, _, hB⟩ := Finset.exists_subset_card_eq
    (s := (Finset.univ : Finset (Fin k))) (n := b) (by simpa using hbk)
  exact ⟨⟨B, hB⟩⟩

def finiteAverage {I E : Type*} [Fintype I] [AddCommMonoid E] [Module ℝ E]
    (f : I → E) : E :=
  (Fintype.card I : ℝ)⁻¹ • ∑ i, f i

theorem finiteAverage_const {I E : Type*} [Fintype I] [Nonempty I]
    [AddCommMonoid E] [Module ℝ E] (x : E) : finiteAverage (fun _ : I ↦ x) = x := by
  rw [finiteAverage, Finset.sum_const, Finset.card_univ, ← Nat.cast_smul_eq_nsmul ℝ,
    smul_smul, inv_mul_cancel₀ (by exact_mod_cast Fintype.card_ne_zero), one_smul]

theorem finiteAverage_sub {I E : Type*} [Fintype I] [AddCommGroup E] [Module ℝ E]
    (f g : I → E) :
    finiteAverage (fun i ↦ f i - g i) = finiteAverage f - finiteAverage g := by
  simp [finiteAverage, Finset.sum_sub_distrib, smul_sub]

theorem finiteAverage_inner_left {I E : Type*} [Fintype I] [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (f : I → E) (y : E) :
    finiteAverage (fun i ↦ ⟪f i, y⟫_ℝ) = ⟪finiteAverage f, y⟫_ℝ := by
  simp [finiteAverage, sum_inner, real_inner_smul_left]

theorem finiteAverage_inner_right {I E : Type*} [Fintype I] [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (x : E) (f : I → E) :
    finiteAverage (fun i ↦ ⟪x, f i⟫_ℝ) = ⟪x, finiteAverage f⟫_ℝ := by
  simp [finiteAverage, inner_sum, real_inner_smul_right]

def batchWeight {k b : ℕ} (B : Batch k b) (i : Fin k) : ℝ :=
  if i ∈ B.val then (b : ℝ)⁻¹ else 0

def batchMean {k b : ℕ} {E : Type*} [AddCommMonoid E] [Module ℝ E]
    (g : Fin k → E) (B : Batch k b) : E :=
  ∑ i, batchWeight B i • g i

theorem sum_batchWeight {k b : ℕ} (B : Batch k b) (hb : 0 < b) :
    ∑ i, batchWeight B i = 1 := by
  simp only [batchWeight, ← Finset.sum_filter, Finset.filter_mem_eq_inter,
    Finset.univ_inter, Finset.sum_const, B.property, nsmul_eq_mul]
  exact mul_inv_cancel₀ (by exact_mod_cast hb.ne')

theorem sum_batchWeight_sq {k b : ℕ} (B : Batch k b) (hb : 0 < b) :
    ∑ i, batchWeight B i ^ 2 = (b : ℝ)⁻¹ := by
  simp only [batchWeight, apply_ite (fun x : ℝ ↦ x^2), zero_pow (by decide : 2 ≠ 0),
    ← Finset.sum_filter, Finset.filter_mem_eq_inter, Finset.univ_inter, Finset.sum_const,
    B.property, nsmul_eq_mul]
  have hb' : (b : ℝ) ≠ 0 := by exact_mod_cast hb.ne'
  field_simp

private def renameBatch {k b : ℕ} (e : Fin k ≃ Fin k) : Batch k b ≃ Batch k b where
  toFun B := ⟨B.val.map e.toEmbedding, by simp [B.property]⟩
  invFun B := ⟨B.val.map e.symm.toEmbedding, by simp [B.property]⟩
  left_inv B := by apply Subtype.ext; ext i; simp [Finset.mem_map_equiv]
  right_inv B := by apply Subtype.ext; ext i; simp [Finset.mem_map_equiv]

/-- Each member of the group has the same expected weight in the batch mean. -/
theorem finiteAverage_batchWeight {k b : ℕ} (hb : 0 < b) (hbk : b ≤ k) (i : Fin k) :
    finiteAverage (fun B : Batch k b ↦ batchWeight B i) = (k : ℝ)⁻¹ := by
  let _ := batch_nonempty hbk
  have hk : (k : ℝ) ≠ 0 := by exact_mod_cast (hb.trans_le hbk).ne'
  have hcard : (Fintype.card (Batch k b) : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have hsame (j : Fin k) :
      (∑ B : Batch k b, batchWeight B j) = ∑ B : Batch k b, batchWeight B i := by
    let e := Equiv.swap j i
    calc
      _ = ∑ B : Batch k b, batchWeight (renameBatch e B) i := by
        apply Finset.sum_congr rfl
        intro B _
        simp [batchWeight, renameBatch, Finset.mem_map_equiv, e]
      _ = _ := (renameBatch e).sum_comp (fun B ↦ batchWeight B i)
  have ht : (k : ℝ) * (∑ B : Batch k b, batchWeight B i) = Fintype.card (Batch k b) := by
    calc
      _ = ∑ j : Fin k, ∑ B : Batch k b, batchWeight B j := by
        simp_rw [hsame]
        simp [nsmul_eq_mul]
      _ = _ := by rw [Finset.sum_comm]; simp [sum_batchWeight, hb, nsmul_eq_mul]
  change (Fintype.card (Batch k b) : ℝ)⁻¹ * (∑ B : Batch k b, batchWeight B i) = _
  rw [← one_div (k : ℝ), eq_div_iff hk]
  calc
    _ = (Fintype.card (Batch k b) : ℝ)⁻¹ * (k * ∑ B : Batch k b, batchWeight B i) := by ring
    _ = 1 := by rw [ht, inv_mul_cancel₀ hcard]

theorem finiteAverage_batchMean {k b : ℕ} {E : Type*} [AddCommMonoid E] [Module ℝ E]
    (hb : 0 < b) (hbk : b ≤ k) (g : Fin k → E) :
    finiteAverage (batchMean (b := b) g) = finiteAverage g := by
  unfold batchMean finiteAverage
  rw [Finset.sum_comm, Finset.smul_sum, Finset.smul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_smul, smul_smul]
  rw [← smul_eq_mul, ← finiteAverage, finiteAverage_batchWeight hb hbk, Fintype.card_fin]

/-- The coefficients of a batch mean minus its group mean sum to zero. -/
def deviationWeight {k b : ℕ} (B : Batch k b) (i : Fin k) : ℝ :=
  batchWeight B i - (k : ℝ)⁻¹

theorem sum_deviationWeight {k b : ℕ} (B : Batch k b) (hb : 0 < b) (hbk : b ≤ k) :
    ∑ i, deviationWeight B i = 0 := by
  have hk : (k : ℝ) ≠ 0 := by exact_mod_cast (hb.trans_le hbk).ne'
  simp [deviationWeight, Finset.sum_sub_distrib, sum_batchWeight B hb, nsmul_eq_mul, hk]

theorem sum_deviationWeight_sq {k b : ℕ} (B : Batch k b) (hb : 0 < b) (hbk : b ≤ k) :
    ∑ i, deviationWeight B i ^ 2 = (b : ℝ)⁻¹ - (k : ℝ)⁻¹ := by
  have hk : (k : ℝ) ≠ 0 := by exact_mod_cast (hb.trans_le hbk).ne'
  have he (i : Fin k) : deviationWeight B i ^ 2 =
      batchWeight B i ^ 2 - (2 * (k : ℝ)⁻¹) * batchWeight B i + ((k : ℝ)⁻¹)^2 := by
    unfold deviationWeight
    ring
  simp only [he, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    Finset.sum_const, sum_batchWeight B hb, sum_batchWeight_sq B hb, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul]
  field_simp
  ring

end GradientSelection.Witness.Network
