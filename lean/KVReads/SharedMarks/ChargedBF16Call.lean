module

public import KVReads.SharedMarks.ChargedReaderCost
public import KVReads.SharedMarks.ChargedScores

/-!
# A fixed exogenous BF16 call

The reader receives the current header, which the writer has already
published. The raw cache functions are accessible only for bought rows or
for a dense completion. This file connects the two kinds of output and the
row ledger to the BF16 query, key, and value formats.
-/

@[expose] public section

open KVReads.Moments.Parity (FiniteBF16)
open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedBF16Call

open ChargedAccuracy ChargedReader ChargedScores

structure Data (H κ : Type*) (n d : ℕ) where
  query : H → Key d
  refKey : Key d
  poolKey : Fin n → Key d
  value : Option (Fin n) → κ → FiniteBF16
  published : Extrema d

def Data.headerValid {H κ : Type*} {n d : ℕ} (input : Data H κ n d) : Prop :=
  input.published.covers input.refKey ∧ ∀ i, input.published.covers (input.poolKey i)

def Data.weightBracket {H κ : Type*} {n d : ℕ} (input : Data H κ n d) (h : H) : ℚ × ℚ :=
  endpoints (input.query h) input.refKey input.published.lo input.published.hi

def Data.numerator {H κ : Type*} {n d : ℕ} (input : Data H κ n d) (h : H) (i : Fin n) :
    ChargedExp.Dyadic :=
  shiftedDot (input.query h) (input.poolKey i) input.refKey

noncomputable def Data.weight {H κ : Type*} {n d : ℕ} (input : Data H κ n d) (h : H)
    (i : Fin n) : ℝ :=
  Real.exp (ChargedExp.score (input.numerator h i) d)

def Data.denseApprox {H κ : Type*} {n d : ℕ} (input : Data H κ n d) (h : H)
    (i : Fin n) : ℚ :=
  rowWeight (input.query h) (input.poolKey i) input.refKey (input.weightBracket h).1

def Data.prepare {H κ : Type*} [Fintype H] [Nonempty H] {n d : ℕ}
    (input : Data H κ n d) (δ₀ : ℚ) : Parameters H :=
  ⟨δ₀, Finset.univ.sup' Finset.univ_nonempty (fun h =>
      (input.weightBracket h).2 / (input.weightBracket h).1),
    fun h => (input.weightBracket h).1, fun h => (input.weightBracket h).2⟩

theorem Data.writer_header_valid {H κ : Type*} {n d : ℕ} (query : H → Key d)
    (refKey : Key d) (poolKey : Fin n → Key d) (value : Option (Fin n) → κ → FiniteBF16) :
    (Data.mk query refKey poolKey value (header refKey (List.ofFn poolKey))).headerValid := by
  constructor
  · exact header_covers _ _ _ (by simp)
  · intro i
    exact header_covers _ _ _ (by simp)

theorem Data.envelopes {H κ : Type*} [Fintype H] [Nonempty H] {n d : ℕ}
    (input : Data H κ n d) (δ₀ : ℚ) (hd : 0 < d) (hvalid : input.headerValid) (h : H) :
    Envelope (input.weight h) ((input.prepare δ₀).lower h) ((input.prepare δ₀).upper h)
      (input.prepare δ₀).ratio := by
  let p := input.prepare δ₀
  have href := endpoints_sound hd (input.query h) input.refKey input.refKey _ _ hvalid.1.1 hvalid.1.2
  have hre : Real.exp (ChargedExp.score (shiftedDot (input.query h) input.refKey input.refKey) d) = 1 := by
    rw [shiftedDot_score]
    simp
  rw [hre] at href
  refine ⟨by exact_mod_cast href.1, href.2.1, href.2.2, ?_, ?_, ?_⟩
  · intro i
    exact (endpoints_sound hd (input.query h) (input.poolKey i) input.refKey _ _
      (hvalid.2 i).1 (hvalid.2 i).2).2.1
  · intro i
    exact (endpoints_sound hd (input.query h) (input.poolKey i) input.refKey _ _
      (hvalid.2 i).1 (hvalid.2 i).2).2.2
  · exact_mod_cast (Finset.le_sup' (f := fun h => (input.weightBracket h).2 /
      (input.weightBracket h).1) (Finset.mem_univ h))

theorem Data.denseApprox_close {H κ : Type*} [Fintype H] [Nonempty H] {n d : ℕ}
    (input : Data H κ n d) (δ₀ : ℚ) (hd : 0 < d) (hvalid : input.headerValid) (h : H) (i : Fin n) :
    |(input.denseApprox h i : ℝ) - input.weight h i| ≤ ((input.prepare δ₀).lower h : ℝ) / 1024 := by
  have ha : 0 < (input.weightBracket h).1 := by
    exact_mod_cast (input.envelopes δ₀ hd hvalid h).lower_pos
  exact (rowWeight_sound hd (input.query h) (input.poolKey i) input.refKey _ ha).2

theorem positive_target {H κ : Type*} [Fintype H] [Nonempty H] {n d : ℕ} (k : ℕ)
    (input : Data H κ n d) (δ₀ : ℚ) (hd : 0 < d) (hvalid : input.headerValid)
    (hδ : 0 < (δ₀ : ℝ)) : 0 < target (input.prepare δ₀) k := by
  let h := Classical.arbitrary H
  obtain ⟨ha, _, hB, _, _, hR⟩ := input.envelopes δ₀ hd hvalid h
  have hr := (div_pos (zero_lt_one.trans_le hB) ha).trans_le hR
  rw [target_eq, targetSize]
  apply Nat.ceil_pos.mpr
  have hβ : 0 < pairBudget H k ((input.prepare δ₀).confidence : ℝ) := by
    unfold pairBudget
    have hH : (0 : ℝ) < Fintype.card H := by exact_mod_cast Fintype.card_pos
    exact div_pos hδ (mul_pos hH (by positivity))
  exact div_pos (mul_pos (by positivity) hr) hβ

noncomputable def Data.runOutput {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] {n d : ℕ}
    (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (u : Fin n → ℝ) (h : H) :
    Option (κ → ChargedWords.Word) :=
  callOutput (input.prepare δ₀) input.value input.weight input.denseApprox u k h

theorem fixed_call_outputs {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] [Fintype κ]
    {n d : ℕ} (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (hd : 0 < d)
    (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ)) :
    (∀ u h, ∃ word, input.runOutput δ₀ k u h = some word) ∧
    (tapeLaw (Fin n)).real {u | ∃ h word, input.runOutput δ₀ k u h = some word ∧
      ¬ wordAccurate input.weight input.value h word} ≤ δ₀ := by
  refine ⟨fun u h => callOutput_exists _ _ _ _ u k h
    (input.envelopes δ₀ hd hvalid) (input.denseApprox_close δ₀ hd hvalid), ?_⟩
  exact callOutput_risk _ _ _ _ k (input.envelopes δ₀ hd hvalid)
    (input.denseApprox_close δ₀ hd hvalid) hδ

theorem fixed_call_row_reads {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] {n d : ℕ}
    (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (hd : 0 < d)
    (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ)) :
    let p := input.prepare δ₀
    let bound : ℝ := 1 + 2 * target p k + ((n + 1 : ℕ) : ℝ) / (((n + 1 : ℕ) : ℝ) + 1)^3
    (∫ u, (keyReads p input.value input.weight k u : ℝ) ∂tapeLaw (Fin n)) ≤ bound ∧
    (∫ u, (valueReads p input.value input.weight k u : ℝ) ∂tapeLaw (Fin n)) ≤ bound := by
  have hK := positive_target k input δ₀ hd hvalid hδ
  exact ⟨expected_keyReads _ _ _ k hK, expected_valueReads _ _ _ k hK⟩

end KVReads.SharedMarks.ChargedBF16Call
