module

public import KVReads.SharedMarks.ChargedBitsReader
public import KVReads.SharedMarks.ChargedAggregate

/-!
# The addressed call on its fresh seed arrays

The runnable streaming state purchases complement ranks as needed. The
coupled complete tape enters only the proof of its law and the specification
of each directed paid comparison.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedAccuracy ChargedBF16Call ChargedReader ChargedRunCost ChargedDiscovery ChargedValueReads

noncomputable section

variable {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] {n d : ℕ}

def liveTrace (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (z : Seeds (input.prepare δ₀) n k) :
    Run (Fin (k + 1)) (Reply H κ n) :=
  let p := input.prepare δ₀
  (freshRun p k z (control p input.value (completeTest p input.weight (assembled p n k z)))
    (initial n)).1

def liveOutput (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (z : Seeds (input.prepare δ₀) n k)
    (h : H) : Option (κ → ChargedWords.Word) :=
  let p := input.prepare δ₀
  if n + 1 < target p k then some (denseOutput input.denseApprox input.value h)
  else output (denseOutput input.denseApprox input.value) h (liveTrace input δ₀ k z)

def liveKeyReads (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (z : Seeds (input.prepare δ₀) n k) : ℕ :=
  if n + 1 < target (input.prepare δ₀) k then n + 2
  else 1 + keyPurchases (n + 1) 0 (liveTrace input δ₀ k z)

def liveValueReads (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (z : Seeds (input.prepare δ₀) n k) : ℕ :=
  if n + 1 < target (input.prepare δ₀) k then n + 2
  else 1 + valuePurchases (n + 1) (liveTrace input δ₀ k z)

theorem liveTrace_matches (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, liveTrace input δ₀ k z =
      (coupledRun p input.value input.weight (assembled p n k z) k).1 :=
  freshRun_eq_coupled _ _ _ _

theorem liveOutput_matches (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, ∀ h, liveOutput input δ₀ k z h =
      input.runOutput δ₀ k (assembled p n k z) h := by
  dsimp only
  filter_upwards [liveTrace_matches input δ₀ k] with z hz
  intro h
  simp only [liveOutput, Data.runOutput, callOutput, hz]

def paidSparseTrace (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ)
    (z : Seeds (input.prepare δ₀) n k) : Option (Run (Fin (k+1)) (Reply H κ n)) :=
  if n + 1 < target (input.prepare δ₀) k then none
  else some (liveTrace input δ₀ k z)

theorem live_mask_law (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (hd : 0 < d)
    (hvalid : input.headerValid) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, ∀ trace, paidSparseTrace input δ₀ k z = some trace →
      AllChecked (fun j reply => ∀ h ∈ reply.checked, ∀ i,
        i ∈ reply.hits h ↔ assembled p n k z i ≤ input.weight h i / (height p n k j h : ℝ)) trace := by
  dsimp only
  filter_upwards [liveTrace_matches input δ₀ k] with z hz
  intro trace htrace
  unfold paidSparseTrace at htrace
  split at htrace
  · contradiction
  · obtain rfl := Option.some.inj htrace
    rw [hz]
    exact coupled_checked_exact _ _ _ _ _ (input.envelopes δ₀ hd hvalid)

theorem live_word_certificate [Fintype κ] (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ)
    (hd : 0 < d) (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ)) :
    let p := input.prepare δ₀
    (∀ᵐ z ∂seedMeasure p n k, ∀ h, ∃ word, liveOutput input δ₀ k z h = some word) ∧
    (seedMeasure p n k).real {z | ∃ h word, liveOutput input δ₀ k z h = some word ∧
      ¬ wordAccurate input.weight input.value h word} ≤ δ₀ := by
  let p := input.prepare δ₀
  constructor
  · filter_upwards [liveOutput_matches input δ₀ k] with z hz
    intro h
    rw [hz h]
    exact (fixed_call_outputs input δ₀ k hd hvalid hδ).1 _ _
  · have he :
        {z | ∃ h word, liveOutput input δ₀ k z h = some word ∧
            ¬ wordAccurate input.weight input.value h word} =ᵐ[seedMeasure p n k]
        {z | ∃ h word, input.runOutput δ₀ k (assembled p n k z) h = some word ∧
            ¬ wordAccurate input.weight input.value h word} := by
      filter_upwards [liveOutput_matches input δ₀ k] with z hz
      change (∃ h word, liveOutput input δ₀ k z h = some word ∧
            ¬ wordAccurate input.weight input.value h word) ↔
        (∃ h word, input.runOutput δ₀ k (assembled p n k z) h = some word ∧
            ¬ wordAccurate input.weight input.value h word)
      change ∀ h, liveOutput input δ₀ k z h = input.runOutput δ₀ k (assembled p n k z) h at hz
      constructor
      · rintro ⟨h, word, hw, hb⟩
        exact ⟨h, word, (hz h).symm.trans hw, hb⟩
      · rintro ⟨h, word, hw, hb⟩
        exact ⟨h, word, (hz h).trans hw, hb⟩
    rw [measureReal_def, measure_congr he]
    exact fresh_output_risk input δ₀ k hd hvalid hδ

theorem live_read_certificate (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (hd : 0 < d)
    (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ)) :
    let p := input.prepare δ₀
    let bound : ℝ := 1 + 2 * target p k + ((n + 1 : ℕ) : ℝ) / (((n + 1 : ℕ) : ℝ) + 1)^3
    (∫ z, (liveKeyReads input δ₀ k z : ℝ) ∂seedMeasure p n k) ≤ bound ∧
    (∫ z, (liveValueReads input δ₀ k z : ℝ) ∂seedMeasure p n k) ≤ bound := by
  let p := input.prepare δ₀
  have hp := assembled_preserving p n k
  have hkeys : (fun z => (liveKeyReads input δ₀ k z : ℝ)) =ᵐ[seedMeasure p n k]
      fun z => (keyReads p input.value input.weight k (assembled p n k z) : ℝ) := by
    filter_upwards [liveTrace_matches input δ₀ k] with z hz
    change liveTrace input δ₀ k z =
      (coupledRun p input.value input.weight (assembled p n k z) k).1 at hz
    by_cases h : n + 1 < target p k
    · simp [liveKeyReads, keyReads, h, p, Nat.add_left_comm]
    · simp [liveKeyReads, keyReads, h, hz, p]
  have hvals : (fun z => (liveValueReads input δ₀ k z : ℝ)) =ᵐ[seedMeasure p n k]
      fun z => (valueReads p input.value input.weight k (assembled p n k z) : ℝ) := by
    filter_upwards [liveTrace_matches input δ₀ k] with z hz
    change liveTrace input δ₀ k z =
      (coupledRun p input.value input.weight (assembled p n k z) k).1 at hz
    by_cases h : n + 1 < target p k
    · simp [liveValueReads, valueReads, h, p, Nat.add_left_comm]
    · simp [liveValueReads, valueReads, h, hz, p]
  have hkm : Measurable (fun u => (keyReads p input.value input.weight k u : ℝ)) :=
    Measurable.of_discrete.comp (keyReads_measurable _ _ _ _)
  have hvm : Measurable (fun u => (valueReads p input.value input.weight k u : ℝ)) :=
    Measurable.of_discrete.comp (valueReads_measurable _ _ _ _)
  obtain ⟨hk, hv⟩ := fixed_call_row_reads input δ₀ k hd hvalid hδ
  constructor
  · rw [integral_congr_ae hkeys, ← integral_map hp.measurable.aemeasurable hkm.aestronglyMeasurable, hp.map_eq]
    exact hk
  · rw [integral_congr_ae hvals, ← integral_map hp.measurable.aemeasurable hvm.aestronglyMeasurable, hp.map_eq]
    exact hv

end
end KVReads.SharedMarks.ChargedSeedCall
