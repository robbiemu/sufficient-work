module

public import KVReads.SharedMarks.ChargedPacketExecution
public import KVReads.SharedMarks.ChargedPacketStability
public import KVReads.SharedMarks.ChargedPacketReadBounds

/-! The fixed-BF16 theorem for the receipt of one addressed bit execution. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBF16Call ChargedReader ChargedGrid ChargedFixedTariffs
open ChargedSeedCall ChargedBits ChargedDiscovery ChargedAccuracy

noncomputable section

variable {H V n d : ℕ} [NeZero H]

/-- Denote the unbounded call by its first successful finite observation.
Every successful observation has the same result and work. The selection
does not run a sequence of finite calls as part of the reader. -/
def completedReceipt (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (z : Seeds (input.prepare δ) n k) : Option (Receipt H V n d k) := by
  classical
  let gb := seedGapBits (input.prepare δ) n k z
  let mb := seedLocalBits (input.prepare δ) k z
  let finite := fun fuel => readCall input δ k fuel fuel gb mb
  exact if h : ∃ fuel, (finite fuel).isSome = true then finite (Nat.find h) else none

theorem completedReceipt_eq (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (z : Seeds (input.prepare δ) n k) (gf mf : ℕ) (hgf : gf ≤ mf) (r : Receipt H V n d k)
    (hr : readCall input δ k gf mf (seedGapBits (input.prepare δ) n k z)
      (seedLocalBits (input.prepare δ) k z) = some r) :
    completedReceipt input δ k z = some r := by
  classical
  let gb := seedGapBits (input.prepare δ) n k z
  let mb := seedLocalBits (input.prepare δ) k z
  let finite := fun fuel => readCall input δ k fuel fuel gb mb
  have hm : finite mf = some r := readCall_more input δ k hgf le_rfl gb mb hr
  have e : ∃ fuel, (finite fuel).isSome = true := ⟨mf, by simp [hm]⟩
  change (if he : ∃ fuel, (finite fuel).isSome = true then finite (Nat.find he) else none) = _
  rw [dite_eq_left e]
  have h := Nat.find_spec e
  rcases hs : finite (Nat.find e) with _ | s
  · rw [hs] at h
    contradiction
  · rw [readCall_unique input δ k gb mb hs hr]

omit [NeZero H] in
private theorem bit_output_word {k : ℕ} (r : Receipt H V n d k)
    (h : Fin H) (w : Fin V → ChargedWords.Word) :
    r.bits h = some (fun c => (w c).bits) ↔ r.word h = some w := by
  rw [Receipt.bits_word]
  cases hr : r.word h with
  | none => simp
  | some out =>
    simp only [Option.map_some,Option.some.injEq]
    exact ⟨fun he => funext fun c => ChargedWords.Word.bits_injective (congrFun he c),
      fun he => he ▸ rfl⟩

private theorem ae_completedReceipt (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0<d) (hδ : 0<δ) (hvalid : input.headerValid)
    (hK₀ : target (input.prepare δ) k ≤ K₀) :
    let p := input.prepare δ
    let P := fixedStructure (Fin H) (Fin V) d k δ K₀
    ∀ᵐ z ∂seedMeasure p n k, ∃ r : Receipt H V n d k,
      completedReceipt input δ k z = some r ∧
      (∃ fuel, readCall input δ k fuel fuel (seedGapBits p n k z) (seedLocalBits p k z) = some r ∧
        r.bookCovers input δ (seedLocalBits p k z) fuel) ∧
      r.erased = paidSparseTrace input δ k z ∧ (∀ h, r.word h = liveOutput input δ k z h) ∧
      r.keyRowReads ≤ liveKeyReads input δ k z ∧ r.valueRowReads ≤ liveValueReads input δ k z ∧
      (r.work : ℝ≥0∞) ≤ liveBitBill input δ k (List.finRange H) (sparseTariff P (n+1))
        (denseConstant P*(addressWidth (n+1)+1)^2 : ℕ) z := by
  filter_upwards [ae_receipt_work input δ k K₀ hd hδ hvalid hK₀] with z hz
  obtain ⟨g,m,hz⟩ := hz
  let f := max g m
  obtain ⟨r,hr,ht,hw,hbook,hwork⟩ := hz f (le_max_left ..) f (le_max_right ..)
  obtain ⟨hk,hv⟩ := readCall_rowReads_le_live input δ k f f _ _ hr z ht
  exact ⟨r,completedReceipt_eq input δ k z f f le_rfl r hr,⟨f,hr,hbook⟩,ht,hw,hk,hv,hwork⟩

/-- The complete law, word guarantee, and costs all refer to the receipt
of the same paid call, with original BF16 values in the error scale. -/
theorem charged_bounded_envelope_retrieval (input : Input H V n d) (δ₀ R₀ : ℚ) (k : ℕ)
    (hd : 0<d) (hvalid : input.headerValid) {δ : ℝ}
    (hδ₀ : 0 < (δ₀ : ℝ)) (hδ : (δ₀ : ℝ) ≤ δ) (_hδ₁ : δ < 1)
    (hR : (input.prepare δ₀).ratio ≤ R₀) :
    let p := input.prepare δ₀
    let μ := seedMeasure p n k
    let receipt := completedReceipt input δ₀ k
    let K₀ := maxTarget (Fin H) δ₀ R₀ k
    FairPrefixLaw p n k ∧ MeasurePreserving (assembled p n k) μ (tapeLaw (Fin n)) ∧
    (∀ᵐ z ∂μ, ∃ r : Receipt H V n d k,
      receipt z = some r ∧
      (∃ fuel, readCall input δ₀ k fuel fuel (seedGapBits p n k z) (seedLocalBits p k z) = some r ∧
        r.bookCovers input δ₀ (seedLocalBits p k z) fuel) ∧
      (∀ trace, r.erased = some trace → AllChecked (fun j reply => ∀ h ∈ reply.checked, ∀ i,
        i ∈ reply.hits h ↔ assembled p n k z i ≤ input.weight h i / (height p n k j h : ℝ)) trace) ∧
      (∀ h, ∃ w : Fin V → ChargedWords.Word, r.bits h = some (fun c => (w c).bits))) ∧
    μ.real {z | ∃ r h w, receipt z = some r ∧ r.bits h = some (fun c => (w c).bits) ∧
      ¬ wordAccurate input.weight input.value h w} ≤ δ ∧
    (∫⁻ z, (((receipt z).elim 0 Receipt.keyRowReads : ℕ) : ℝ≥0∞) ∂μ) ≤ 2 + 2*(K₀ : ℝ≥0∞) ∧
    (∫⁻ z, (((receipt z).elim 0 Receipt.valueRowReads : ℕ) : ℝ≥0∞) ∂μ) ≤ 2 + 2*(K₀ : ℝ≥0∞) ∧
    (∫⁻ z, (receipt z).elim ⊤ (fun r => (r.work : ℝ≥0∞)) ∂μ) ≤
      polynomialBound (Fin H) (Fin V) d (n+1) k δ₀ R₀ := by
  let p := input.prepare δ₀
  let μ := seedMeasure p n k
  let receipt := completedReceipt input δ₀ k
  let K₀ := maxTarget (Fin H) δ₀ R₀ k
  have hfixed : target p k ≤ K₀ := header_target_le input δ₀ R₀ k hδ₀ hR
  have hδq : 0<δ₀ := by exact_mod_cast hδ₀
  have hready := ae_completedReceipt input δ₀ k K₀ hd hδq hvalid hfixed
  obtain ⟨hwords,haccuracy⟩ := live_word_certificate input δ₀ k hd hvalid hδ₀
  refine ⟨seed_prefixes_fair p n k, assembled_preserving p n k, ?_, ?_, ?_⟩
  · filter_upwards [hready,live_mask_law input δ₀ k hd hvalid,hwords] with z hz hm hw
    obtain ⟨r,hr,hfuel,ht,hword,_,_,_⟩ := hz
    exact ⟨r,hr,hfuel,fun t h => hm t (ht.symm.trans h),fun h => by
      obtain ⟨w,hresult⟩ := hw h
      exact ⟨w,(bit_output_word r h w).mpr ((hword h).trans hresult)⟩⟩
  · have hevent :
        {z | ∃ r h w, receipt z = some r ∧ r.bits h = some (fun c => (w c).bits) ∧
          ¬ wordAccurate input.weight input.value h w} =ᵐ[μ]
        {z | ∃ h w, liveOutput input δ₀ k z h = some w ∧ ¬ wordAccurate input.weight input.value h w} := by
      filter_upwards [hready] with z hz
      obtain ⟨r,hr,_,_,hw,_,_,_⟩ := hz
      change (∃ s h w, receipt z = some s ∧ s.bits h = some (fun c => (w c).bits) ∧
        ¬ wordAccurate input.weight input.value h w) ↔
        (∃ h w, liveOutput input δ₀ k z h = some w ∧ ¬ wordAccurate input.weight input.value h w)
      constructor
      · rintro ⟨s,h,w,hs,hbits,hbad⟩
        have hsr : s=r := Option.some.inj (hs.symm.trans hr)
        subst s
        exact ⟨h,w,(hw h).symm.trans ((bit_output_word r h w).mp hbits),hbad⟩
      · rintro ⟨h,w,hword,hbad⟩
        exact ⟨r,h,w,hr,(bit_output_word r h w).mpr ((hw h).trans hword),hbad⟩
    rw [measureReal_def,measure_congr hevent]
    exact haccuracy.trans hδ
  · let keys := fun z => (receipt z).elim 0 Receipt.keyRowReads
    let vals := fun z => (receipt z).elim 0 Receipt.valueRowReads
    have hreads : ∀ᵐ z ∂μ, keys z ≤ liveKeyReads input δ₀ k z ∧ vals z ≤ liveValueReads input δ₀ k z := by
      filter_upwards [hready] with z hz
      obtain ⟨r,hr,_,_,_,hk,hv,_⟩ := hz
      change receipt z = some r at hr
      simp only [keys,vals,hr,Option.elim_some]
      exact ⟨hk,hv⟩
    obtain ⟨hkey,hval⟩ := expected_rowReads_of_live input δ₀ k K₀ hd hvalid hδ₀ hfixed keys vals hreads
    refine ⟨hkey,hval,?_⟩
    apply expected_work_of_live_bill input δ₀ R₀ k (List.finRange H) (List.nodup_finRange H)
      hd hvalid hδ₀ hR
    filter_upwards [hready] with z hz
    obtain ⟨r,hr,_,_,_,_,_,hwork⟩ := hz
    change ((receipt z).elim ⊤ (fun r => (r.work : ℝ≥0∞))) ≤ _
    change receipt z = some r at hr
    rw [hr,Option.elim_some]
    exact hwork

end
end KVReads.SharedMarks.ChargedPacketReader
