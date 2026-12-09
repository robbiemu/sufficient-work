module

public import KVReads.SharedMarks.ChargedPacketReader
public import KVReads.SharedMarks.ChargedVisitChain
public import KVReads.SharedMarks.ChargedLiveBill

/-! Row purchases by the persistent BF16 stores, including the funded prefix
of a capped band and the shared dense image. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedPayloadCache ChargedSeedCall ChargedReader ChargedFixedTariffs
open ChargedBits ChargedDiscovery ChargedRunCost ChargedValueReads

variable {H V n d k : ℕ} {δ : ℚ}

private structure Holds (input : Input H V n d) (st : CachedState H n d V k) (old : List ℕ) : Prop where
  valid : st.2.Valid input
  keys : ∀ i ∈ retained n old, lookup st.2.keys i ≠ none
  values : ∀ i ∈ st.1.core.cachedValues, lookup st.2.values i ≠ none

private theorem prepareBand_holds (input : Input H V n d) (p : Parameters (Fin H))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (st : CachedState H n d V k) (hs : st.2.Valid input) (j : Fin (k+1)) (paid : List ℕ)
    (b : Band (Fin H) n d V k) (hb : prepareBand input p order bits R st.1 st.2 j paid = some b) :
    (∀ i ∈ retained n paid, lookup b.store.keys i ≠ none) ∧
      ∀ i, i ∈ allHits b.heads b.records (paidFinRows n paid) ∨ lookup st.2.values i ≠ none →
        lookup b.store.values i ≠ none := by
  dsimp only [prepareBand] at hb
  generalize collect _ _ = served at hb
  cases served with
  | none => contradiction
  | some rs =>
    cases hb
    let rows := paidFinRows n paid
    let needed := allHits (order.filter (· ∈ st.1.core.active)) (rs.map Prod.fst) rows
    have hkey := (fill_spec (fun i => copyRow (input.poolKey i)) rows st.2.keys hs.1).1
    have hval := (fill_spec (fun i => copyRow (input.value (some i))) needed st.2.values hs.2.1).1
    constructor
    · intro i hi
      change lookup (fill _ rows st.2.keys).1 i ≠ none
      rw [hkey, ite_eq_left ((mem_paidFinRows i paid).mpr hi)]
      exact Option.some_ne_none _
    · intro i hi
      change i ∈ needed ∨ lookup st.2.values i ≠ none at hi
      change lookup (fill _ needed st.2.values).1 i ≠ none
      rw [hval]
      split
      · exact Option.some_ne_none _
      · exact hi.resolve_left ‹_›

private theorem coreFrame_newValues (bank : Installed (shape H V d k δ)) (b : Band (Fin H) n d V k)
    (state : State (Fin H) n) (j : Fin (k+1)) (paid : List ℕ) (heads : ∀ h, h ∈ b.heads ↔ h ∈ state.active) :
    let step := coreFrame bank (valueView b.store) b.mask state j paid
    step.1.newValues = (allHits b.heads b.records (paidFinRows n paid)).toFinset \ state.cachedValues ∧
      ∀ s, step.2 = some s → s.cachedValues = state.cachedValues ∪ step.1.newValues := by
  let headsTable := Table.ofFn H fun h => paidHead (bank.atHead h).2 (shape H V d k δ) bank.result.1.2.1
    (decide (h ∈ state.active)) (decide (j = Fin.last k)) j.val paid (b.mask h) (valueView b.store)
  have hits (h : Fin H) (ha : h ∈ state.active) :
      (headsTable.get h).hits.toFinset = paidHits (fun _ => b.mask) j paid h := by
    simp only [headsTable, Table.get_ofFn, paidHead, ha, decide_true, ite_true]
    exact (paidListRun_spec paid (fun _ => b.mask) j h).1
  have needed : state.active.biUnion (fun h => (headsTable.get h).hits.toFinset) =
      (allHits b.heads b.records (paidFinRows n paid)).toFinset := by
    ext i
    rw [Finset.mem_biUnion, List.mem_toFinset, allHits_mem, mem_paidFinRows]
    constructor
    · rintro ⟨h,ha,hi⟩
      obtain ⟨hp,hm⟩ := Finset.mem_filter.mp ((hits h ha) ▸ hi)
      exact ⟨hp,h,(heads h).mpr ha,hm⟩
    · rintro ⟨hp,h,hh,hm⟩
      have ha := (heads h).mp hh
      exact ⟨h,ha,(hits h ha) ▸ Finset.mem_filter.mpr ⟨hp,hm⟩⟩
  constructor
  · exact congrArg (· \ state.cachedValues) needed
  · intro s hn
    unfold coreFrame at hn
    dsimp only at hn
    split at hn
    · cases hn
      rfl
    · contradiction

private theorem step_reads (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (hall : ∀ h, h ∈ order) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (st : CachedState H n d V k) (old bought : List ℕ) (hs : Holds input st old) (j : Fin (k+1))
    {f next} (step : onlineCachedPacket input bank order bits R st j (old.merge bought (· ≤ ·)) = some (f,next)) :
    f.keyReads.length ≤ bought.length ∧ f.valueReads.length ≤ f.frame.newValues.card ∧
      ∀ s, next = some s → Holds input s (old.merge bought (· ≤ ·)) := by
  let paid := old.merge bought (· ≤ ·)
  obtain ⟨b,hb,hframe,hkeys,hvals,hnext,_⟩ := onlineCachedPacket_origin input bank order bits R st j paid step
  obtain ⟨hvalid,hheads,_,_,_,hkn,hvn,hkey,hval⟩ := prepareBand_spec input (parameters bank) order bits R
    st.1 st.2 hs.valid j paid b hb
  have heads (h : Fin H) : h ∈ b.heads ↔ h ∈ st.1.core.active := by simp [hheads,hall]
  obtain ⟨hnew,hkeep⟩ := coreFrame_newValues bank b st.1.core j paid heads
  have hfv : f.frame.newValues = (allHits b.heads b.records (paidFinRows n paid)).toFinset \ st.1.core.cachedValues :=
    (congrArg Frame.newValues hframe).trans hnew
  refine ⟨?_,?_,?_⟩
  · rw [hkeys, ← List.toFinset_card_of_nodup hkn]
    refine (Finset.card_le_card (t := retained n bought) ?_).trans (retained_card_le n bought)
    intro i hi
    obtain ⟨hip,hmiss⟩ := (hkey i).mp (List.mem_toFinset.mp hi)
    rw [mem_retained, List.mem_merge] at hip
    exact (mem_retained bought i).mpr (hip.resolve_left fun ho => hs.keys i ((mem_retained old i).mpr ho) hmiss)
  · rw [hvals, ← List.toFinset_card_of_nodup hvn, hfv]
    apply Finset.card_le_card
    intro i hi
    obtain ⟨hit,hmiss⟩ := (hval i).mp (List.mem_toFinset.mp hi)
    exact Finset.mem_sdiff.mpr ⟨List.mem_toFinset.mpr hit,fun hc => hs.values i hc hmiss⟩
  · intro s heq
    rw [hnext] at heq
    obtain ⟨core,hcore,rfl⟩ := Option.map_eq_some_iff.mp heq
    obtain ⟨hk,hv⟩ := prepareBand_holds input (parameters bank) order bits R st hs.valid j paid b hb
    refine ⟨hvalid,hk,?_⟩
    intro i hi
    change i ∈ core.cachedValues at hi
    rw [hkeep core hcore, hnew] at hi
    rcases Finset.mem_union.mp hi with hc | hn
    · exact hv i (.inr (hs.values i hc))
    · exact hv i (.inl (List.mem_toFinset.mp (Finset.mem_sdiff.mp hn).1))

/-- This is the precise shared-image guard in the output dispatcher. -/
def Receipt.copiedDense (r : Receipt H V n d k) : Bool :=
  (packetTrace r.short r.visits).elim true hasOverrun

/-- The boot copies the reference key, each sparse miss copies one row, and
an invoked dense supplier copies every original nonreference row once. -/
def Receipt.keyRowReads (r : Receipt H V n d k) : ℕ :=
  1 + r.sparseKeyReads.length + if r.copiedDense then n else 0

/-- Value purchases use the same shared-image guard and their own miss list. -/
def Receipt.valueRowReads (r : Receipt H V n d k) : ℕ :=
  1 + r.sparseValueReads.length + if r.copiedDense then n else 0

private theorem overrun_project {L F A : Type*} (fn : F → A) (t : Run L F) :
    hasOverrun t = hasDense (projectRun fn t) := by
  induction t with
  | finished | overrun => rfl
  | completed _ _ _ _ ih => exact ih

theorem Receipt.copiedDense_eq (r : Receipt H V n d k) : r.copiedDense = r.erased.elim true hasDense := by
  unfold Receipt.copiedDense Receipt.erased
  cases packetTrace r.short r.visits with
  | none => rfl
  | some t => exact overrun_project Frame.reply t

private theorem prefix_reads_le (input : Input H V n d) (st : Store n d V) (hs : st.Valid input)
    (bought : List ℕ) : (buyKeys input (paidFinRows n bought) st).2.length ≤ bought.length := by
  let xs := paidFinRows n bought
  obtain ⟨_,hm,hn,_⟩ := fill_spec (fun i => copyRow (input.poolKey i)) xs st.keys hs.1
  change (fill (fun i => copyRow (input.poolKey i)) xs st.keys).2.length ≤ _
  rw [← List.toFinset_card_of_nodup hn]
  refine (Finset.card_le_card (t := xs.toFinset) ?_).trans ((List.toFinset_card_le xs).trans (paidFinRows_length_le ..))
  intro i hi
  exact List.mem_toFinset.mpr ((hm i).mp (List.mem_toFinset.mp hi)).1

private abbrev projectReads (vs : List (CallVisit H V n d k)) :=
  projectRun (fun f : PurchasedFrame H V n => f.frame.reply) (replayVisits vs)

private abbrev completedFrames (vs : List (CallVisit H V n d k)) :=
  vs.filterMap fun v => v.outcome.elim (fun _ => none) some

private abbrev boughtKeys (input : Input H V n d) (vs : List (CallVisit H V n d k)) :=
  ((completedFrames vs).flatMap PurchasedFrame.keyReads).length + ((fundedPrefix input vs).elim [] Prod.snd).length

private abbrev boughtValues (vs : List (CallVisit H V n d k)) :=
  ((completedFrames vs).flatMap PurchasedFrame.valueReads).length

private theorem followed_reads (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (hall : ∀ h, h ∈ order) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    {st old vs} (chain : Followed (onlineCachedPacket input bank order bits R) st old vs)
    (hs : Holds input st old) :
    old.length + boughtKeys input vs + (if hasDense (projectReads vs) then n else 0) ≤
        keyPurchases (n+1) old.length (projectReads vs) ∧
      boughtValues vs + (if hasDense (projectReads vs) then n else 0) ≤
        valuePurchases (n+1) (projectReads vs) := by
  induction chain with
  | done st old =>
    simp [boughtKeys, boughtValues, completedFrames, fundedPrefix, projectReads, replayVisits, projectRun,
      hasDense, keyPurchases, valuePurchases]
  | overrun l st old ranks bought trigger =>
    have hp := prefix_reads_le input st.2 hs.valid bought
    change old.length + (0 + (buyKeys input (paidFinRows n bought) st.2).2.length) + n ≤
        old.length + bought.length + (n+1) ∧ 0+n ≤ n+1
    omega
  | halt l st old ranks bought f step =>
    obtain ⟨hk,hv,_⟩ := step_reads input bank order hall bits R st old bought hs l step
    simp [boughtKeys, boughtValues, completedFrames, fundedPrefix, projectReads, replayVisits, projectRun,
      hasDense, keyPurchases, valuePurchases, Visit.paid, Frame.reply] at *
    exact ⟨hk,hv⟩
  | more l st old ranks bought f next tail step _ ih =>
    obtain ⟨hk,hv,hn⟩ := step_reads input bank order hall bits R st old bought hs l step
    obtain ⟨tk,tv⟩ := ih (hn next rfl)
    let t := projectReads tail
    let dense := if hasDense t then n else 0
    change old.length + ((f.keyReads ++ (completedFrames tail).flatMap PurchasedFrame.keyReads).length +
        ((fundedPrefix input tail).elim [] Prod.snd).length) + dense ≤
          keyPurchases (n+1) (old.merge bought (· ≤ ·)).length t ∧
      (f.valueReads ++ (completedFrames tail).flatMap PurchasedFrame.valueReads).length + dense ≤
          f.frame.newValues.card + valuePurchases (n+1) t
    change (old.merge bought (· ≤ ·)).length + boughtKeys input tail + dense ≤
      keyPurchases (n+1) (old.merge bought (· ≤ ·)).length t at tk
    change boughtValues tail + dense ≤ valuePurchases (n+1) t at tv
    simp only [List.length_append, List.length_merge, boughtKeys, boughtValues] at tk tv ⊢
    omega

theorem readCall_rowReads (input : Input H V n d) (δ : ℚ) (k gf mf : ℕ)
    (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool)
    {r : Receipt H V n d k} (hr : readCall input δ k gf mf gb mb = some r) :
    r.keyRowReads ≤ r.erased.elim (n+2) (fun t => 1 + keyPurchases (n+1) 0 t) ∧
      r.valueRowReads ≤ r.erased.elim (n+2) (fun t => 1 + valuePurchases (n+1) t) := by
  let bank := prepare input δ k
  let st := cachedInitial input k
  dsimp only [readCall] at hr
  rw [prepare_inputView input δ k (boot input) (boot_valid input)] at hr
  dsimp only [readPrepared] at hr
  split at hr
  · cases hr
    simp [Receipt.keyRowReads, Receipt.valueRowReads, Receipt.copiedDense, Receipt.erased,
      Receipt.sparseKeyReads, Receipt.sparseValueReads, Receipt.paidFrames, makeReceipt, packetTrace, fundedPrefix]
    omega
  · obtain ⟨logs,hrun, rfl⟩ := Option.map_eq_some_iff.mp hr
    have chain := tryMeteredRun_followed n bank.result.1.2.2 (meteredDraw n bank.result.1.2.1 k gf gb)
      (onlineCachedPacket input bank (List.finRange H) mb mf) (List.finRange (k+1)) st [] hrun
    have hs : Holds input st [] := ⟨boot_valid input, by simp, by simp [st,cachedInitial,OnlineState.initial,initial]⟩
    obtain ⟨hk,hv⟩ := followed_reads input bank (List.finRange H) (by simp) mb mf chain hs
    simp only [Receipt.keyRowReads, Receipt.valueRowReads, Receipt.copiedDense_eq, Receipt.erased,
      Receipt.sparseKeyReads, Receipt.sparseValueReads, Receipt.paidFrames, makeReceipt, packetTrace,
      Bool.false_eq_true, ite_false, Option.map_some, Option.elim_some, List.length_append, projectRun_comp]
    dsimp only [boughtKeys,boughtValues,completedFrames,projectReads,List.length_nil,Nat.zero_add] at hk hv
    omega

theorem readCall_rowReads_le_live [NeZero H] (input : Input H V n d) (δ : ℚ) (k gf mf : ℕ)
    (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool)
    {r : Receipt H V n d k} (hr : readCall input δ k gf mf gb mb = some r)
    (z : Seeds (input.prepare δ) n k) (ht : r.erased = paidSparseTrace input δ k z) :
    r.keyRowReads ≤ liveKeyReads input δ k z ∧ r.valueRowReads ≤ liveValueReads input δ k z := by
  have h := readCall_rowReads input δ k gf mf gb mb hr
  rw [ht] at h
  by_cases short : n+1 < target (input.prepare δ) k <;>
    simpa [paidSparseTrace,liveKeyReads,liveValueReads,short] using h

/-- Both physical miss counts are dominated by the integrable tape key count.
This transfers the uniform read bound to any selection of successful receipts
satisfying the proved pointwise comparison. -/
theorem expected_rowReads_of_live [NeZero H] (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0 < d) (hvalid : input.headerValid) (hδ : 0 < (δ : ℝ)) (hfixed : target (input.prepare δ) k ≤ K₀)
    (keys vals : Seeds (input.prepare δ) n k → ℕ)
    (hle : ∀ᵐ z ∂seedMeasure (input.prepare δ) n k,
      keys z ≤ liveKeyReads input δ k z ∧ vals z ≤ liveValueReads input δ k z) :
    (∫⁻ z, (keys z : ℝ≥0∞) ∂seedMeasure (input.prepare δ) n k) ≤ 2 + 2*(K₀ : ℝ≥0∞) ∧
      (∫⁻ z, (vals z : ℝ≥0∞) ∂seedMeasure (input.prepare δ) n k) ≤ 2 + 2*(K₀ : ℝ≥0∞) := by
  let p := input.prepare δ
  let μ := seedMeasure p n k
  let tapeKeys := fun z => keyReads p input.value input.weight k (assembled p n k z)
  have agree : ∀ᵐ z ∂μ, liveKeyReads input δ k z = tapeKeys z ∧ liveValueReads input δ k z ≤ tapeKeys z := by
    filter_upwards [liveTrace_matches input δ k] with z hz
    by_cases short : n+1 < target (input.prepare δ) k
    · simp only [liveKeyReads,liveValueReads,tapeKeys,keyReads,p,ite_eq_left short]
      omega
    · refine ⟨by simp [liveKeyReads,tapeKeys,keyReads,p,short,hz],?_⟩
      simpa [liveValueReads,tapeKeys,valueReads,keyReads,p,short,hz] using
        valueReads_le_keyReads p input.value input.weight k (assembled p n k z)
  have hi : Integrable (fun z => (tapeKeys z : ℝ)) μ :=
    (assembled_preserving p n k).integrable_comp_of_integrable (keyReads_integrable p input.value input.weight k)
  have he : (fun z => (tapeKeys z : ℝ)) =ᵐ[μ] fun z => (liveKeyReads input δ k z : ℝ) := by
    filter_upwards [agree] with z hz using congrArg Nat.cast hz.1.symm
  have integral_bound : (∫ z, (tapeKeys z : ℝ) ∂μ) ≤ ((2+2*K₀ : ℕ) : ℝ) := by
    rw [integral_congr_ae he]
    exact_mod_cast (live_uniform_row_reads input δ k K₀ hd hvalid hδ hfixed).1
  have monotone := ENNReal.ofReal_le_ofReal integral_bound
  rw [ofReal_integral_eq_lintegral_ofReal hi (Filter.Eventually.of_forall fun _ => Nat.cast_nonneg _)] at monotone
  have tape_bound : (∫⁻ z, (tapeKeys z : ℝ≥0∞) ∂μ) ≤ 2 + 2*(K₀ : ℝ≥0∞) := by
    simp only [ENNReal.ofReal_natCast] at monotone
    simpa only [Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat] using monotone
  constructor
  · apply le_trans (lintegral_mono_ae ?_) tape_bound
    filter_upwards [agree,hle] with z hz h
    exact Nat.cast_le.mpr (h.1.trans_eq hz.1)
  · apply le_trans (lintegral_mono_ae ?_) tape_bound
    filter_upwards [agree,hle] with z hz h
    exact Nat.cast_le.mpr (h.2.trans hz.2)

end KVReads.SharedMarks.ChargedPacketReader
