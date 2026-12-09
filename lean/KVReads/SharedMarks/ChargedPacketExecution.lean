module

public import KVReads.SharedMarks.ChargedPacketBill
public import KVReads.SharedMarks.ChargedReceiptMark
public import KVReads.SharedMarks.ChargedPacketCost
public import KVReads.SharedMarks.ChargedPacketScanRun

/-! The same call that returns materialized FP32 words also returns the
trace and the data used to bill its discovery and dense completion. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBF16Call ChargedReader ChargedGrid ChargedFixedTariffs
open ChargedSeedCall ChargedBits ChargedDiscovery ChargedPayloadCache

noncomputable section

variable {H V n d k : ℕ} [NeZero H]

private theorem projected_funding (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (z : Seeds (input.prepare δ) n k) (vs : VisitLog H V n d k)
    (hv : vs.map (eraseVisit (fun s => s.1.core) PurchasedFrame.reply) = liveVisits input δ k z) :
    vs.length ≤ k+1 ∧ ∀ v ∈ vs, v.old.length ≤ addressCap (n+1) (target (input.prepare δ) k) ∧
      v.ranks.length ≤ addressCap (n+1) (target (input.prepare δ) k)+1 ∧
      v.paid.length ≤ addressCap (n+1) (target (input.prepare δ) k) := by
  obtain ⟨hlen,hfund⟩ := liveVisits_funded input δ k z
  have out (v) (hm : v ∈ vs) : (eraseVisit (fun s : CachedState H n d V k => s.1.core)
      (PurchasedFrame.reply (H := H) (V := V)) v) ∈ liveVisits input δ k z :=
    hv ▸ List.mem_map.mpr ⟨v,hm,rfl⟩
  exact ⟨by simpa [← hv] using hlen, fun v hm => (hfund _ (out v hm)).2⟩

omit [NeZero H] in
private theorem denseBill_cast_le (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0<d) (short : Bool) (logs : CallLogs H V n d k) :
    let r := makeReceipt input (prepare input δ k) (boot input) short logs
    let P := fixedStructure (Fin H) (Fin V) d k δ K₀
    (r.denseBill : ℝ≥0∞) ≤ if r.usesDense then
      (((n+1)*denseConstant P*(addressWidth (n+1)+1)^2 : ℕ) : ℝ≥0∞) else 0 := by
  let r := makeReceipt input (prepare input δ k) (boot input) short logs
  let P := fixedStructure (Fin H) (Fin V) d k δ K₀
  have h := makeReceipt_denseBill_le input δ k K₀ hd (boot input) (boot_valid input) short logs
  change r.denseBill ≤ (if r.usesDense then denseTariff P (n+1) else 0) at h
  change (r.denseBill : ℝ≥0∞) ≤ if r.usesDense then
    (((n+1)*denseConstant P*(addressWidth (n+1)+1)^2 : ℕ) : ℝ≥0∞) else 0
  by_cases huse : r.usesDense = true
  · rw [ite_eq_left huse] at h ⊢
    exact Nat.cast_le.mpr (h.trans (denseTariff_le P (Nat.succ_pos _)))
  · rw [ite_eq_right huse] at h ⊢
    exact_mod_cast h

private theorem receipt_words (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (hd : 0<d) (hδ : 0<δ) (z : Seeds (input.prepare δ) n k) (gf mf : ℕ)
    (r : Receipt H V n d k)
    (hr : readCall input δ k gf mf (seedGapBits (input.prepare δ) n k z)
      (seedLocalBits (input.prepare δ) k z) = some r)
    (ht : bitPaidTrace input δ k (List.finRange H) gf mf (seedGapBits (input.prepare δ) n k z)
      (seedLocalBits (input.prepare δ) k z) = some (paidSparseTrace input δ k z)) :
    r.erased = paidSparseTrace input δ k z ∧ ∀ h, r.word h = liveOutput input δ k z h := by
  have h := readCall_trace input δ k hd hδ gf mf
    (seedGapBits (input.prepare δ) n k z) (seedLocalBits (input.prepare δ) k z)
  rw [hr,ht] at h
  refine ⟨Option.some.inj h, ?_⟩
  intro head
  have hw := readCall_word input δ k hd hδ gf mf
    (seedGapBits (input.prepare δ) n k z) (seedLocalBits (input.prepare δ) k z) head
  rw [hr, bitOutput, ht] at hw
  by_cases hn : n+1 < target (input.prepare δ) k
  · simpa only [paidSparseTrace,liveOutput,ite_eq_left hn,Option.bind_some] using hw
  · simpa only [paidSparseTrace,liveOutput,ite_eq_right hn,Option.bind_some] using hw

def Receipt.bookCovers (r : Receipt H V n d k) (input : Input H V n d) (δ : ℚ)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (fuel : ℕ) : Prop :=
  ∃ fee, chargedScans input (prepare input δ k) (List.finRange H) bits fuel [] r.visits = some fee ∧
    fee + 4*r.rankSteps*workWidth H V n d^2 ≤ bookWork r.visits r.attempts

theorem ae_receipt_work (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0<d) (hδ : 0<δ) (hvalid : input.headerValid)
    (hK₀ : target (input.prepare δ) k ≤ K₀) :
    let p := input.prepare δ
    let P := fixedStructure (Fin H) (Fin V) d k δ K₀
    ∀ᵐ z ∂seedMeasure p n k, ∃ g m, ∀ gf ≥ g, ∀ mf ≥ m,
      ∃ r : Receipt H V n d k,
        readCall input δ k gf mf (seedGapBits p n k z) (seedLocalBits p k z) = some r ∧
        r.erased = paidSparseTrace input δ k z ∧
        (∀ h, r.word h = liveOutput input δ k z h) ∧
        r.bookCovers input δ (seedLocalBits p k z) mf ∧
        (r.work : ℝ≥0∞) ≤ liveBitBill input δ k (List.finRange H)
          (sparseTariff P (n+1)) (denseConstant P*(addressWidth (n+1)+1)^2 : ℕ) z := by
  let p := input.prepare δ
  let K := target p k
  let cap := addressCap (n+1) K
  let P := fixedStructure (Fin H) (Fin V) d k δ K₀
  let bank := prepare input δ k
  let store := boot input
  have hK : bank.result.1.2.1 = K := (prepare_spec input δ k hd hδ).2.1
  have hcap : bank.result.1.2.2 = cap := (prepare_spec input δ k hd hδ).2.2.1
  have hbase : prepare (inputView input store) δ k = bank :=
    prepare_inputView input δ k store (boot_valid input)
  filter_upwards [ae_cachedMeteredVisits input δ k hd hδ hvalid,
    ae_bitPaidTrace input δ k (List.finRange H) List.mem_finRange hd hvalid,
    ae_liveVisits_paid_nodup input δ k] with z hrun htrace hn
  obtain ⟨g,m,hrun⟩ := hrun
  obtain ⟨g',m',htrace⟩ := htrace
  refine ⟨max g g', max m m', fun gf hgf mf hmf => ?_⟩
  let gb := seedGapBits p n k z
  let mb := seedLocalBits p k z
  let read := readCall input δ k gf mf gb mb
  have htr := htrace gf ((le_max_right ..).trans hgf) mf ((le_max_right ..).trans hmf)
  have hentry : read = readPrepared input bank store gf mf gb mb := by
    change readPrepared input (prepare (inputView input store) δ k) store gf mf gb mb = _
    rw [hbase]
  by_cases small : n+1<K
  · let logs : CallLogs H V n d k := ([],[])
    let r := makeReceipt input bank store true logs
    have hr : read = some r := by
      rw [hentry]
      have hk : n+1 < bank.result.1.2.1 := hK ▸ small
      simp only [readPrepared,hk,ite_true,r,logs]
    obtain ⟨ht,hw⟩ := receipt_words input δ k hd hδ z gf mf r hr htr
    refine ⟨r,hr,ht,hw,⟨0,rfl,by
      simp [r,makeReceipt,logs,Receipt.rankSteps]⟩,?_⟩
    have hs := makeReceipt_sparseBill_le input δ k K₀ hd hδ hK₀ mb mf true logs
      (.done ..) (by simp [logs]) (by simp [logs]) rfl
    have hD := denseBill_cast_le input δ k K₀ hd true logs
    have hrD : r.usesDense = true := rfl
    change (r.denseBill : ℝ≥0∞) ≤ _ at hD
    rw [ite_eq_left hrD] at hD
    change n+1<target (input.prepare δ) k at small
    simp only [liveBitBill,ite_eq_left small]
    have hw0 : r.gapWork+r.markWork = 0 := rfl
    simp only [Receipt.work,hw0,Nat.add_zero,Nat.cast_add]
    exact add_le_add (Nat.cast_le.mpr hs) (by simpa only [Nat.mul_assoc,Nat.cast_mul,Nat.cast_add,Nat.cast_one] using hD)
  · obtain ⟨logs,hlogs,he,hG,hRank⟩ := hrun gf ((le_max_left ..).trans hgf) mf ((le_max_left ..).trans hmf)
    let r := makeReceipt input bank store false logs
    have hr : read = some r := by
      rw [hentry]
      simp only [readPrepared,show bank.result.1.2.1=K from hK,ite_eq_right small,
        show bank.result.1.2.2=cap from hcap]
      change (tryMeteredRun n cap (meteredDraw n K k gf gb)
        (onlineCachedPacket input bank (List.finRange H) mb mf) (List.finRange (k+1))
        (cachedInitial input k) []).map _ = _
      rw [hlogs]
      rfl
    obtain ⟨ht,hw⟩ := receipt_words input δ k hd hδ z gf mf r hr htr
    have hf := tryMeteredRun_followed _ _ _ _ _ _ _ hlogs
    have hb : r.bookCovers input δ mb mf :=
      (metered_cacheScans_le_bookWork input bank _ (List.nodup_finRange H) mb mf logs.1 logs.2 hf).2
    refine ⟨r,hr,ht,hw,hb,?_⟩
    obtain ⟨hlen,hfund⟩ := projected_funding input δ k z logs.1 he
    have hs := makeReceipt_sparseBill_le input δ k K₀ hd hδ hK₀ mb mf false logs hf hlen hfund hRank
    have hm := receipt_markWork_eq input δ k bank (parameters_eq input δ k hd hδ)
      (List.finRange H) z mf r hf he hn
    have hD := denseBill_cast_le input δ k K₀ hd false logs
    change ¬ n+1 < target (input.prepare δ) k at small
    have hdense : r.usesDense = hasDense (liveTrace input δ k z) := by
      simp only [Receipt.usesDense,ht,paidSparseTrace,ite_eq_right small,Option.elim_some]
    change (r.denseBill : ℝ≥0∞) ≤ _ at hD
    rw [hdense] at hD
    have hG' : (r.gapWork : ℝ≥0∞) ≤ _ := hG
    simp only [Receipt.work,Nat.cast_add,liveBitBill,ite_eq_right small]
    refine add_le_add ?_ ?_
    · rw [← add_assoc]
      refine add_le_add (add_le_add (Nat.cast_le.mpr hs) hG') hm.le
    · simpa only [Nat.mul_assoc,Nat.cast_mul,Nat.cast_add,Nat.cast_one] using hD

end
end KVReads.SharedMarks.ChargedPacketReader
