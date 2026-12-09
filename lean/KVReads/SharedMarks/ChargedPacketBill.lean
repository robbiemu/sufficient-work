module

public import KVReads.SharedMarks.ChargedPacketReader
public import KVReads.SharedMarks.ChargedPacketAdmin
public import KVReads.SharedMarks.ChargedPacketVisitBounds
public import KVReads.SharedMarks.ChargedVisitChain

/-! The work charge is computed from the returned packets and their paid
visits. Only the growth analysis uses a bound on the target or ratio. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBF16Call ChargedReader ChargedGrid ChargedFixedTariffs
open ChargedSeedCall ChargedBits ChargedDiscovery
open ChargedPayloadWork (sum_map_le_mul)

variable {H V n d k : ℕ}

def Receipt.sparseBill (r : Receipt H V n d k) : ℕ :=
  r.setupWork + (r.headWork + r.scoreWork + bookWork r.visits r.attempts)

def Receipt.usesDense (r : Receipt H V n d k) : Bool := r.erased.elim true hasDense

def Receipt.denseBill (r : Receipt H V n d k) : ℕ :=
  if r.usesDense then (∑ h, (r.outputs.get h).2) +
    (n+1)*20*(H+1)*(addressWidth (n+1)+d+V+4)^2
  else 0

def Receipt.work (r : Receipt H V n d k) : ℕ :=
  r.sparseBill + (r.gapWork + r.markWork) + r.denseBill

theorem makeReceipt_denseBill_le (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0 < d) (store : ChargedPayloadCache.Store n d V) (hs : store.Valid input)
    (short : Bool) (log : CallLogs H V n d k) :
    let P := fixedStructure (Fin H) (Fin V) d k δ K₀
    let r := makeReceipt input (prepare input δ k) store short log
    r.denseBill ≤ if r.usesDense then denseTariff P (n+1) else 0 := by
  dsimp only [Receipt.denseBill]
  split
  · have hw (h : Fin H) := (makeReceipt_issues input δ k hd store hs short log h).2
    simp_rw [hw]
    exact densePackets_work_le input δ k K₀ hd _
  · exact le_rfl

private theorem Followed.call {L S T : Type} {ctl : PartialControl L S T} {s old vs}
    (hf : Followed ctl s old vs) (v : Visit L S T) (hv : v ∈ vs)
    (f : T) (hr : v.outcome = .inr f) :
    ∃ next, ctl v.state v.level v.paid = some (f,next) := by
  induction hf with
  | done => simp at hv
  | overrun =>
    have := List.mem_singleton.mp hv
    subst v
    contradiction
  | halt l s old ranks bought reply step =>
    have := List.mem_singleton.mp hv
    subst v
    cases hr
    exact ⟨none,step⟩
  | more l s old ranks bought reply next tail step rest ih =>
    rcases List.mem_cons.mp hv with rfl | hv
    · cases hr
      exact ⟨some next,step⟩
    · exact ih hv

theorem makeReceipt_sparseBill_le [NeZero H] (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0 < d) (hδ : 0 < δ) (hK : target (input.prepare δ) k ≤ K₀)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (fuel : ℕ)
    (short : Bool) (log : CallLogs H V n d k)
    (hf : Followed (onlineCachedPacket input (prepare input δ k) (List.finRange H) bits fuel)
      (cachedInitial input k) [] log.1)
    (hlen : log.1.length ≤ k+1)
    (hbound : ∀ v ∈ log.1, v.old.length ≤ addressCap (n+1) (target (input.prepare δ) k) ∧
      v.ranks.length ≤ addressCap (n+1) (target (input.prepare δ) k)+1 ∧
      v.paid.length ≤ addressCap (n+1) (target (input.prepare δ) k))
    (hrank : (log.2.map GapAttempt.rankSteps).sum =
      (log.1.map (fun v => (v.ranks.map (fun r => (scanRank v.old r).2)).sum)).sum) :
    let P := fixedStructure (Fin H) (Fin V) d k δ K₀
    (makeReceipt input (prepare input δ k) (ChargedPayloadCache.boot input) short log).sparseBill ≤
      sparseTariff P (n+1) := by
  let N := n+1
  let P := fixedStructure (Fin H) (Fin V) d k δ K₀
  let A := addressCap N K₀
  let bank := prepare input δ k
  let G := gateTariff P N
  let W := wordTariff P N
  let D := dotFee P
  let F := H*(G + A*D + V*W)
  let r := makeReceipt input bank (ChargedPayloadCache.boot input) short log
  have hac : addressCap N (target (input.prepare δ) k) ≤ A :=
    Nat.add_le_add_right (Nat.mul_le_mul_left _ hK) _
  have hb' := bookWork_le δ K₀ log.1 log.2 (fun v hv => by
    obtain ⟨ho,hr,hp⟩ := hbound v hv
    exact ⟨ho.trans hac, hr.trans (Nat.succ_le_succ hac), hp.trans hac⟩) hrank
  have hb : bookWork log.1 log.2 ≤ log.1.length*bookTariff P N := by
    simpa only [P,fixedStructure_fin] using hb'
  have hframe (f) (hframe : f ∈ r.paidFrames) : f.frame.payloadFee + f.scoreWork ≤ F := by
    obtain ⟨v,hv,hvf⟩ := List.mem_filterMap.mp hframe
    have hvr : v.outcome = .inr f := by
      cases hh : v.outcome <;> simp_all
    obtain ⟨next,step⟩ := Followed.call hf v hv f hvr
    obtain ⟨b,_,he,_,_,_,hscore⟩ :=
      onlineCachedPacket_origin input bank (List.finRange H) bits fuel v.state v.level v.paid step
    have hp := (hbound v hv).2.2
    have hhead := coreFrame_payloadFee_le input δ k K₀ hd hδ hK
      (ChargedPayloadCache.valueView b.store) b.mask v.state.1.core v.level v.paid hp
    have hp' : (paidFinRows n v.paid).length ≤ A := (paidFinRows_length_le n v.paid).trans (hp.trans hac)
    have hah : ((List.finRange H).filter (· ∈ v.state.1.core.active)).length ≤ H :=
      (List.length_filter_le ..).trans (by simp)
    have hdot : f.scoreWork ≤ A*(H*D) := by
      exact hscore.trans (Nat.mul_le_mul hp' (Nat.mul_le_mul_right _ hah))
    have hfee : f.frame.payloadFee ≤ H*(G+V*W) := by
      simpa only [he, Frame.payloadFee] using hhead
    exact (Nat.add_le_add hfee hdot).trans_eq (by unfold F; ring)
  have hl : r.paidFrames.length ≤ log.1.length := List.length_filterMap_le ..
  have hsp : r.headWork + r.scoreWork ≤ log.1.length*F := by
    simpa only [Receipt.headWork, Receipt.scoreWork, List.sum_map_add] using
      sum_map_le_mul r.paidFrames _ hl hframe
  have hsetup := prepare_work_le input δ k K₀ hd hδ
  have he : F+bookTariff P N = bandTariff P N := by
    simp only [bandTariff,P,fixedStructure_fin,F,A,G,W,D]
    ring
  change bank.result.2 + (r.headWork + r.scoreWork + bookWork log.1 log.2) ≤ sparseTariff P N
  calc
    _ ≤ setupTariff P N + (log.1.length*F+log.1.length*bookTariff P N) :=
      Nat.add_le_add hsetup (Nat.add_le_add hsp hb)
    _ = setupTariff P N + log.1.length*bandTariff P N := by rw [← Nat.mul_add, he]
    _ ≤ _ := by
      unfold sparseTariff
      exact Nat.add_le_add_left (Nat.mul_le_mul_right _ hlen) _

end KVReads.SharedMarks.ChargedPacketReader
