module

public import KVReads.SharedMarks.ChargedCachedPacket
public import KVReads.SharedMarks.ChargedMeteredSeeds
public import KVReads.SharedMarks.ChargedArrivalRun

/-! The materialized-cache execution produces the same funded transcript as
the coupled tape. Its gap bill is bounded using the same requests. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBF16Call ChargedReader ChargedSeedCall ChargedBits ChargedDiscovery
open ChargedPayloadCache ChargedGrid

noncomputable section

variable {H V n d : ℕ} [NeZero H]

def PurchasedFrame.reply (f : PurchasedFrame H V n) : Reply (Fin H) (Fin V) n := f.frame.reply

private theorem cachedStepAgreement (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (hd : 0<d) (hδ : 0<δ) (z : Seeds (input.prepare δ) n k)
    (bound : Fin n → Fin (k+1) → ℕ) (ready : OnlineReady input (input.prepare δ) k z bound)
    (hB : ∀ h, 1 ≤ (input.prepare δ).upper h) (R : ℕ) (hR : ∀ i birth, bound i birth ≤ R)
    (st : CachedState H n d V k) (j : Fin (k+1)) (old paid : List ℕ)
    (valid : st.2.Valid input ∧ HandlesValid (input.prepare δ) k z bound old st.1)
    (born : ∀ i ∈ retained n paid, i ∉ retained n old → z.1 ∈ entered (input.prepare δ) k j i) :
    let p := input.prepare δ
    let pcs := fun x : CachedState H n d V k => x.1.core
    let complete := control p input.value (completeTest p input.weight (assembled p n k z))
    let run := onlineCachedPacket input (prepare input δ k) (List.finRange H) (seedLocalBits p k z) R
    StepAgreement pcs complete (projectControl PurchasedFrame.reply run) st j paid
      (fun t => t.2.Valid input ∧ HandlesValid p k z bound paid t.1) := by
  let p := input.prepare δ
  let order := List.finRange H
  let bits := seedLocalBits p k z
  let bank := prepare input δ k
  let run := onlineCachedPacket input bank order bits R
  let original := onlineControl input p order bits R
  have hall (h) : h ∈ order := List.mem_finRange h
  have hp := onlineCachedPacket_project input bank order hall bits R st valid.1 j paid
  have he := onlinePacket_project input δ k hd hδ order bits R st.1 j paid
  have hproj : (run st j paid).map (fun r => (r.1.reply,r.2.map Prod.fst)) = original st.1 j paid := by
    change _ = onlineControl input p order bits R st.1 j paid
    rw [← he, ← hp, Option.map_map]
    rfl
  obtain ⟨reply,next,ho,hc,hn⟩ := onlineControl_step input p k z bound ready hd hB order hall
    R hR st.1 j old paid valid.2 born
  change original st.1 j paid = _ at ho
  rcases hresult : run st j paid with _ | ⟨frame,tail⟩
  · rw [ho,hresult] at hproj
    contradiction
  · rw [ho,hresult] at hproj
    have hs : some (frame.reply, tail.map Prod.fst) = some (reply,next) := hproj
    obtain ⟨hr,ht⟩ := Prod.mk.inj (Option.some.inj hs)
    subst reply
    subst next
    refine ⟨frame.reply,tail,?_,?_,?_⟩
    · change (run st j paid).map (fun r => (r.1.reply,r.2)) = _
      rw [hresult]
      rfl
    · simpa only [Option.map_map, Function.comp_def] using hc
    · intro t ht
      change tail = some t at ht
      subst tail
      exact ⟨onlineCachedPacket_valid input bank order bits R st valid.1 j paid hresult,
        hn t.1 rfl⟩

abbrev VisitLog (H V n d k : ℕ) :=
  List (Visit (Fin (k+1)) (CachedState H n d V k) (PurchasedFrame H V n))

abbrev AttemptLog (k : ℕ) := List (GapAttempt (Fin (k+1)))

theorem ae_cachedMeteredVisits (input : Input H V n d) (δ : ℚ) (k : ℕ)
    (hd : 0 < d) (hδ : 0 < δ) (hvalid : input.headerValid) :
    let p := input.prepare δ
    let K := target p k
    let cap := addressCap (n+1) K
    let order := List.finRange H
    ∀ᵐ z ∂seedMeasure p n k, ∃ gBound mBound, ∀ gf ≥ gBound, ∀ mf ≥ mBound,
      ∃ result : VisitLog H V n d k × AttemptLog k,
        tryMeteredRun n cap (meteredDraw n K k gf (seedGapBits p n k z))
          (onlineCachedPacket input (prepare input δ k) order (seedLocalBits p k z) mf)
          (List.finRange (k+1)) (cachedInitial input k) [] = some result ∧
        result.1.map (eraseVisit (fun s => s.1.core) PurchasedFrame.reply) = liveVisits input δ k z ∧
        ((result.2.map GapAttempt.fee).sum : ℝ≥0∞) ≤ freshGapCharge p n k z
          (control p input.value (completeTest p input.weight (assembled p n k z))) (initial n) ∧
        (result.2.map GapAttempt.rankSteps).sum =
          (result.1.map fun v => (v.ranks.map (fun r => (scanRank v.old r).2)).sum).sum := by
  let p := input.prepare δ
  let K := target p k
  let cap := addressCap (n+1) K
  let order := List.finRange H
  have hB (h : Fin H) : 1 ≤ p.upper h := by exact_mod_cast (input.envelopes δ hd hvalid h).upper_ref
  filter_upwards [ae_meteredDraw p n k, ae_onlineReady input p k hd hB, live_arrivals input δ k] with z hg hm hborn
  obtain ⟨hseed,gBound,hg⟩ := hg
  obtain ⟨bound,ready⟩ := hm
  let mBound := Finset.univ.sup (fun t : Fin n × Fin (k+1) => bound t.1 t.2)
  refine ⟨gBound,mBound,fun gf hgf mf hmf => ?_⟩
  let ctl : PaidControl (Fin (k+1)) (State (Fin H) n) (Reply (Fin H) (Fin V) n) :=
    control p input.value (completeTest p input.weight (assembled p n k z))
  let draw := meteredDraw n K k gf (seedGapBits p n k z)
  let e := gapDraw p n k z
  let real := onlineCachedPacket input (prepare input δ k) order (seedLocalBits p k z) mf
  let es := fun s : CachedState H n d V k => s.1.core
  let st := cachedInitial input k
  have hmark (i birth) : bound i birth ≤ mf :=
    (Finset.le_sup (f := fun t : Fin n × Fin (k+1) => bound t.1 t.2)
      (Finset.mem_univ (i,birth))).trans hmf
  have hg' : ∀ j old serial, serial<n+1 → ∀ m≤n,
      (draw j old serial m).map Prod.fst = some (e j old serial m) := hg gf hgf
  have htry := tryRun_eq n cap (fun j old serial m => (draw j old serial m).map Prod.fst) e hg'
    ctl (List.finRange (k+1)) (initial n) []
  have hinit : st.2.Valid input ∧ HandlesValid p k z bound [] st.1 :=
    ⟨boot_valid input, initialHandlesValid p k z bound⟩
  have hag := controlsAgree_of_arrivals cap (fun j old serial m => (draw j old serial m).map Prod.fst)
    es ctl (projectControl PurchasedFrame.reply real) (fun j i => z.1 ∈ entered p k j i)
    (fun rows s => s.2.Valid input ∧ HandlesValid p k z bound rows s.1)
    (fun s old rows j hs hb => cachedStepAgreement input δ k hd hδ z bound ready hB mf hmark s j old rows hs hb)
    (List.finRange (k+1)) st [] _ _ hinit htry hborn
  obtain ⟨result,hr,hv,ha,hfee,hrank⟩ := tryMeteredRun_sound n cap draw real e ctl es
    PurchasedFrame.reply hg' (List.finRange (k+1)) st [] hag
  exact ⟨result,hr,hv,meteredGapBill_le p n k gf z ctl (initial n) result.2 hseed ha hfee,hrank⟩

end
end KVReads.SharedMarks.ChargedPacketReader
