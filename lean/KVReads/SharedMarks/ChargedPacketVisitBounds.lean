module

public import KVReads.SharedMarks.ChargedPacketControl

/-! Paid-list invariants and integer work bounds for the finite packet reader. -/

@[expose] public section

open MeasureTheory

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedReader ChargedBF16Call ChargedDiscovery

private theorem visits_allPaid {L S R : Type*} (n cap : ℕ)
    (draw : L → List ℕ → ℕ → ℕ → ℕ) (ctl : PaidControl L S R)
    (P : L → List ℕ → Prop) (levels : List L) (state : S) (old : List ℕ)
    (hp : (replayVisits (visits n cap draw ctl levels state old)).AllPaid P)
    (v : Visit L S R) (hv : v ∈ visits n cap draw ctl levels state old)
    (r : R) (hr : v.outcome = .inr r) : P v.level v.paid := by
  induction levels generalizing state old with
  | nil => simp [visits] at hv
  | cons l ls ih =>
    simp only [visits] at hp hv
    split at hv
    · simp only [List.mem_singleton] at hv
      subst v
      contradiction
    · rename_i bought hb
      rw [hb] at hp
      obtain ⟨hhead,htail⟩ := hp
      obtain h | h := List.mem_cons.mp hv
      · subst v
        exact hhead
      · split at h
        · simp at h
        · rename_i next hnext
          rw [hnext] at htail
          exact ih next _ htail h

theorem ae_liveVisits_paid_nodup {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H]
    {n d : ℕ} (input : Data H κ n d) (δ : ℚ) (k : ℕ) :
    ∀ᵐ z ∂seedMeasure (input.prepare δ) n k, ∀ v ∈ liveVisits input δ k z,
      ∀ r, v.outcome = .inr r → v.paid.Nodup := by
  let p := input.prepare δ
  let ctl := fun z => control (k := k) p input.value (completeTest p input.weight (assembled p n k z))
  filter_upwards [freshRun_eq_full p k ctl (initial n)] with z hz
  let P := fun (j : Fin (k+1)) paid => paid = (List.range' 0 n).filter (tapeEnvelope p (assembled p n k z) j)
  have hp : (replayVisits (liveVisits input δ k z)).AllPaid P := by
    rw [liveVisits_replay]
    unfold liveTrace
    rw [hz]
    exact full_paid ..
  intro v hv r hr
  have he := visits_allPaid _ _ _ _ P _ _ _ hp v hv r hr
  change v.paid = _ at he
  rw [he]
  exact (List.nodup_range' ..).filter _

end KVReads.SharedMarks.ChargedSeedCall

namespace KVReads.SharedMarks.ChargedPacketReader

open KVReads.Moments.Parity (FiniteBF16)
open ChargedSeedCall ChargedReader ChargedFixedTariffs ChargedPayloadWork ChargedGrid

variable {H V n d : ℕ}

/-- The uniform shape has the reader's actual dimensions and rational inputs. -/
theorem fixedStructure_fin (H V d k : ℕ) (δ : ℚ) (K₀ : ℕ) :
    fixedStructure (Fin H) (Fin V) d k δ K₀ = {shape H V d k δ with maxK := K₀} := by
  simp only [fixedStructure, Fintype.card_fin]

theorem prepare_work_le [NeZero H] (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0 < d) (hδ : 0 < δ) :
    (prepare input δ k).result.2 ≤ setupTariff (fixedStructure (Fin H) (Fin V) d k δ K₀) (n+1) := by
  refine (prepare_spec input δ k hd hδ).2.2.2.trans ?_
  rw [fixedStructure_fin]
  let P := shape H V d k δ
  let Q := {P with maxK := K₀}
  have hb : base P ≤ base Q := by dsimp only [P, Q, base, shape, scoreCap, Nat.size_zero]; omega
  change P.heads * (headerBudget d + 100*(base P)^3) + 40*(base P+addressWidth (n+1))^2 ≤
    P.heads * (headerBudget d + 100*(base Q)^3) + 40*(base Q+addressWidth (n+1))^2
  gcongr

/-- The charged gate and emitted coordinates for one checked head fit the
fixed arithmetic tariffs. The last-level branch and frozen heads can skip work. -/
theorem paidHead_fee_le [NeZero H] (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0 < d) (hδ : 0 < δ) (hK : target (input.prepare δ) k ≤ K₀)
    (h : Fin H) (active final : Bool) (level : ℕ) (paid : List ℕ)
    (hp : paid.length ≤ addressCap (n+1) (target (input.prepare δ) k))
    (test : Fin n → Bool) (value : Option (Fin n) → Fin V → FiniteBF16) :
    let bank := prepare input δ k
    let P := fixedStructure (Fin H) (Fin V) d k δ K₀
    (paidHead (bank.atHead h).2 (shape H V d k δ) bank.result.1.2.1 active final level paid test value).fee ≤
      gateTariff P (n+1) + V*wordTariff P (n+1) := by
  dsimp only
  rw [fixedStructure_fin]
  let P := {shape H V d k δ with maxK := K₀}
  let bank := prepare input δ k
  let K := bank.result.1.2.1
  let u := (bank.atHead h).2
  let r := paidHead u (shape H V d k δ) K active final level paid test value
  have hh : r.hits.Nodup ∧ r.hits.length ≤ paid.length := by
    cases active with
    | false => simp [r, paidHead]
    | true =>
      obtain ⟨_, hn, hl, _⟩ := paidListRun_spec paid (k := 0) (fun _ _ => test) 0 ()
      exact ⟨hn, hl⟩
  have hpool : r.hits.length ≤ n := by
    rw [← List.toFinset_card_of_nodup hh.1]
    simpa using Finset.card_le_univ r.hits.toFinset
  have Ku : K = target (input.prepare δ) k := (prepare_spec input δ k hd hδ).2.1
  obtain ⟨_, _, hα, hβ, _⟩ := shapes input δ k hδ
  have Hcost := (headRun_spec P hd hα hβ (input.query h) input.refKey input.published.lo
    input.published.hi (n+1) K level (Ku.le.trans hK) r.hits hh.1
    (Ku ▸ hh.2.trans hp) (hpool.trans (Nat.le_succ _)) value).2.2
  have hu : u = (paidHeaderRun (input.query h) input.refKey input.published.lo input.published.hi).1.2 :=
    congrArg Prod.snd (prepare_at input δ k h)
  calc
    r.fee = actualHeadCost P u (n+1) K level r.hits value active final r.issued.isSome := paidHead_fee ..
    _ ≤ (storedHead P u (n+1) K level r.hits value).2 := actualHeadCost_le ..
    _ = _ := congrArg Prod.snd (hu ▸ storedHead_eq P (n+1) K level
      (input.query h) input.refKey input.published.lo input.published.hi r.hits value)
    _ ≤ _ := Hcost

theorem coreFrame_payloadFee_le [NeZero H] (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ)
    (hd : 0 < d) (hδ : 0 < δ) (hK : target (input.prepare δ) k ≤ K₀)
    (value : Option (Fin n) → Fin V → FiniteBF16) (test : Fin H → Fin n → Bool)
    (state : State (Fin H) n) (j : Fin (k+1)) (paid : List ℕ)
    (hp : paid.length ≤ addressCap (n+1) (target (input.prepare δ) k)) :
    let P := fixedStructure (Fin H) (Fin V) d k δ K₀
    (coreFrame (prepare input δ k) value test state j paid).1.payloadFee ≤
      H*(gateTariff P (n+1) + V*wordTariff P (n+1)) := by
  dsimp only [coreFrame, Frame.payloadFee]
  rw [Table.sumBy_ofFn]
  simpa using
    Finset.sum_le_sum (s := Finset.univ) fun h _ => paidHead_fee_le input δ k K₀ hd hδ hK h
      (decide (h ∈ state.active)) (decide (j=Fin.last k)) j.val paid hp (test h) value

/-- Loading the dense image and evaluating just the selected heads fits one
dense tariff. The bound also covers an empty set of selected heads. -/
theorem densePackets_work_le (input : Input H V n d) (δ : ℚ) (k K₀ : ℕ) (hd : 0 < d)
    (selected : Fin H → Bool) :
    (∑ h, if selected h then (densePacket input (prepare input δ k) h).work else 0) +
      (n+1)*20*(H+1)*(addressWidth (n+1)+d+V+4)^2 ≤
      denseTariff (fixedStructure (Fin H) (Fin V) d k δ K₀) (n+1) := by
  rw [fixedStructure_fin]
  let P := {shape H V d k δ with maxK := K₀}
  obtain ⟨hn, hall, hlen⟩ := visibleRows_spec n
  have hcost := allDenseWork_le P hd input.query input.refKey input.published.lo input.published.hi
    (directKeys input) input.value (visibleRows n) hn hall
  rw [hlen] at hcost
  refine le_trans ?_ hcost
  unfold allDenseWork
  rw [hlen]
  apply Nat.add_le_add_right
  apply Finset.sum_le_sum
  intro h _
  split
  · rw [densePacket_work]
    have hu := congrArg Prod.fst
      (paidHeaderRun_spec (input.query h) input.refKey input.published.lo input.published.hi).1
    rw [prepare_at]
    exact hu ▸ le_rfl
  · exact Nat.zero_le _

end KVReads.SharedMarks.ChargedPacketReader
