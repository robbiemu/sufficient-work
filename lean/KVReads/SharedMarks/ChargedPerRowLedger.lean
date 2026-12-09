module

public import KVReads.SharedMarks.ChargedCachedPacket
public import KVReads.SharedMarks.ChargedVisitChain

/-! A local mark fee is taken from the same addressed service result as the
retained prefix and the answers used by the online controller. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedPayloadCache ChargedSeedCall ChargedReader ChargedBF16Call ChargedFixedTariffs ChargedDiscovery ChargedBits

variable {H V n d k : ℕ} {δ : ℚ}

def atRow (i : Fin n) : List (Fin n × ℕ) → ℕ
  | [] => 0
  | (j,f)::rest => (if i=j then f else 0) + atRow i rest

private theorem collect_addressed (f : Fin n → Option (RowRecord n k × ℕ))
    (haddr : ∀ i rec fee, f i = some (rec,fee) → rec.row=i) (qs : List (Fin n)) (hn : qs.Nodup)
    {out} (hout : collect f qs = some out) :
    let rows := out.map Prod.fst
    let fees := out.map fun e => (e.1.row,e.2)
    (∀ i ∈ qs, ∃ rec fee, f i = some (rec,fee) ∧ findRow rows i=some rec ∧ atRow i fees=fee) ∧
      ∀ i ∉ qs, findRow rows i=none ∧ atRow i fees=0 := by
  induction qs generalizing out with
  | nil =>
    simp only [collect,Option.some.injEq] at hout
    subst out
    simp [findRow,atRow]
  | cons q qs ih =>
    obtain ⟨hq,hn⟩ := List.nodup_cons.mp hn
    cases hs : f q with
    | none => simp [collect,hs] at hout
    | some val =>
      rcases val with ⟨rec,fee⟩
      have ha := haddr q rec fee hs
      cases ht : collect f qs with
      | none => simp [collect,hs,ht] at hout
      | some rest =>
        obtain ⟨hi,ho⟩ := ih hn ht
        simp [collect,hs,ht] at hout
        subst out
        constructor
        · intro i hm
          rcases List.mem_cons.mp hm with he|hin
          · subst i
            exact ⟨rec,fee,hs,by simp [findRow,ha],by simp [atRow,ha,(ho q hq).2]⟩
          · have hne : i ≠ q := by rintro rfl; contradiction
            obtain ⟨r,c,hs',hr',hc'⟩ := hi i hin
            exact ⟨r,c,hs',by simpa [findRow,ha,hne] using hr',by simpa [atRow,ha,hne] using hc'⟩
        · intro i hno
          have hne : i≠q := fun he => hno (he ▸ List.mem_cons_self)
          obtain ⟨hr,hc⟩ := ho i (fun hi => hno (List.mem_cons_of_mem q hi))
          exact ⟨by simpa [findRow,ha,hne] using hr,by simpa [atRow,ha,hne] using hc⟩

private theorem serve_row (input : Input H V n d) (p : Parameters (Fin H))
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (s : OnlineState (Fin H) n k)
    (j : Fin (k+1)) (heads : List (Fin H)) (i : Fin n) {rec fee}
    (hr : serveRowMetered input p bits R s j heads i=some (rec,fee)) :
    rec.row=i ∧ askPaidRowMetered input p j i heads ((s.handles i).getD (RowHandle.install j)) bits R =
      some (rec.answers,rec.handle,fee) := by
  rw [serveRowMetered,Option.map_eq_some_iff] at hr
  obtain ⟨⟨xs,h,bill⟩,hs,he⟩ := hr
  injection he with hrec hfee
  subst rec
  subst fee
  exact ⟨rfl,hs⟩

theorem paidFinRows_nodup {paid : List ℕ} (h : paid.Nodup) (n : ℕ) : (paidFinRows n paid).Nodup := by
  unfold paidFinRows
  apply List.Nodup.filterMap _ h
  intro a b c ha hb
  split at ha <;> simp_all
  obtain ⟨_,hb⟩ := hb
  exact congrArg Fin.val (ha.trans hb.symm)

/-- The next state receives exactly the handle used to compute this billed row.
Missing rows carry no next handle and incur zero local mark work. -/
theorem cachedRow_step (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (s : CachedState H n d V k) (hv : s.2.Valid input) (j : Fin (k+1)) (paid : List ℕ)
    (hn : paid.Nodup) {f next} (step : onlineCachedPacket input bank order bits R s j paid = some (f,next))
    (i : Fin n) :
    (i ∈ retained n paid → ∃ xs h,
      askPaidRowMetered input (parameters bank) j i (order.filter (· ∈ f.frame.reply.checked))
        ((s.1.handles i).getD (RowHandle.install j)) bits R = some (xs,h,atRow i f.frame.markFees) ∧
        ∀ t ∈ next, t.1.handles i = some h) ∧
    (i ∉ retained n paid → atRow i f.frame.markFees = 0 ∧ ∀ t ∈ next, t.1.handles i = none) := by
  obtain ⟨b,hb,hframe,_,_,hnxt,_⟩ := onlineCachedPacket_origin input bank order bits R s j paid step
  let heads := order.filter (· ∈ s.1.core.active)
  let rows := paidFinRows n paid
  let serve := serveRowMetered input (parameters bank) bits R s.1 j heads
  have raw := hb
  rw [prepareBand_eq _ _ _ _ _ _ _ hv] at raw
  change (Option.bind (collect serve rows) _) = _ at raw
  cases hout : collect serve rows with
  | none => rw [hout] at raw; contradiction
  | some out =>
    rw [hout] at raw
    have he := Option.some.inj raw
    have hrec : b.records = out.map Prod.fst := congrArg Band.records he.symm
    have hfee : b.markFees = out.map (fun e => (e.1.row,e.2)) := congrArg Band.markFees he.symm
    have hframefee : f.frame.markFees = b.markFees := congrArg Frame.markFees hframe
    have hheads : f.frame.reply.checked = s.1.core.active := congrArg Frame.checked hframe
    have hh (t) (ht : t ∈ next) : t.1.handles i = (findRow (out.map Prod.fst) i).map RowRecord.handle := by
      have hsome : next = some t := ht
      rw [hnxt,Option.map_eq_some_iff] at hsome
      obtain ⟨_,_,rfl⟩ := hsome
      simp only [Band.carry,hrec]
    obtain ⟨yes,no⟩ := collect_addressed serve (fun a rec fee h =>
      (serve_row input (parameters bank) bits R s.1 j heads a h).1) rows (paidFinRows_nodup hn n) hout
    rw [hframefee,hfee,hheads]
    constructor
    · intro hi
      obtain ⟨rec,fee,hs,hr,hc⟩ := yes i ((mem_paidFinRows ..).2 hi)
      exact ⟨rec.answers,rec.handle, hc ▸ (serve_row input (parameters bank) bits R s.1 j heads i hs).2,
        fun t ht => (hh t ht).trans (by rw [hr]; rfl)⟩
    · intro hi
      obtain ⟨hr,hc⟩ := no i (fun ha => hi ((mem_paidFinRows ..).1 ha))
      exact ⟨hc,fun t ht => (hh t ht).trans (by rw [hr]; rfl)⟩

end KVReads.SharedMarks.ChargedPacketReader

