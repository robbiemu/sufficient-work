module

public import KVReads.SharedMarks.ChargedPacketScans
public import KVReads.SharedMarks.ChargedCachedPacket
public import KVReads.SharedMarks.ChargedVisitChain

/-! Reachable frame stores contain one entry per funded address. The preceding
row records are exactly the table used to resume mark handles. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedReader ChargedValueReads ChargedSeedCall ChargedPacketReader ChargedBits ChargedFixedTariffs

theorem lookup_none_iff {α X : Type*} [DecidableEq α] (xs : Bank α X) (a : α) :
    lookup xs a = none ↔ a ∉ xs.map Prod.fst := by
  induction xs with
  | nil => simp [lookup]
  | cons p xs ih =>
    rcases p with ⟨q,x⟩
    by_cases he : a=q <;> simp [lookup,he,ih]

theorem fill_addrs {α X : Type*} [DecidableEq α] (source : α → X) (qs : List α) (xs : Bank α X)
    (hn : (xs.map Prod.fst).Nodup) :
    ((fill source qs xs).1.map Prod.fst).Nodup ∧
      ∀ i ∈ ((fill source qs xs).1.map Prod.fst), i ∈ qs ∨ i ∈ xs.map Prod.fst := by
  induction qs generalizing xs with
  | nil => simpa [fill]
  | cons q qs ih =>
    cases he : lookup xs q with
    | some x =>
      obtain ⟨hh,hm⟩ := ih xs hn
      simp only [fill,he]
      exact ⟨hh,fun i hi => (hm i hi).imp_left (List.mem_cons_of_mem _)⟩
    | none =>
      obtain ⟨hh,hm⟩ := ih ((q,source q)::xs) (List.nodup_cons.mpr ⟨(lookup_none_iff xs q).mp he,hn⟩)
      simp only [fill,he]
      refine ⟨hh,?_⟩
      intro i hi
      rcases hm i hi with ha|ha
      · exact .inl (List.mem_cons_of_mem _ ha)
      · rcases List.mem_cons.mp ha with rfl|h
        · exact .inl List.mem_cons_self
        · exact .inr h

theorem collect_length {α β : Type*} (f : α → Option β) (qs : List α) {rs} (h : collect f qs = some rs) :
    rs.length = qs.length := by
  induction qs generalizing rs with
  | nil => simp [collect] at h; subst rs; rfl
  | cons q qs ih =>
    cases hq : f q with
    | none => simp [collect,hq] at h
    | some p =>
      cases ht : collect f qs with
      | none => simp [collect,hq,ht] at h
      | some tail =>
        simp [collect,hq,ht] at h
        subst rs
        simp [ih ht]

def Addresses {n : ℕ} {X : Type*} (old : List ℕ) (xs : Bank (Fin n) X) : Prop :=
  (xs.map Prod.fst).Nodup ∧ ∀ i ∈ xs.map Prod.fst, i.val ∈ old

theorem addresses_length {n : ℕ} {X : Type*} {old : List ℕ} {xs : Bank (Fin n) X} (h : Addresses old xs) :
    xs.length ≤ old.length := by
  have hs : (xs.map Prod.fst).toFinset ⊆ retained n old := fun i hi =>
    (mem_retained old i).mpr (h.2 i (List.mem_toFinset.mp hi))
  simpa only [List.toFinset_card_of_nodup h.1,List.length_map] using
    (Finset.card_le_card hs).trans (retained_card_le n old)

theorem addresses_fill {n : ℕ} {X : Type*} {old bought : List ℕ} {xs : Bank (Fin n) X} (h : Addresses old xs)
    (source : Fin n → X) (qs : List (Fin n)) (hq : ∀ i ∈ qs, i.val ∈ old.merge bought (·≤·)) :
    Addresses (old.merge bought (·≤·)) (fill source qs xs).1 := by
  obtain ⟨hn,hm⟩ := fill_addrs source qs xs h.1
  exact ⟨hn,fun i hi => (hm i hi).elim (hq i) (fun p => List.mem_merge.mpr (.inl (h.2 i p)))⟩

structure ScanShape {H V n d k : ℕ} (s : CachedState H n d V k) (old : List ℕ) : Prop where
  keys : Addresses old s.2.keys
  values : Addresses old s.2.values
  handles : ∃ rs : List (RowRecord n k), rs.length ≤ old.length ∧
    s.1.handles = fun i => (findRow rs i).map RowRecord.handle

theorem initialScanShape {H V n d : ℕ} (input : Input H V n d) (k : ℕ) :
    ScanShape (cachedInitial input k) [] :=
  ⟨⟨List.nodup_nil,by simp [cachedInitial,boot]⟩,⟨List.nodup_nil,by simp [cachedInitial,boot]⟩,⟨[],by simp,rfl⟩⟩

theorem prepareBand_addresses {H V n d k : ℕ} (input : Input H V n d) (p : Parameters (Fin H))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (s : CachedState H n d V k)
    (old bought : List ℕ) (hs : ScanShape s old) (j : Fin (k+1)) {b}
    (h : prepareBand input p order bits R s.1 s.2 j (old.merge bought (·≤·)) = some b) :
    let paid := old.merge bought (·≤·)
    Addresses paid b.store.keys ∧ Addresses paid b.store.values ∧
      b.records.length ≤ paid.length ∧ b.heads.length ≤ order.length := by
  let paid := old.merge bought (·≤·)
  let rows := paidFinRows n paid
  let heads := order.filter (·∈s.1.core.active)
  let keys := buyKeys input rows s.2
  let serve := serveRowMetered (inputView input keys.1) p bits R s.1 j heads
  have hr (i : Fin n) (h : i ∈ rows) : i.val ∈ paid := (mem_retained _ _).mp ((mem_paidFinRows ..).mp h)
  dsimp only [prepareBand] at h
  change Option.bind (collect serve rows) _ = _ at h
  cases hc : collect serve rows with
  | none => rw [hc] at h; contradiction
  | some rs =>
    rw [hc] at h
    cases h
    refine ⟨addresses_fill hs.keys _ rows hr,addresses_fill hs.values _ _ (fun i hi => hr i
      (List.mem_filter.mp hi).1),?_,List.length_filter_le ..⟩
    change (rs.map Prod.fst).length ≤ paid.length
    rw [List.length_map,collect_length serve rows hc]
    exact List.length_filterMap_le ..

theorem shape_next {H V n d k : ℕ} {δ : ℚ} (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (s : CachedState H n d V k) (old bought : List ℕ) (hs : ScanShape s old) (j : Fin (k+1))
    {f next} (h : onlineCachedPacket input bank order bits R s j (old.merge bought (·≤·)) = some (f,some next)) :
    ScanShape next (old.merge bought (·≤·)) := by
  obtain ⟨b,hb,_,_,_,hn,_⟩ := onlineCachedPacket_origin _ _ _ _ _ _ _ _ h
  obtain ⟨hk,hv,hlen,_⟩ := prepareBand_addresses input (parameters bank) order bits R s old bought hs j hb
  obtain ⟨x,_,hx⟩ := Option.map_eq_some_iff.mp hn.symm
  rw [← hx]
  exact ⟨hk,hv,⟨b.records,hlen,rfl⟩⟩

theorem followed_scanShape {H V n d k : ℕ} {δ : ℚ} (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    {s old vs} (hist : Followed (onlineCachedPacket input bank order bits R) s old vs) (hs : ScanShape s old) :
    ∀ v ∈ vs, ScanShape v.state v.old := by
  induction hist with
  | done => simp
  | overrun | halt => simpa using hs
  | more l s old ranks bought reply next tail step rest ih =>
    intro v hm
    rcases List.mem_cons.mp hm with rfl|hm
    · exact hs
    · exact ih (shape_next input bank order bits R s old bought hs l step) v hm

end KVReads.SharedMarks.ChargedPayloadCache

