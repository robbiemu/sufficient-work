module

public import KVReads.SharedMarks.ChargedFundedBand
public import KVReads.SharedMarks.ChargedPacketLocality

/-! A packet visit uses physically held BF16 words for all score, gate and
output operations. Its purchase log and each row's mark fee are retained. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedPayloadCache ChargedSeedCall ChargedReader ChargedFixedTariffs
open ChargedBF16Call

variable {H V n d k : ℕ} {δ : ℚ}

structure PurchasedFrame (H V n : ℕ) where
  frame : Frame H V n
  keyReads : List (Fin n)
  valueReads : List (Fin n)
  scoreWork : ℕ

abbrev CachedState (H n d V k : ℕ) := OnlineState (Fin H) n k × Store n d V

def cachedInitial (input : Input H V n d) (k : ℕ) : CachedState H n d V k :=
  (OnlineState.initial (Fin H) n k,boot input)

private def cachedSketch (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (fuel : ℕ)
    (state : CachedState H n d V k) (j : Fin (k+1)) (paid : List ℕ) :
    Option (PurchasedFrame H V n × Option (CachedState H n d V k)) := do
  let b ← prepareBand input (parameters bank) order bits fuel state.1 state.2 j paid
  let (frame,next) := coreFrame bank (valueView b.store) b.mask state.1.core j paid
  return (⟨{frame with markFees := b.markFees},b.keyMisses,b.valueMisses,0⟩,
    next.map fun s => (b.carry s,b.store))

def onlineCachedPacket (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (fuel : ℕ)
    (state : CachedState H n d V k) (j : Fin (k+1)) (paid : List ℕ) :
    Option (PurchasedFrame H V n × Option (CachedState H n d V k)) := do
  let result ← fundedBand input (parameters bank) order bits fuel state.1 state.2 j paid
  let b := result.1
  let (frame,next) := coreFrame bank (valueView b.store) b.mask state.1.core j paid
  return (⟨{frame with markFees := b.markFees},b.keyMisses,b.valueMisses,result.2⟩,
    next.map fun s => (b.carry s,b.store))

private theorem onlineCachedPacket_drop (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (st : CachedState H n d V k) (j : Fin (k+1)) (paid : List ℕ) :
    (onlineCachedPacket input bank order bits R st j paid).map (fun a => (a.1.frame,a.2.map Prod.fst)) =
      (cachedSketch input bank order bits R st j paid).map (fun a => (a.1.frame,a.2.map Prod.fst)) := by
  dsimp only [onlineCachedPacket,cachedSketch]
  rw [← fundedBand_project]
  cases fundedBand input (parameters bank) order bits R st.1 st.2 j paid <;> rfl

theorem onlineCachedPacket_origin (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (st : CachedState H n d V k) (j : Fin (k+1)) (paid : List ℕ)
    {f next} (step : onlineCachedPacket input bank order bits R st j paid = some (f,next)) :
    ∃ b, prepareBand input (parameters bank) order bits R st.1 st.2 j paid = some b ∧
      let frame := coreFrame bank (valueView b.store) b.mask st.1.core j paid
      f.frame = {frame.1 with markFees := b.markFees} ∧ f.keyReads = b.keyMisses ∧
      f.valueReads = b.valueMisses ∧ next = frame.2.map (fun s => (b.carry s,b.store)) ∧
      f.scoreWork ≤ (paidFinRows n paid).length * ((order.filter (· ∈ st.1.core.active)).length * (33*d*(d.size+525)^2)) := by
  cases hb : fundedBand input (parameters bank) order bits R st.1 st.2 j paid with
  | none => simp [onlineCachedPacket,hb] at step
  | some result =>
    rcases result with ⟨b,score⟩
    have he := (fundedBand_project input (parameters bank) order bits R st.1 st.2 j paid).symm
    rw [hb] at he
    have hbnd := fundedBand_score input (parameters bank) order bits R st.1 st.2 j paid hb
    simp [onlineCachedPacket,hb] at step
    obtain ⟨rfl,rfl⟩ := step
    exact ⟨b,he,rfl,rfl,rfl,rfl,hbnd⟩

theorem collect_gather (f : Fin n → Option (RowRecord n k × ℕ)) (rows : List (Fin n)) :
    collect f rows = gatherMetered f rows := by
  induction rows with
  | nil => rfl
  | cons i is ih => simp [collect,gatherMetered,ih]

private theorem prepareBand_data (input : Input H V n d) (p : Parameters (Fin H))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (st : OnlineState (Fin H) n k) (old : Store n d V) (ho : old.Valid input) (j : Fin (k+1)) (paid : List ℕ) :
    (prepareBand input p order bits R st old j paid).map (fun b => (b.heads,b.records,b.markFees)) =
      (gatherMetered (serveRowMetered input p bits R st j (order.filter (· ∈ st.core.active)))
        (paidFinRows n paid)).map (fun rs => (order.filter (· ∈ st.core.active),
          rs.map Prod.fst,rs.map fun e => (e.1.row,e.2))) := by
  rw [prepareBand_eq _ _ _ _ _ _ _ ho]
  dsimp only
  rw [collect_gather]
  cases gatherMetered _ _ <;> rfl

theorem onlineCachedPacket_project (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (hall : ∀ a, a∈order) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (st : CachedState H n d V k) (hs : st.2.Valid input) (j : Fin (k+1)) (paid : List ℕ) :
    (onlineCachedPacket input bank order bits R st j paid).map (fun a => (a.1.frame, a.2.map Prod.fst)) =
      onlinePacket input bank order bits R st.1 j paid := by
  let p := parameters bank
  let heads := order.filter fun h => h∈st.1.core.active
  let rows := paidFinRows n paid
  have hdata := prepareBand_data input p order bits R st.1 st.2 hs j paid
  rw [onlineCachedPacket_drop]
  dsimp only [cachedSketch,onlinePacket,onlinePacketWith]
  cases hb : prepareBand input p order bits R st.1 st.2 j paid with
  | none =>
    have hnone : gatherMetered (serveRowMetered input p bits R st.1 j heads) rows = none := by
      rw [hb] at hdata
      cases hg : gatherMetered (serveRowMetered input p bits R st.1 j heads) rows with
      | none => rfl
      | some rs => rw [hg] at hdata; contradiction
    rw [hnone]
    rfl
  | some b =>
    obtain ⟨_,hheads,_,h0,hp,_⟩ := prepareBand_spec input p order bits R st.1 st.2 hs j paid b hb
    have localValues := coreFrame_congr_value bank (valueView b.store) input.value b.mask st.1.core j paid h0
      (fun h ha i hi => by
        have hr : i ∈ paidHits (fun _ => b.mask) j paid h := by
          rw [← (paidListRun_spec paid (fun _ => b.mask) j h).1]
          exact List.mem_toFinset.mpr hi
        have hit := Finset.mem_filter.mp hr
        exact hp h (hheads ▸ List.mem_filter.mpr ⟨hall h,decide_eq_true ha⟩) i hit.1 hit.2)
    rw [hb] at hdata
    cases hg : gatherMetered (serveRowMetered input p bits R st.1 j heads) rows with
    | none => rw [hg] at hdata; contradiction
    | some rs =>
      rw [hg] at hdata
      obtain ⟨hh,hrest⟩ := Prod.mk.inj (Option.some.inj hdata)
      obtain ⟨hr,hf⟩ := Prod.mk.inj hrest
      dsimp only [bind,Option.bind,pure,Option.map]
      rw [localValues]
      simp only [Band.mask,Band.carry,hh,hr,hf]
      have drop {A B C : Type} (next : Option A) (fn : A → B) (extra : C) :
          (next.map (fun x => (fn x,extra))).map Prod.fst = next.map fn := by
        cases next <;> rfl
      exact congrArg (fun z => some (_,z)) (drop
        (coreFrame bank input.value (answers heads (rs.map Prod.fst)) st.1.core j paid).2
        (fun core => (⟨core,fun i => (findRow (rs.map Prod.fst) i).map RowRecord.handle⟩ :
          OnlineState (Fin H) n k)) b.store)

theorem onlineCachedPacket_valid (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (st : CachedState H n d V k) (hs : st.2.Valid input) (j : Fin (k+1)) (paid : List ℕ)
    {f next} (step : onlineCachedPacket input bank order bits R st j paid = some (f,some next)) :
    next.2.Valid input := by
  obtain ⟨b,hb,_,_,_,hn,_⟩ := onlineCachedPacket_origin input bank order bits R st j paid step
  obtain ⟨s,_,hn'⟩ := Option.map_eq_some_iff.mp hn.symm
  rw [← hn']
  exact (prepareBand_spec input (parameters bank) order bits R st.1 st.2 hs j paid b hb).1

end KVReads.SharedMarks.ChargedPacketReader

