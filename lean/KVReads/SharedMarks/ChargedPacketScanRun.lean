module

public import KVReads.SharedMarks.ChargedPacketScanFee

/-! Replay the address operations on precisely the paid frames returned by
the funded machine. The predecessor record table is threaded between levels. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedPacketReader ChargedFixedTariffs ChargedReader ChargedSeedCall ChargedBits

variable {H V n d k : ℕ} {δ : ℚ}

def scanBits (W : ℕ) (charge : ℕ × ℕ) : ℕ := charge.1*W^2 + charge.2*W

def prefixScans (input : Input H V n d) (s : CachedState H n d V k) (bought : List ℕ) : ℕ × ℕ :=
  let proc := fillScan (fun i => copyRow (input.poolKey i)) (paidFinRows n bought) s.2.keys
  (proc.2,16*d*proc.1.2.length)

def chargedScans (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    List (RowRecord n k) → VisitLog H V n d k → Option ℕ
  | _, [] => some 0
  | prev,v::vs =>
    let W := workWidth H V n d
    match v.outcome with
    | .inl _ => some (scanBits W (prefixScans input v.state v.bought))
    | .inr _ => do
      let b ← prepareBand input (parameters bank) order bits R v.state.1 v.state.2 v.level v.paid
      let rest ← chargedScans input bank order bits R b.records vs
      return scanBits W (bandScans input v.state prev b v.paid) + rest

def HandlePath (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    List (RowRecord n k) → VisitLog H V n d k → Prop
  | _, [] => True
  | prev,v::vs =>
    (v.state.1.handles = fun i => (findRow prev i).map RowRecord.handle) ∧
    match v.outcome with
    | .inl _ => True
    | .inr _ => ∃ b, prepareBand input (parameters bank) order bits R v.state.1 v.state.2 v.level v.paid = some b ∧
        HandlePath input bank order bits R b.records vs

private theorem price_le (H A W : ℕ) (charge : ℕ × ℕ)
    (ha : charge.1 ≤ 16*(H+1)^2*(A+2)^2)
    (hb : charge.2 ≤ 48*(H+1)^2*(A+2)^2*W) :
    scanBits W charge ≤ 96*(H+1)^2*(A+2)^2*W^2 := by
  have h := Nat.add_le_add (Nat.mul_le_mul_right (W^2) ha) (Nat.mul_le_mul_right W hb)
  refine h.trans ?_
  calc
    _ = 64*((H+1)^2*(A+2)^2*W^2) := by ring
    _ ≤ 96*((H+1)^2*(A+2)^2*W^2) := Nat.mul_le_mul_right _ (by decide)
    _ = _ := by ring

private theorem complete_price (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (ho : order.Nodup) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (s : CachedState H n d V k) (old ranks bought : List ℕ) (j : Fin (k+1))
    (f : PurchasedFrame H V n) (prev : List (RowRecord n k)) (hprev : prev.length ≤ old.length)
    (hs : ScanShape s old) (b : Band (Fin H) n d V k)
    (hb : prepareBand input (parameters bank) order bits R s.1 s.2 j (old.merge bought (·≤·)) = some b) :
    let v : Visit (Fin (k+1)) (CachedState H n d V k) (PurchasedFrame H V n) := ⟨j,s,old,ranks,bought,.inr f⟩
    scanBits (workWidth H V n d) (bandScans input s prev b v.paid) ≤ visitAdmin H v * workWidth H V n d ^ 2 := by
  let paid := old.merge bought (·≤·)
  let A := max old.length (max paid.length (ranks.length - 1))
  have ha : old.length ≤ A := Nat.le_max_left ..
  have hp : paid.length ≤ A := (Nat.le_max_left ..).trans (Nat.le_max_right ..)
  have hh : order.length ≤ H := by
    simpa [List.toFinset_card_of_nodup ho] using Finset.card_le_univ order.toFinset
  obtain ⟨hk,hv,hr,hlen⟩ := prepareBand_addresses input (parameters bank) order bits R s old bought hs j hb
  obtain ⟨first,second⟩ := bandScans_bounds input s prev b paid A hp (hr.trans hp) (hlen.trans hh)
    (hprev.trans ha) ((addresses_length hs.keys).trans ha) ((addresses_length hs.values).trans ha)
    ((addresses_length hk).trans hp) ((addresses_length hv).trans hp)
  exact price_le H A _ _ first second

private theorem overrun_price (input : Input H V n d) (s : CachedState H n d V k)
    (old ranks bought : List ℕ) (j : Fin (k+1)) (trigger : ℕ) (hs : ScanShape s old) :
    let v : Visit (Fin (k+1)) (CachedState H n d V k) (PurchasedFrame H V n) := ⟨j,s,old,ranks,bought,.inl trigger⟩
    scanBits (workWidth H V n d) (prefixScans input s bought) ≤ visitAdmin H v * workWidth H V n d ^ 2 := by
  let paid := old.merge bought (·≤·)
  let A := max old.length (max paid.length (ranks.length-1))
  let W := workWidth H V n d
  let qs := paidFinRows n bought
  let src := fun i => copyRow (input.poolKey i)
  let proc := fillScan src qs s.2.keys
  have ha : old.length ≤ A := Nat.le_max_left ..
  have hpaid : paid.length ≤ A := (Nat.le_max_left ..).trans (Nat.le_max_right ..)
  have hq : qs.length ≤ A := (paidFinRows_length_le ..).trans (le_trans (by simp [paid]) hpaid)
  have hk := (addresses_length hs.keys).trans ha
  obtain ⟨hval,hcost⟩ := fillScan_spec src qs s.2.keys
  have hm : proc.1.2.length ≤ A := by
    change (fillScan _ _ _).1.2.length ≤ A
    rw [hval]
    exact (fill_misses_le ..).trans hq
  have hw : d ≤ W := by dsimp [W,workWidth]; omega
  apply price_le H A W
  · change proc.2 ≤ _
    refine (hcost.trans (Nat.mul_le_mul hq (Nat.succ_le_succ (Nat.add_le_add hk hq)))).trans ?_
    nlinarith only [Nat.zero_le A,Nat.zero_le H,Nat.zero_le (H*A),Nat.zero_le (H^2*A),Nat.zero_le (H*A^2),
      Nat.zero_le (H^2*A^2),Nat.zero_le (H^2),Nat.zero_le (A^2)]
  · change 16*d*proc.1.2.length ≤ _
    calc
      _ ≤ 16*W*A := Nat.mul_le_mul (Nat.mul_le_mul_left 16 hw) hm
      _ = (16*A)*W := by ring
      _ ≤ _ := Nat.mul_le_mul_right W (by
        nlinarith only [Nat.zero_le A,Nat.zero_le H,Nat.zero_le (H*A),Nat.zero_le (H^2*A),Nat.zero_le (H*A^2),
          Nat.zero_le (H^2*A^2),Nat.zero_le (H^2),Nat.zero_le (A^2)])

theorem followed_chargedScans (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (ho : order.Nodup) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    {s old vs} (hist : Followed (onlineCachedPacket input bank order bits R) s old vs) (hs : ScanShape s old)
    (prev : List (RowRecord n k)) (hlen : prev.length ≤ old.length)
    (hp : s.1.handles = fun i => (findRow prev i).map RowRecord.handle) :
    HandlePath input bank order bits R prev vs ∧ ∃ fee, chargedScans input bank order bits R prev vs = some fee ∧
      fee ≤ (vs.map (visitAdmin H)).sum * workWidth H V n d ^ 2 := by
  induction hist generalizing prev with
  | done => exact ⟨trivial,0,rfl,Nat.zero_le _⟩
  | overrun j s old ranks bought trigger =>
    refine ⟨⟨hp,trivial⟩,_,rfl,?_⟩
    simpa only [List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,Nat.add_zero] using
      overrun_price input s old ranks bought j trigger hs
  | halt j s old ranks bought f step =>
    obtain ⟨b,hb,_,_,_,_,_⟩ := onlineCachedPacket_origin _ _ _ _ _ _ _ _ step
    have work := complete_price input bank order ho bits R s old ranks bought j f prev hlen hs b hb
    refine ⟨⟨hp,b,hb,trivial⟩,scanBits (workWidth H V n d) (bandScans input s prev b (old.merge bought (·≤·))),?_,?_⟩
    · simp [chargedScans,Visit.paid,hb]
    · simpa [Visit.paid] using work
  | more j s old ranks bought f next tail step hist ih =>
    obtain ⟨b,hb,_,_,_,hn,_⟩ := onlineCachedPacket_origin _ _ _ _ _ _ _ _ step
    have work := complete_price input bank order ho bits R s old ranks bought j f prev hlen hs b hb
    obtain ⟨_,_,hlen',_⟩ := prepareBand_addresses input (parameters bank) order bits R s old bought hs j hb
    have hp' : next.1.handles = fun i => (findRow b.records i).map RowRecord.handle := by
      obtain ⟨core,_,he⟩ := Option.map_eq_some_iff.mp hn.symm
      rw [← he]
      rfl
    obtain ⟨hpath,fee,ht,hcost⟩ := ih (shape_next input bank order bits R s old bought hs j step) b.records hlen' hp'
    refine ⟨⟨hp,b,hb,hpath⟩,scanBits (workWidth H V n d) (bandScans input s prev b (old.merge bought (·≤·))) + fee,?_,?_⟩
    · simp [chargedScans,Visit.paid,hb,ht]
    · simpa only [Visit.paid,List.map_cons,List.sum_cons,Nat.add_mul] using Nat.add_le_add work hcost

theorem metered_cacheScans_le_bookWork (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (ho : order.Nodup) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (hist : VisitLog H V n d k) (attempts : AttemptLog k)
    (follow : Followed (onlineCachedPacket input bank order bits R) (cachedInitial input k) [] hist) :
    HandlePath input bank order bits R [] hist ∧ ∃ fee, chargedScans input bank order bits R [] hist = some fee ∧
      fee + 4*(attempts.map GapAttempt.rankSteps).sum*workWidth H V n d^2 ≤ bookWork hist attempts := by
  obtain ⟨hpath,fee,hf,hb⟩ := followed_chargedScans input bank order ho bits R follow (initialScanShape input k)
    [] (by simp) rfl
  refine ⟨hpath,fee,hf,?_⟩
  rw [bookWork,Nat.add_mul]
  exact Nat.add_le_add_right hb _

example : fillScan (fun a : ℕ => 10*a) [3,3,1,3] [] = (([(1,10),(3,30)],[3,1]),8) := by decide

end KVReads.SharedMarks.ChargedPayloadCache

