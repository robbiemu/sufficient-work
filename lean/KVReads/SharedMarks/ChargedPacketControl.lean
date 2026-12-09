module

public import KVReads.SharedMarks.ChargedPacketArithmetic
public import KVReads.SharedMarks.ChargedMarkProjection

/-! The live control step uses the charged gate and the word attached to
each charged coordinate, with finite arrays for all heads. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open KVReads.Moments.Parity (FiniteBF16)
open ChargedBF16Call ChargedReader ChargedFixedTariffs ChargedPayloadWork ChargedAccuracy
open ChargedScores ChargedGrid ChargedSeedCall ChargedDiscovery

variable {H V n d k : ℕ} {δ : ℚ}

structure Frame (H V n : ℕ) where
  checked : Finset (Fin H)
  heads : Table (HeadResult n V) H
  newValues : Finset (Fin n)
  markFees : List (Fin n × ℕ)

def Frame.reply (f : Frame H V n) : Reply (Fin H) (Fin V) n :=
  ⟨f.checked,fun h => (f.heads.get h).hits.toFinset, f.newValues,fun h => (f.heads.get h).issued.map Packet.word⟩

def Frame.payloadFee (f : Frame H V n) : ℕ := f.heads.sumBy HeadResult.fee
def Frame.markFee (f : Frame H V n) : ℕ := (f.markFees.map Prod.snd).sum

def coreFrame (bank : Installed (shape H V d k δ)) (value : Option (Fin n) → Fin V → FiniteBF16)
    (test : Fin H → Fin n → Bool) (state : State (Fin H) n) (j : Fin (k+1)) (paid : List ℕ) :
    Frame H V n × Option (State (Fin H) n) :=
  let rows := Table.ofFn H fun h => paidHead (bank.atHead h).2 (shape H V d k δ) bank.result.1.2.1
    (decide (h∈state.active)) (decide (j=Fin.last k)) j.val paid (test h) value
  let buy := state.active.biUnion (fun h => (rows.get h).hits.toFinset) \ state.cachedValues
  let later := state.active.filter (fun h => (rows.get h).issued.isNone)
  (⟨state.active,rows,buy,[]⟩, if later.Nonempty then some ⟨later,state.cachedValues∪buy⟩ else none)

theorem coreFrame_fee (bank : Installed (shape H V d k δ)) (value : Option (Fin n) → Fin V → FiniteBF16)
    (test : Fin H → Fin n → Bool) (state : State (Fin H) n) (j : Fin (k+1)) (paid : List ℕ) :
    let f := (coreFrame bank value test state j paid).1
    f.payloadFee = ∑ h, actualHeadCost (shape H V d k δ) (bank.atHead h).2 (n+1) bank.result.1.2.1 j.val
      (f.heads.get h).hits value (decide (h∈state.active)) (decide (j=Fin.last k)) (f.heads.get h).issued.isSome := by
  simp only [coreFrame,Frame.payloadFee,Table.sumBy_ofFn,Table.get_ofFn]
  exact Finset.sum_congr rfl fun h _ => paidHead_fee ..

theorem coreFrame_spec [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (test : Fin H → Fin n → Bool) (state : State (Fin H) n) (j : Fin (k+1)) (paid : List ℕ) :
    let step := coreFrame (prepare input δ k) input.value test state j paid
    (step.1.reply,step.2) = ChargedReader.control (input.prepare δ) input.value (fun _ => test) state j paid := by
  let p := input.prepare δ
  let bank := prepare input δ k
  let head := fun h => paidHead (bank.atHead h).2 (shape H V d k δ) bank.result.1.2.1 (decide (h∈state.active))
    (decide (j=Fin.last k)) j.val paid (test h) input.value
  let hits := fun h => paidHits (fun _ => test) j paid h
  have hx (h) : (head h).hits.toFinset = if h∈state.active then hits h else ∅ :=
    (paidHead_choices input δ k hd hδ h state.active j paid test).1
  have hw (h) : (head h).issued.map Packet.word =
      if h∈state.active ∧ accepts p j h (hits h) then some (sparseWords (height p n k j h) (hits h) input.value)
      else none := (paidHead_choices input δ k hd hδ h state.active j paid test).2
  have hbuy : state.active.biUnion (fun h => (head h).hits.toFinset)=state.active.biUnion hits := by
    ext i
    simp only [Finset.mem_biUnion]
    constructor <;> rintro ⟨h,ha,hi⟩
    · exact ⟨h,ha,by simpa [hx h,ha] using hi⟩
    · exact ⟨h,ha,by simpa [hx h,ha] using hi⟩
  have hkeep : state.active.filter (fun h => (head h).issued.isNone) =
      state.active.filter (fun h => accepts p j h (hits h)=false) := by
    ext h
    simp only [Finset.mem_filter]
    refine and_congr_right fun ha => ?_
    have eq := congrArg Option.isNone (hw h)
    by_cases hb : accepts p j h (hits h)=true
    · have hz : (head h).issued.isNone=false := by simpa [ha,hb] using eq
      rw [hz,hb]
      decide
    · have hz : accepts p j h (hits h)=false := Bool.eq_false_of_not_eq_true hb
      simp [hz,show (head h).issued.isNone=true from (by simpa [ha,hz] using eq)]
  simp only [coreFrame,Frame.reply,Table.get_ofFn,ChargedReader.control]
  change ((⟨state.active,fun h => (head h).hits.toFinset,state.active.biUnion (fun h => (head h).hits.toFinset) \ state.cachedValues,
      fun h => (head h).issued.map Packet.word⟩ : Reply (Fin H) (Fin V) n), _) = _
  rw [hbuy,funext hx,funext hw]
  congr 1
  change (if (state.active.filter fun h => (head h).issued.isNone).Nonempty then some _ else none) = _
  rw [hkeep]

abbrev RowService (H n k : ℕ) := OnlineState (Fin H) n k → Fin (k+1) → List (Fin H) → Fin n → Option (RowRecord n k × ℕ)

def gatherMetered (serve : Fin n → Option (RowRecord n k × ℕ)) : List (Fin n) → Option (List (RowRecord n k × ℕ))
  | [] => some []
  | i::is => do
    let r ← serve i
    let rs ← gatherMetered serve is
    return r::rs

theorem gatherMetered_project (serve : Fin n → Option (RowRecord n k × ℕ)) (rows : List (Fin n)) :
    (gatherMetered serve rows).map (List.map Prod.fst) = gatherRows (fun i => (serve i).map Prod.fst) rows := by
  induction rows with
  | nil => rfl
  | cons i is ih =>
    cases hr : serve i with
    | none => simp [gatherMetered,gatherRows,hr]
    | some r =>
      cases ht : gatherMetered serve is <;> (rw [ht] at ih; simp [gatherMetered,gatherRows,hr,ht,←ih])

def onlinePacketWith (bank : Installed (shape H V d k δ))
    (value : Option (Fin n) → Fin V → FiniteBF16) (order : List (Fin H)) (serve : RowService H n k)
    (state : OnlineState (Fin H) n k) (j : Fin (k+1)) (paid : List ℕ) :
    Option (Frame H V n × Option (OnlineState (Fin H) n k)) := do
  let active := order.filter fun h => h∈state.core.active
  let served ← gatherMetered (serve state j active) (paidFinRows n paid)
  let records := served.map Prod.fst
  let mask := fun h i => ((findRow records i).map fun r => answerAt active r.answers h).getD false
  let step := coreFrame bank value mask state.core j paid
  let fees := served.map fun x => (x.1.row,x.2)
  return ({step.1 with markFees := fees},step.2.map fun core => ⟨core,fun i => (findRow records i).map RowRecord.handle⟩)

def onlinePacket (input : Input H V n d) (bank : Installed (shape H V d k δ))
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (fuel : ℕ) :=
  onlinePacketWith bank input.value order (serveRowMetered input (parameters bank) bits fuel)

theorem onlinePacket_project [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (order : List (Fin H)) (bits : Fin (k+1) → Fin n → ℕ → Bool) (fuel : ℕ)
    (state : OnlineState (Fin H) n k) (j : Fin (k+1)) (paid : List ℕ) :
    (onlinePacket input (prepare input δ k) order bits fuel state j paid).map
      (fun x => (x.1.reply,x.2)) =
      onlineControl input (input.prepare δ) order bits fuel state j paid := by
  let bank := prepare input δ k
  let p := input.prepare δ
  let hs := order.filter fun h => h∈state.core.active
  let serve := serveRowMetered input (parameters bank) bits fuel state j hs
  let rows := paidFinRows n paid
  have equiv : (gatherMetered serve rows).map (List.map Prod.fst)=
      gatherRows (serveRow input p bits fuel state j hs) rows := by
    rw [gatherMetered_project]
    apply congrArg (fun f => gatherRows f rows)
    funext i
    exact (serveRowMetered_project ..).trans (by rw [show parameters bank=p from parameters_eq input δ k hd hδ])
  dsimp only [onlinePacket,onlinePacketWith,onlineControl]
  change Option.map _ (Option.bind (gatherMetered serve rows) _) =
    (match gatherRows (serveRow input p bits fuel state j hs) rows with | none => _ | some rs => _)
  rw [←equiv]
  cases hr : gatherMetered serve rows with
  | none => rfl
  | some rs =>
    let ans := fun h i => ((findRow (rs.map Prod.fst) i).map fun r => answerAt hs r.answers h).getD false
    let transport := fun step : Reply (Fin H) (Fin V) n × Option (State (Fin H) n) =>
      some (step.1,step.2.map fun core => (⟨core,fun i => (findRow (rs.map Prod.fst) i).map RowRecord.handle⟩ : OnlineState (Fin H) n k))
    exact congrArg transport (coreFrame_spec input δ k hd hδ ans state.core j paid)

end KVReads.SharedMarks.ChargedPacketReader
