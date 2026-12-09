module

public import KVReads.SharedMarks.ChargedPacketRun
public import KVReads.SharedMarks.ChargedCachedPacket

/-! A call installs its header and reference, services paid row marks, and
returns one table of packed output coordinates with its physical visit log. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBF16Call ChargedReader ChargedFixedTariffs ChargedPayloadWork
open ChargedScores ChargedGrid ChargedSeedCall ChargedDiscovery ChargedBits ChargedPayloadCache

variable {H V n d k : ℕ} {δ : ℚ}

abbrev CallVisit (H V n d k : ℕ) := Visit (Fin (k+1)) (CachedState H n d V k) (PurchasedFrame H V n)
abbrev CallLogs (H V n d k : ℕ) := List (CallVisit H V n d k) × List (GapAttempt (Fin (k+1)))

def fundedPrefix (input : Input H V n d) :
    List (CallVisit H V n d k) → Option (Store n d V × List (Fin n))
  | [] => none
  | v::vs => match v.outcome with
    | .inl _ => some (buyKeys input (paidFinRows n v.bought) v.state.2)
    | .inr _ => fundedPrefix input vs

def packetTrace (short : Bool) (vs : List (CallVisit H V n d k)) :
    Option (Run (Fin (k+1)) (Frame H V n)) :=
  if short then none else some (projectRun PurchasedFrame.frame (replayVisits vs))

def packOutputs (outputs : Table (Option (Packet V) × ℕ) H) : Table (Option (Table (BitVec 32) V)) H :=
  Table.ofFn H fun h => (outputs.get h).1.map fun p => Table.ofFn V p.bits

structure Receipt (H V n d k : ℕ) where
  outputs : Table (Option (Packet V) × ℕ) H
  packed : Table (Option (Table (BitVec 32) V)) H
  packed_eq : packed=packOutputs outputs
  setupWork : ℕ
  short : Bool
  visits : List (CallVisit H V n d k)
  attempts : List (GapAttempt (Fin (k+1)))
  overrunPrefix : Option (Store n d V × List (Fin n))

def Receipt.word (r : Receipt H V n d k) (h : Fin H) : Option (Fin V → ChargedWords.Word) :=
  (r.outputs.get h).1.map Packet.word

def Receipt.bits (r : Receipt H V n d k) (h : Fin H) : Option (Fin V → BitVec 32) :=
  (r.packed.get h).map Table.get

theorem Receipt.bits_word (r : Receipt H V n d k) (h : Fin H) :
    r.bits h=(r.word h).map (fun w c => (w c).bits) := by
  simp only [Receipt.bits,Receipt.word,r.packed_eq,packOutputs,Table.get_ofFn]
  cases (r.outputs.get h).1 with
  | none => rfl
  | some p =>
    simp only [Option.map_some,Option.some.injEq]
    funext c
    exact Table.get_ofFn ..

def Receipt.erased (r : Receipt H V n d k) : Option (Run (Fin (k+1)) (Reply (Fin H) (Fin V) n)) :=
  (packetTrace r.short r.visits).map (projectRun Frame.reply)

def Receipt.paidFrames (r : Receipt H V n d k) : List (PurchasedFrame H V n) :=
  r.visits.filterMap fun v => v.outcome.elim (fun _ => none) some

def Receipt.gapWork (r : Receipt H V n d k) := (r.attempts.map GapAttempt.fee).sum
def Receipt.rankSteps (r : Receipt H V n d k) := (r.attempts.map GapAttempt.rankSteps).sum
def Receipt.markWork (r : Receipt H V n d k) := (r.paidFrames.map fun f => f.frame.markFee).sum
def Receipt.scoreWork (r : Receipt H V n d k) := (r.paidFrames.map PurchasedFrame.scoreWork).sum
def Receipt.headWork (r : Receipt H V n d k) := (r.paidFrames.map fun f => f.frame.payloadFee).sum
def Receipt.denseWork (r : Receipt H V n d k) := r.outputs.sumBy Prod.snd

def Receipt.sparseKeyReads (r : Receipt H V n d k) : List (Fin n) :=
  r.paidFrames.flatMap PurchasedFrame.keyReads ++ r.overrunPrefix.elim [] Prod.snd

def Receipt.sparseValueReads (r : Receipt H V n d k) : List (Fin n) :=
  r.paidFrames.flatMap PurchasedFrame.valueReads

def makeReceipt (input : Input H V n d) (bank : Installed (shape H V d k δ)) (store : Store n d V)
    (short : Bool) (logs : CallLogs H V n d k) : Receipt H V n d k :=
  let acquired := fundedPrefix input logs.1
  let outputs := dispatch (fun _ => denseView input store) (fun raw => densePacket raw bank) (packetTrace short logs.1)
  ⟨outputs,packOutputs outputs,rfl,bank.result.2,short,logs.1,logs.2,acquired⟩

def readPrepared (input : Input H V n d) (bank : Installed (shape H V d k δ)) (store : Store n d V)
    (gf mf : ℕ) (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool) :
    Option (Receipt H V n d k) :=
  let K := bank.result.1.2.1
  if n+1<K then some (makeReceipt input bank store true ([],[])) else
    (tryMeteredRun n bank.result.1.2.2 (meteredDraw n K k gf gb)
      (onlineCachedPacket input bank (List.finRange H) mb mf)
      (List.finRange (k+1)) (OnlineState.initial (Fin H) n k,store) []).map (makeReceipt input bank store false)

def readCall (input : Input H V n d) (δ : ℚ) (k gf mf : ℕ)
    (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool) :
    Option (Receipt H V n d k) :=
  let store := boot input
  let bank := prepare (inputView input store) δ k
  readPrepared input bank store gf mf gb mb

theorem prepare_inputView (input : Input H V n d) (δ : ℚ) (k : ℕ) (store : Store n d V)
    (hs : store.Valid input) : prepare (inputView input store) δ k=prepare input δ k := by
  have hr : (fun j => store.refKey[j])=input.refKey := by
    funext j
    rw [hs.2.2.1]
    exact copyRow_get ..
  exact congrArg (fun ref => install (shape H V d k δ) (n+1) input.query ref input.published.lo input.published.hi) hr

private theorem map_elim {A B C : Type*} (x : Option A) (f : A → B) (z : C) (g : B → C) :
    (x.map f).elim z g = x.elim z (fun y => g (f y)) := by cases x <;> rfl

theorem makeReceipt_issues (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (store : Store n d V)
    (hs : store.Valid input) (short : Bool) (logs : CallLogs H V n d k) (h : Fin H) :
    let bank := prepare input δ k
    let r := makeReceipt input bank store short logs
    let dense := denseOutput input.denseApprox input.value
    r.word h = r.erased.elim (some (dense h)) (fun t => output dense h t) ∧
    (r.outputs.get h).2 =
      if r.erased.elim true (denseFor h) then (densePacket input bank h).work else 0 := by
  let bank := prepare input δ k
  let trace := packetTrace short logs.1
  have hh := dispatch_spec (fun _ => denseView input store) (fun raw => densePacket raw bank) trace h
  rw [denseView_eq input store hs] at hh
  have hw : (fun h => (densePacket input bank h).word)=denseOutput input.denseApprox input.value :=
    funext (densePacket_word input δ k hd)
  simp only [makeReceipt,Receipt.erased,Receipt.word,denseView_eq input store hs]
  change _ = (trace.map (projectRun Frame.reply)).elim _ _ ∧
    _ = if (trace.map (projectRun Frame.reply)).elim true (denseFor h) then _ else _
  dsimp only at hh
  rw [hw, show (densePacket input bank h).word=_ from densePacket_word input δ k hd h] at hh
  simpa only [map_elim] using hh

theorem cached_step_spec [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (mf : ℕ) (st : CachedState H n d V k) (hs : st.2.Valid input)
    (j : Fin (k+1)) (paid : List ℕ) :
    (onlineCachedPacket input (prepare input δ k) (List.finRange H) bits mf st j paid).map
      (fun x => (x.1.frame.reply,x.2.map Prod.fst)) =
      onlineControl input (input.prepare δ) (List.finRange H) bits mf st.1 j paid := by
  have he := congrArg (Option.map (fun y : Frame H V n × Option (OnlineState (Fin H) n k) => (y.1.reply,y.2)))
    (onlineCachedPacket_project input (prepare input δ k) (List.finRange H) (by simp)
      bits mf st hs j paid)
  refine Eq.trans ?_ (onlinePacket_project input δ k hd hδ (List.finRange H) bits mf st.1 j paid)
  simpa only [Option.map_map,Function.comp_def] using he

theorem readCall_trace [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (gf mf : ℕ) (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool) :
    (readCall input δ k gf mf gb mb).map Receipt.erased =
      bitPaidTrace input δ k (List.finRange H) gf mf gb mb := by
  let p := input.prepare δ
  let bank := prepare input δ k
  let store := boot input
  obtain ⟨_,hK,hA,_⟩ := prepare_spec input δ k hd hδ
  have he := tryMeteredRun_project n bank.result.1.2.2 (meteredDraw n bank.result.1.2.1 k gf gb)
    (onlineCachedPacket input bank (List.finRange H) mb mf) (onlineControl input p (List.finRange H) mb mf)
    Prod.fst (fun f => f.frame.reply) (fun st => st.2.Valid input)
    (cached_step_spec input δ k hd hδ mb mf)
    (fun st hs j paid _ _ hc => onlineCachedPacket_valid input bank _ mb mf st hs j paid hc)
    (List.finRange (k+1)) (OnlineState.initial (Fin H) n k,store) [] (boot_valid input)
  let dref := fun (j : Fin (k+1)) (_ : List ℕ) (a m : ℕ) =>
    if hs : a<n+1 then readGap (ChargedLevelArithmetic.survival (n+1) (target p k) k j) (n+1) m (gb j ⟨a,hs⟩) gf else none
  have ed : (fun j xs a m => (meteredDraw n bank.result.1.2.1 k gf gb j xs a m).map Prod.fst)=dref := by
    funext j xs a m
    rw [meteredDraw_projection,show bank.result.1.2.1=target p k from hK]
  rw [ed] at he
  have hp : tryRun n bank.result.1.2.2 dref (onlineControl input p (List.finRange H) mb mf)
      (List.finRange (k+1)) (OnlineState.initial (Fin H) n k) [] = bitRun p n k gf gb
      (onlineControl input p (List.finRange H) mb mf) (OnlineState.initial (Fin H) n k) := by
    rw [show bank.result.1.2.2=addressCap (n+1) (target p k) from hA]
    rfl
  rw [hp] at he
  dsimp only [readCall]
  rw [prepare_inputView input δ k (boot input) (boot_valid input)]
  dsimp only [readPrepared,bitPaidTrace]
  by_cases small : n+1<target p k
  · simp only [show n+1 < (prepare input δ k).result.1.2.1 from hK ▸ small,
      show n+1<target (input.prepare δ) k from small,ite_true,Option.map_some]
    rfl
  · have hnk : ¬ n+1<(prepare input δ k).result.1.2.1 := hK ▸ small
    simp only [hnk,show ¬n+1<target (input.prepare δ) k from small,ite_false,Option.map_map]
    have proj := congrArg (Option.map (fun x : Run (Fin (k+1)) (Reply (Fin H) (Fin V) n) × ℕ => some x.1)) he
    simpa only [Option.map_map,Function.comp_def,Receipt.erased,makeReceipt,packetTrace,Bool.false_eq_true,
      ite_false,Option.map_some,projectRun_comp] using proj

theorem readCall_word [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (gf mf : ℕ) (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool)
    (h : Fin H) :
    (readCall input δ k gf mf gb mb).bind (fun r => r.word h) =
      bitOutput input δ k (List.finRange H) gf mf gb mb h := by
  let out := readCall input δ k gf mf gb mb
  let dense := denseOutput input.denseApprox input.value
  have all (r : Receipt H V n d k) (hr : out=some r) :
      r.word h = r.erased.elim (some (dense h)) (fun t => output dense h t) := by
    dsimp only [out,readCall] at hr
    rw [prepare_inputView input δ k (boot input) (boot_valid input)] at hr
    dsimp only [readPrepared] at hr
    split at hr
    · cases hr
      exact (makeReceipt_issues input δ k hd (boot input) (boot_valid input) true ([],[]) h).1
    · obtain ⟨logs,_,rfl⟩ := Option.map_eq_some_iff.mp hr
      exact (makeReceipt_issues input δ k hd (boot input) (boot_valid input) false logs h).1
  unfold bitOutput
  rw [← readCall_trace input δ k hd hδ]
  cases eq : readCall input δ k gf mf gb mb with
  | none => rfl
  | some r =>
    have hw := all r eq
    cases et : r.erased <;> simpa [et,Option.elim] using hw

theorem readCall_bits [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (gf mf : ℕ) (gb : Fin (k+1) → Fin (n+1) → ℕ → Bool) (mb : Fin (k+1) → Fin n → ℕ → Bool)
    (h : Fin H) :
    (readCall input δ k gf mf gb mb).bind (fun r => r.bits h) =
      (bitOutput input δ k (List.finRange H) gf mf gb mb h).map (fun w c => (w c).bits) := by
  rw [←readCall_word input δ k hd hδ]
  cases readCall input δ k gf mf gb mb with
  | none => rfl
  | some r => exact r.bits_word h

end KVReads.SharedMarks.ChargedPacketReader
