module

public import KVReads.SharedMarks.ChargedLiveTariffs

/-! Executable finite-index packets. Each stored coordinate is a word and
its integer-work counter returned by a single evaluation. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open KVReads.Moments.Parity (FiniteBF16)
open ChargedBF16Call ChargedReader ChargedFixedTariffs ChargedPayloadWork ChargedAccuracy
open ChargedScores ChargedGrid ChargedSeedCall

variable {H V n d k m : ℕ} {δ : ℚ} {α : Type*}

abbrev Input (H V n d : ℕ) := Data (Fin H) (Fin V) n d

abbrev shape (H V d k : ℕ) (δ : ℚ) : Structure :=
  ⟨d,H,V,k+1,0,NatRatio.ofRat accuracyRadius,NatRatio.ofRat (δ/(H*(k+1:ℕ)))⟩

def prepare (input : Input H V n d) (δ : ℚ) (k : ℕ) : Installed (shape H V d k δ) :=
  install _ (n+1) input.query input.refKey input.published.lo input.published.hi

def parameters (bank : Installed (shape H V d k δ)) : Parameters (Fin H) :=
  ⟨δ,bank.result.1.1.value,fun h => (bank.atHead h).1.lower,fun h => (bank.atHead h).2.upper⟩

theorem shapes [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hδ : 0<δ) :
    let P := shape H V d k δ
    P.α.value=accuracyRadius ∧ P.β.value=budget (input.prepare δ) k ∧ 0<P.α.den ∧ 0<P.β.den ∧ 0<P.β.num := by
  let B : ℚ := δ/(H*(k+1:ℕ))
  have hh : 0<H := NeZero.pos H
  have hb : 0<B := by dsimp [B]; positivity
  have he := NatRatio.ofRat_value B hb.le
  have hn : 0<(NatRatio.ofRat B).num := by
    by_contra! h
    have hz : (NatRatio.ofRat B).num=0 := by omega
    rw [NatRatio.value,hz,Nat.cast_zero,zero_div] at he
    linarith
  refine ⟨NatRatio.ofRat_value _ (by norm_num [accuracyRadius]),?_,Rat.den_pos _,Rat.den_pos _,hn⟩
  simpa only [budget,Data.prepare,Fintype.card_fin,B,shape] using he

theorem prepare_spec [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ) :
    let bank := prepare input δ k
    let p := input.prepare δ
    bank.result.1.1.value=p.ratio ∧ bank.result.1.2.1=target p k ∧
      bank.result.1.2.2=addressCap (n+1) (target p k) ∧
      bank.result.2≤setupTariff (shape H V d k δ) (n+1) := by
  let P := shape H V d k δ
  let p := input.prepare δ
  obtain ⟨_,hb,_,hbd,hbn⟩ := shapes input δ k hδ
  obtain ⟨hR,hK,hA,hcost⟩ := setupRun_spec P (n+1) (NeZero.pos H) hd hbd hbn
    input.query input.refKey input.published.lo input.published.hi
  let bank := prepare input δ k
  change bank.result.1.1.value=p.ratio at hR
  change bank.result.1.2.1=⌈8*(1+(accuracyRadius^2)⁻¹)*p.ratio/P.β.value⌉₊ at hK
  rw [show P.β.value=budget p k from hb] at hK
  change bank.result.1.2.1=target p k at hK
  exact ⟨hR,hK,hA.trans (congrArg (addressCap (n+1)) hK),hcost⟩

theorem prepare_at (input : Input H V n d) (δ : ℚ) (k : ℕ) (h : Fin H) :
    (prepare input δ k).atHead h=(paidHeaderRun (input.query h) input.refKey input.published.lo input.published.hi).1 :=
  install_atHead ..

theorem parameters_eq [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ) :
    parameters (prepare input δ k)=input.prepare δ := by
  let bank := prepare input δ k
  let p := input.prepare δ
  have he (h : Fin H) : ((bank.atHead h).1.lower,(bank.atHead h).2.upper)=input.weightBracket h := by
    rw [show bank.atHead h=_ from prepare_at input δ k h]
    exact (paidHeaderRun_spec (input.query h) input.refKey input.published.lo input.published.hi).1
  have hl : (fun h => (bank.atHead h).1.lower)=p.lower := funext fun h => congrArg Prod.fst (he h)
  have hu : (fun h => (bank.atHead h).2.upper)=p.upper := funext fun h => congrArg Prod.snd (he h)
  change Parameters.mk δ bank.result.1.1.value (fun h : Fin H => (bank.atHead h).1.lower) (fun h : Fin H => (bank.atHead h).2.upper) = p
  rw [show bank.result.1.1.value=p.ratio from (prepare_spec input δ k hd hδ).1, hl,hu]
  rfl

/-- A finite table constructed once. The projections index the materialized
array, with no typeclass choice of head or coordinate order. -/
structure Table (α : Type*) (m : ℕ) where
  cells : Array α
  count : cells.size=m

def Table.ofFn (m : ℕ) (f : Fin m → α) : Table α m := ⟨Array.ofFn f,by simp⟩
def Table.get (t : Table α m) (j : Fin m) : α := t.cells[j.val]'(t.count.symm ▸ j.isLt)

@[simp] theorem Table.get_ofFn (m : ℕ) (f : Fin m → α) (j : Fin m) : (Table.ofFn m f).get j=f j := by
  simp [Table.ofFn,Table.get]

def Table.sumBy (t : Table α m) (f : α → ℕ) : ℕ := (t.cells.toList.map f).sum

theorem Table.sumBy_ofFn (m : ℕ) (a : Fin m → α) (f : α → ℕ) :
    (Table.ofFn m a).sumBy f=∑ j, f (a j) := by
  simp [Table.ofFn,Table.sumBy,List.map_ofFn,List.sum_ofFn,Function.comp_def]

abbrev Packet (V : ℕ) := Table (ChargedWords.Word × ℕ) V

def Packet.word (p : Packet V) (j : Fin V) : ChargedWords.Word := (p.get j).1
def Packet.bits (p : Packet V) (j : Fin V) : BitVec 32 := (p.word j).bits
def Packet.work (p : Packet V) : ℕ := p.sumBy Prod.snd

structure HeadResult (n V : ℕ) where
  hits : List (Fin n)
  issued : Option (Packet V)
  gateWork : ℕ

def HeadResult.fee (r : HeadResult n V) : ℕ := r.gateWork + r.issued.elim 0 Packet.work

/-- No gate arithmetic is performed at the final level, and value coordinates
are evaluated only if this head issues. Frozen heads do not inspect answers. -/
def paidHead (upper : ChargedExp.Interval) (P : Structure) (K : ℕ) (hActive final : Bool)
    (level : ℕ) (paid : List ℕ) (test : Fin n → Bool) (value : Option (Fin n) → Fin P.coordinates → FiniteBF16) :
    HeadResult n P.coordinates :=
  if hActive then
    let hits := (paidListRun n paid test).1
    let gate := if final then (true,0) else storedGate P upper (n+1) K level hits.length
    let packet := if gate.1 then some (Table.ofFn P.coordinates (storedCoordinate P upper (n+1) K level hits value)) else none
    ⟨hits,packet,gate.2⟩
  else ⟨[],none,0⟩

theorem paidHead_fee (upper : ChargedExp.Interval) (P : Structure) (K : ℕ) (active final : Bool)
    (level : ℕ) (paid : List ℕ) (test : Fin n → Bool) (value : Option (Fin n) → Fin P.coordinates → FiniteBF16) :
    let r := paidHead upper P K active final level paid test value
    r.fee=actualHeadCost P upper (n+1) K level r.hits value active final r.issued.isSome := by
  cases active with
  | false => simp [paidHead,actualHeadCost,HeadResult.fee]
  | true =>
    cases final with
    | true => simp [paidHead,actualHeadCost,HeadResult.fee,Packet.work,Table.sumBy_ofFn]
    | false =>
      by_cases g : (storedGate P upper (n+1) K level (paidListRun n paid test).1.length).1=true
      · simp [paidHead,actualHeadCost,HeadResult.fee,Packet.work,Table.sumBy_ofFn,g]
      · simp [paidHead,actualHeadCost,HeadResult.fee,g]

def directKeys (input : Input H V n d) (i : Option (Fin n)) := i.elim input.refKey input.poolKey

def densePacket (input : Input H V n d) (bank : Installed (shape H V d k δ)) (h : Fin H) : Packet V :=
  Table.ofFn V (densePass (input.query h) input.refKey (directKeys input) (bank.atHead h).1.lower input.value (visibleRows n))

theorem densePacket_work (input : Input H V n d) (bank : Installed (shape H V d k δ)) (h : Fin H) :
    (densePacket input bank h).work = ∑ j, (densePass (input.query h) input.refKey (directKeys input)
      (bank.atHead h).1.lower input.value (visibleRows n) j).2 := Table.sumBy_ofFn ..

theorem densePacket_word (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (h : Fin H) :
    (densePacket input (prepare input δ k) h).word = denseOutput input.denseApprox input.value h := by
  let a := (input.weightBracket h).1
  have he : ((prepare input δ k).atHead h).1.lower=a := by
    rw [prepare_at]
    exact congrArg Prod.fst (paidHeaderRun_spec (input.query h) input.refKey input.published.lo input.published.hi).1
  obtain ⟨hn,hall,_⟩ := visibleRows_spec n
  have hw : (fun i => rowWeight (input.query h) (directKeys input i) input.refKey a)=extendWeights (input.denseApprox h) := by
    funext i
    cases i with
    | none => exact rowWeight_reference ..
    | some i => rfl
  funext j
  simp only [densePacket,Packet.word,Table.get_ofFn,he]
  refine (densePass_spec hd (input.query h) input.refKey input.published.lo input.published.hi (directKeys input)
    input.value (visibleRows n) hn hall j).1.trans ?_
  change ChargedWords.denseWords (fun i => rowWeight (input.query h) (directKeys input i) input.refKey a) input.value j=_
  rw [hw]; rfl


/-- Both numerical decisions for an addressed, duplicate-free list, at the
particular installed upper endpoint and threshold used by this call. -/
theorem installed_ops [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (h : Fin H) (j : Fin (k+1)) (xs : List (Fin n)) (hn : xs.Nodup) :
    let bank := prepare input δ k
    let P := shape H V d k δ
    let K := bank.result.1.2.1
    let u := (bank.atHead h).2
    let p := input.prepare δ
    (storedGate P u (n+1) K j.val xs.length).1 =
      earnedRat accuracyRadius (budget p k) (height p n k j h) (p.upper h) (n+1) xs.toFinset ∧
    Packet.word (Table.ofFn V (storedCoordinate P u (n+1) K j.val xs input.value)) =
      sparseWords (height p n k j h) xs.toFinset input.value := by
  let P := shape H V d k δ
  let p := input.prepare δ
  let K := target p k
  let u := highInterval (input.query h) input.refKey input.published.lo input.published.hi
  have hK := (prepare_spec input δ k hd hδ).2.1
  have hu : ((prepare input δ k).atHead h).2=u := (congrArg Prod.snd (prepare_at input δ k h)).trans (paid_high ..)
  have hcard : xs.toFinset.card≤n+1 := (Finset.card_le_univ _).trans (by simp)
  obtain ⟨hα,hβ,hda,hdb,_⟩ := shapes input δ k hδ
  have hg := (headerGateRun_spec hd (input.query h) input.refKey input.published.lo input.published.hi
    P.α P.β hda hdb (n+1) K P.levels j.val xs.toFinset hcard).1
  rw [List.toFinset_card_of_nodup hn] at hg
  dsimp only
  rw [hu, hK]
  refine ⟨hg.trans ?_,?_⟩
  · rw [show P.α.value=_ from hα,show P.β.value=_ from hβ]
    rfl
  · funext c
    rw [Packet.word,Table.get_ofFn]
    exact (sparseHeaderRun_spec hd (input.query h) input.refKey input.published.lo input.published.hi
      (n+1) K P.levels j.val xs hn input.value c).1

theorem paidHead_choices [NeZero H] (input : Input H V n d) (δ : ℚ) (k : ℕ) (hd : 0<d) (hδ : 0<δ)
    (h : Fin H) (active : Finset (Fin H)) (j : Fin (k+1)) (paid : List ℕ)
    (test : Fin H → Fin n → Bool) :
    let bank := prepare input δ k
    let p := input.prepare δ
    let r := paidHead (bank.atHead h).2 (shape H V d k δ) bank.result.1.2.1 (decide (h∈active))
      (decide (j=Fin.last k)) j.val paid (test h) input.value
    let hits := paidHits (fun _ => test) j paid h
    r.hits.toFinset = (if h∈active then hits else ∅) ∧
      r.issued.map Packet.word = if h∈active ∧ accepts p j h hits then some (sparseWords (height p n k j h) hits input.value) else none := by
  let bank := prepare input δ k
  let P := shape H V d k δ
  let p := input.prepare δ
  let K := bank.result.1.2.1
  let U := (bank.atHead h).2
  let xs := (paidListRun n paid (test h)).1
  let targetHits := paidHits (fun _ => test) j paid h
  have hx : xs.toFinset=targetHits := (paidListRun_spec paid (fun _ => test) j h).1
  have hn : xs.Nodup := (paidListRun_spec paid (fun _ => test) j h).2.1
  obtain ⟨hg,hw⟩ := installed_ops input δ k hd hδ h j xs hn
  have g : (storedGate P U (n+1) K j.val xs.length).1=earnedRat accuracyRadius (budget p k)
      (height p n k j h) (p.upper h) (n+1) targetHits := by simpa only [hx] using hg
  rw [hx] at hw
  by_cases ha : h∈active
  · have dec : (if decide (j=Fin.last k) then (true,0) else storedGate P U (n+1) K j.val xs.length).1 =
        accepts p j h targetHits := by
      by_cases hf : j=Fin.last k <;> simp [hf,accepts,g]
    change (paidHead U P K (decide (h∈active)) (decide (j=Fin.last k)) j.val paid (test h) input.value).hits.toFinset = _ ∧ _
    simp only [paidHead,ha,decide_true,↓reduceIte,true_and]
    refine ⟨hx,?_⟩
    change (if (if decide (j=Fin.last k) then (true,0) else storedGate P U (n+1) K j.val xs.length).1
      then some (Table.ofFn V (storedCoordinate P U (n+1) K j.val xs input.value)) else none).map Packet.word = _
    rw [dec]
    change _ = if accepts p j h targetHits then some (sparseWords (height p n k j h) targetHits input.value) else none
    by_cases a : accepts p j h targetHits=true
    · simp only [a,↓reduceIte,Option.map_some]; exact congrArg some hw
    · simp only [a,Bool.false_eq_true,↓reduceIte,Option.map_none]
  · simp [paidHead,ha]

end KVReads.SharedMarks.ChargedPacketReader
