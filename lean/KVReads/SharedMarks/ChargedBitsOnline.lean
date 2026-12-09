module

public import KVReads.SharedMarks.ChargedBitsMachine
public import KVReads.SharedMarks.ChargedMarkWork
public import KVReads.SharedMarks.ChargedPayloadWork

/-! Online partial controls may carry birth handles and growing prefixes. Their
state is erased only in the specification of a successful paid step. -/

@[expose] public section

open MeasureTheory

namespace KVReads.SharedMarks.ChargedBits

open ChargedDiscovery

variable {Level State Extra Reply : Type*}

abbrev PartialControl (Level Extra Reply : Type*) :=
  Extra → Level → List ℕ → Option (Reply × Option Extra)

/-- One actually completed paid step returns the specification's reply and
stop, and its continuing state satisfies the supplied predicate. -/
def StepAgreement (erase : Extra → State) (ctl : PaidControl Level State Reply)
    (online : PartialControl Level Extra Reply) (st : Extra) (l : Level) (paid : List ℕ)
    (after : Extra → Prop) : Prop :=
  ∃ reply next, online st l paid = some (reply,next) ∧
    ctl (erase st) l paid = (reply,next.map erase) ∧ ∀ s ∈ next, after s

/-- Only reached, fully funded steps demand an online answer. A bit retry,
a dense trigger, and an earned stop do not inspect subsequent controls. -/
def ControlsAgree (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → Option ℕ)
    (erase : Extra → State) (ctl : PaidControl Level State Reply)
    (online : PartialControl Level Extra Reply) : List Level → Extra → List ℕ → Prop
  | [], _, _ => True
  | l::ls, st, old =>
    match tryBand old (draw l old) (cap-old.length) 0 (n-old.length) 0 with
    | none | some (.dense ..,_) => True
    | some (.complete bought,_) =>
      let paid := old.merge bought (· ≤ ·)
      StepAgreement erase ctl online st l paid (fun s => ControlsAgree n cap draw erase ctl online ls s paid)

theorem tryRun_erase (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → Option ℕ)
    (erase : Extra → State) (ctl : PaidControl Level State Reply)
    (online : PartialControl Level Extra Reply) (levels : List Level) (st : Extra) (old : List ℕ)
    (h : ControlsAgree n cap draw erase ctl online levels st old) :
    tryRun n cap draw online levels st old =
      tryRun n cap draw (fun s l rows => some (ctl s l rows)) levels (erase st) old := by
  induction levels generalizing st old with
  | nil => rfl
  | cons l ls ih =>
    cases he : tryBand old (draw l old) (cap-old.length) 0 (n-old.length) 0 with
    | none => simp [tryRun,he]
    | some v =>
      rcases v with ⟨out,used⟩
      cases out with
      | dense bought trigger => simp [tryRun,he]
      | complete bought =>
        simp only [ControlsAgree,he] at h
        obtain ⟨reply,next,hon,hctl,hlater⟩ := h
        cases next with
        | none => simp [tryRun,he,hon,hctl]
        | some s =>
          have ht := ih s _ (hlater s rfl)
          simp [tryRun,he,hon,hctl,ht]

/-- A local invariant proves the path condition without assuming agreement of
whole transcripts or any future decisions. -/
theorem controlsAgree_of_invariant (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → Option ℕ)
    (erase : Extra → State) (ctl : PaidControl Level State Reply)
    (online : PartialControl Level Extra Reply) (levels : List Level) (st : Extra) (old : List ℕ)
    (inv : Extra → List ℕ → Prop) (hinv : inv st old)
    (step : ∀ l ∈ levels, ∀ st old bought used, inv st old →
      tryBand old (draw l old) (cap-old.length) 0 (n-old.length) 0 = some (.complete bought,used) →
      StepAgreement erase ctl online st l (old.merge bought (· ≤ ·))
        (fun s => inv s (old.merge bought (· ≤ ·)))) :
    ControlsAgree n cap draw erase ctl online levels st old := by
  induction levels generalizing st old with
  | nil => trivial
  | cons l ls ih =>
    rw [ControlsAgree]
    cases he : tryBand old (draw l old) (cap-old.length) 0 (n-old.length) 0 with
    | none => trivial
    | some v =>
      rcases v with ⟨out,used⟩
      cases out with
      | dense bought trigger => trivial
      | complete bought =>
        obtain ⟨reply,next,ho,hc,hnext⟩ := step l List.mem_cons_self st old bought used hinv he
        exact ⟨reply,next,ho,hc,fun s hs => ih _ _ (hnext s hs)
          (fun l hl => step l (List.mem_cons_of_mem _ hl))⟩

end KVReads.SharedMarks.ChargedBits

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBits ChargedReader ChargedDiscovery ChargedGrid ChargedLevelArithmetic ChargedRefinement
open ChargedBF16Call ChargedScores

/-- The path condition for a bit-limited execution is calculated by the same
partial gap calls as the executable reader. -/
def BitControlsAgree {H State Extra Reply : Type*} [Fintype H] (p : Parameters H) (n k fuel : ℕ)
    (bits : Fin (k+1) → Fin (n+1) → ℕ → Bool) (erase : Extra → State)
    (ctl : PaidControl (Fin (k+1)) State Reply) (online : PartialControl (Fin (k+1)) Extra Reply)
    (st : Extra) : Prop :=
  ControlsAgree n (addressCap (n+1) (target p k))
    (fun j _ serial m => if hs : serial < n+1 then
      readGap (survival (n+1) (target p k) k j) (n+1) m (bits j ⟨serial,hs⟩) fuel else none)
    erase ctl online (List.finRange (k+1)) st []

/-- Whenever the reached paid controls agree under cache erasure, the entire
online execution reads the same addresses and stops with the same reply and
request count as the funded reference. -/
theorem ae_bitRun_erase {H State Extra Reply : Type*} [Fintype H] (p : Parameters H) (n k : ℕ)
    (erase : Extra → State) : ∀ᵐ z ∂seedMeasure p n k, ∃ F, ∀ f ≥ F,
      ∀ (ctl : PaidControl (Fin (k+1)) State Reply) (online : PartialControl (Fin (k+1)) Extra Reply) (s : Extra),
        BitControlsAgree p n k f (seedGapBits p n k z) erase ctl online s →
        bitRun p n k f (seedGapBits p n k z) online s = some (freshRun p k z ctl (erase s)) := by
  filter_upwards [ae_bitRun_eq (State := State) (Reply := Reply) p n k] with z hz
  obtain ⟨F,hF⟩ := hz
  refine ⟨F,fun f hf ctl online s h => ?_⟩
  exact (tryRun_erase _ _ _ _ _ _ _ _ _ h).trans (hF f hf ctl (erase s))

/-- One row's only retained random handle contains its original birth-level
identity and the already consumed local prefix. -/
structure RowHandle (k : ℕ) where
  birth : Fin (k+1)
  cache : PrefixCache

def RowHandle.install {k : ℕ} (j : Fin (k+1)) : RowHandle k := ⟨j,PrefixCache.empty⟩

variable {H κ : Type*} [Fintype H] {n d k : ℕ}

/-- Only tests of active heads at retained paid addresses affect the
controller's replies, value requests, stops and next state. -/
theorem control_eq_on_paid [DecidableEq H] (p : Parameters H)
    (v : Option (Fin n) → κ → KVReads.Moments.Parity.FiniteBF16)
    (a b : Fin (k+1) → H → Fin n → Bool) (st : State H n) (j : Fin (k+1)) (rows : List ℕ)
    (hab : ∀ h ∈ st.active, ∀ i ∈ retained n rows, a j h i = b j h i) :
    control p v a st j rows = control p v b st j rows := by
  classical
  have hh (h : H) (ha : h ∈ st.active) : paidHits a j rows h = paidHits b j rows h := by
    apply Finset.filter_congr
    exact fun i hi => congrArg (· = true) (hab h ha i hi) |>.to_iff
  have hneed : st.active.biUnion (paidHits a j rows) = st.active.biUnion (paidHits b j rows) :=
    Finset.biUnion_congr rfl hh
  have hactive : st.active.filter (fun h => accepts p j h (paidHits a j rows h) = false) =
      st.active.filter (fun h => accepts p j h (paidHits b j rows h) = false) :=
    Finset.filter_congr (fun h hm => by rw [hh h hm])
  have hshown : (fun h => if h ∈ st.active then paidHits a j rows h else ∅) =
      (fun h => if h ∈ st.active then paidHits b j rows h else ∅) := by
    funext h
    by_cases hm : h ∈ st.active
    · simp [hm,hh h hm]
    · simp [hm]
  have hi : (fun h => if h ∈ st.active ∧ accepts p j h (paidHits a j rows h) = true then
      some (ChargedAccuracy.sparseWords (height p n k j h) (paidHits a j rows h) v) else none) =
      (fun h => if h ∈ st.active ∧ accepts p j h (paidHits b j rows h) = true then
      some (ChargedAccuracy.sparseWords (height p n k j h) (paidHits b j rows h) v) else none) := by
    funext h
    by_cases hm : h ∈ st.active
    · simp [hm,hh h hm]
    · simp [hm]
  simp only [ChargedReader.control,hneed,hactive,hshown,hi]

/-- The paid row's head/score table is materialized once per visit. Its
second component charges one shifted-dot evaluation for each table entry. -/
def paidScores {H : Type*} {d : ℕ} (query : H → Key d) (row ref : Key d) :
    List H → List (H × ChargedExp.Dyadic) × ℕ
  | [] => ([],0)
  | h::hs =>
    let (score,fee) := ChargedPayloadWork.dotRun (query h) row ref
    let (scores,rest) := paidScores query row ref hs
    ((h,score)::scores,fee+rest)

theorem paidScores_spec {H : Type*} {d : ℕ} (query : H → Key d) (row ref : Key d) (heads : List H) :
    (paidScores query row ref heads).1 = heads.map (fun h => (h,shiftedDot (query h) row ref)) ∧
    (paidScores query row ref heads).2 ≤ heads.length * (33*d*(d.size+525)^2) := by
  induction heads with
  | nil => simp [paidScores]
  | cons h hs ih =>
    obtain ⟨hval,hcost⟩ := ChargedPayloadWork.dotRun_spec (query h) row ref
    refine ⟨by simp [paidScores,hval,ih.1],?_⟩
    exact (Nat.add_le_add hcost ih.2).trans_eq (by simp only [List.length_cons]; ring)

theorem cachedChecks_map {Q T X : Type*} (f : Q → T) (stage : T → ℕ → ℤ → Option X)
    (bits : ℕ → Bool) (R : ℕ) (qs : List Q) (c : PrefixCache) :
    cachedChecks stage bits R (qs.map f) c = cachedChecks (fun q => stage (f q)) bits R qs c := by
  induction qs generalizing c with
  | nil => rfl
  | cons q qs ih =>
    simp only [List.map_cons,cachedChecks]
    cases h : cachedRefine (stage (f q)) bits (R+1-c.width) c with
    | none => rfl
    | some res => simp [ih]

/-- Ask the active heads about an already purchased row, resuming from
the same birth-word prefix and carrying the new prefix into the next level. -/
def askPaidRow (input : Data H κ n d) (p : Parameters H) (j : Fin (k+1)) (i : Fin n)
    (heads : List H) (h : RowHandle k) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    Option (List Bool × RowHandle k) :=
  let scores := (paidScores input.query (input.poolKey i) input.refKey heads).1
  let stages := fun (entry : H × ChargedExp.Dyadic) b code =>
    (ChargedMarkWork.meteredMark d (fixedCap d) k entry.2 h.birth j (p.upper entry.1) b code).1
  (cachedChecks stages (bits h.birth i) R scores h.cache).map fun (answers,c) => (answers,⟨h.birth,c⟩)

theorem askPaidRow_eq_checks (input : Data H κ n d) (p : Parameters H) (j : Fin (k+1)) (i : Fin n)
    (heads : List H) (h : RowHandle k) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ)
    (hB : ∀ x, 0 < p.upper x) : askPaidRow input p j i heads h bits R =
      (cachedChecks (fun x => markStage (input.numerator x i) d (fixedCap d) (n+1) (target p k) k
        h.birth j (p.upper x)) (bits h.birth i) R heads h.cache).map
          (fun (answers,c) => (answers,⟨h.birth,c⟩)) := by
  rw [askPaidRow,(paidScores_spec input.query (input.poolKey i) input.refKey heads).1,cachedChecks_map]
  have hs : (fun (x : H) b code => (ChargedMarkWork.meteredMark d (fixedCap d) k
      (input.numerator x i) h.birth j (p.upper x) b code).1) =
      (fun x => markStage (input.numerator x i) d (fixedCap d) (n+1) (target p k) k h.birth j (p.upper x)) := by
    funext x b code
    exact ChargedMarkWork.meteredMark_value _ _ _ _ _ _ _ _ _ _ _ (hB _)
  exact congrArg (fun s => (cachedChecks s (bits h.birth i) R heads h.cache).map
    (fun (a,c) => (a,RowHandle.mk h.birth c))) hs

noncomputable def seedLocalBits (p : Parameters H) (k : ℕ) (z : Seeds p n k) :
    Fin (k+1) → Fin n → ℕ → Bool := fun j i => uniformBit (localWord p k z j i)

/-- The same precision witness works for every head list and every prior
matching cache. The answered row retains its original birth handle. -/
theorem ae_askPaidRow (input : Data H κ n d) (p : Parameters H) (k : ℕ) (hd : 0 < d)
    (hB : ∀ h, 1 ≤ p.upper h) : ∀ᵐ z ∂seedMeasure p n k, ∀ i birth, z.1 ∈ entered p k birth i →
      ∃ R, ∀ (h : RowHandle k), h.birth = birth → h.cache.width ≤ R →
        h.cache.code = prefixWord h.cache.width (localWord p k z birth i) →
        ∀ j heads, ∃ c, askPaidRow input p j i heads h (seedLocalBits p k z) R =
          some (heads.map (fun x => completeTest p input.weight (assembled p n k z) j x i),⟨birth,c⟩) ∧
          h.cache.width ≤ c.width ∧ c.width ≤ R ∧ c.code = prefixWord c.width (localWord p k z birth i) := by
  filter_upwards [ae_installed_resolves input p k hd hB] with z hz i birth hborn
  obtain ⟨R,hR⟩ := hz i birth
  refine ⟨R,?_⟩
  rintro ⟨b,⟨w,code⟩⟩ rfl hw hcode j heads
  change code = prefixWord w (localWord p k z b i) at hcode
  subst code
  let stream := localWord p k z b i
  let stage := fun head => markStage (input.numerator head i) d (fixedCap d) (n+1)
    (target p k) k b j (p.upper head)
  let answer := fun h => completeTest p input.weight (assembled p n k z) j h i
  obtain ⟨c,hc,hlo,hhi,hval,_⟩ := cachedChecks_spec stage answer stream R (fun h => hR h j)
    (fun h r x hr => installed_stage_exact input p k z b j i h hd (hB _) hborn r x hr)
    heads w hw
  exact ⟨c,by rw [askPaidRow_eq_checks _ _ _ _ _ _ _ _ (fun x => zero_lt_one.trans_le (hB x))]
              change (cachedChecks stage (uniformBit stream) R heads ⟨w,prefixWord w stream⟩).map _ = _
              rw [hc]
              rfl,
    hlo,hhi,hval⟩

end KVReads.SharedMarks.ChargedSeedCall
