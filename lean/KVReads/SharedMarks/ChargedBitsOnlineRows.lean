module

public import KVReads.SharedMarks.ChargedBitsOnline

/-! The concrete online paid controller keeps a birth handle and a bit prefix
per retained row. It enumerates its paid addresses and active heads directly. -/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBits ChargedReader ChargedDiscovery ChargedGrid ChargedLevelArithmetic ChargedRefinement
open ChargedBF16Call ChargedScores ChargedGapLaw

structure OnlineState (H : Type*) (n k : ℕ) where
  core : State H n
  handles : Fin n → Option (RowHandle k)

def OnlineState.initial (H : Type*) [Fintype H] (n k : ℕ) : OnlineState H n k :=
  ⟨ChargedReader.initial n,fun _ => none⟩

@[simp] theorem mem_paidFinRows {n : ℕ} (i : Fin n) (rows : List ℕ) :
    i ∈ paidFinRows n rows ↔ i ∈ retained n rows := List.mem_toFinset.symm

def answerAt {H : Type*} [DecidableEq H] : List H → List Bool → H → Bool
  | a::as, v::vs, h => if h=a then v else answerAt as vs h
  | _, _, _ => false

private theorem answerAt_map {H : Type*} [DecidableEq H] (heads : List H) (a : H → Bool)
    (h : H) (hh : h ∈ heads) : answerAt heads (heads.map a) h = a h := by
  induction heads with
  | nil => simp at hh
  | cons x xs ih =>
    by_cases he : h=x
    · simp [answerAt,he]
    · exact (ite_eq_right he).trans (ih ((List.mem_cons.mp hh).resolve_left he))

structure RowRecord (n k : ℕ) where
  row : Fin n
  handle : RowHandle k
  answers : List Bool

def findRow {n k : ℕ} : List (RowRecord n k) → Fin n → Option (RowRecord n k)
  | [], _ => none
  | r::rs, i => if i=r.row then some r else findRow rs i

def gatherRows {n k : ℕ} (serve : Fin n → Option (RowRecord n k)) :
    List (Fin n) → Option (List (RowRecord n k))
  | [] => some []
  | i::is => do
    let r ← serve i
    let rs ← gatherRows serve is
    return r :: rs

private theorem gatherRows_spec {n k : ℕ} (serve : Fin n → Option (RowRecord n k))
    (P : Fin n → RowRecord n k → Prop) (rows : List (Fin n))
    (good : ∀ i ∈ rows, ∃ r, serve i = some r ∧ r.row = i ∧ P i r) :
    ∃ rs, gatherRows serve rows = some rs ∧
      (∀ i ∈ rows, ∃ r, findRow rs i = some r ∧ P i r) ∧
      ∀ i ∉ rows, findRow rs i = none := by
  induction rows with
  | nil => exact ⟨[],rfl,by simp,by simp [findRow]⟩
  | cons i is ih =>
    obtain ⟨r,hs,hrow,hr⟩ := good i List.mem_cons_self
    obtain ⟨rs,ht,hin,hout⟩ := ih (fun a ha => good a (List.mem_cons_of_mem _ ha))
    refine ⟨r::rs,by simp [gatherRows,hs,ht],?_,?_⟩
    · intro a ha
      by_cases h : a=i
      · subst a
        exact ⟨r,by simp [findRow,hrow],hr⟩
      · obtain ⟨r',hf,hp⟩ := hin a ((List.mem_cons.mp ha).resolve_left h)
        exact ⟨r',by simp [findRow,h,hrow,hf],hp⟩
    · intro a ha
      have hh : a ≠ i ∧ a ∉ is := by simpa using ha
      have hne := hh.1
      have hno := hout a hh.2
      simp [findRow,hrow,hne,hno]

variable {H κ : Type*} [Fintype H] {n d k : ℕ}

def serveRow (input : Data H κ n d) (p : Parameters H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (j : Fin (k+1)) (heads : List H) (i : Fin n) : Option (RowRecord n k) :=
  let h := (st.handles i).getD (RowHandle.install j)
  (askPaidRow input p j i heads h bits R).map fun out => ⟨i,out.2,out.1⟩

def onlineControl [DecidableEq H] (input : Data H κ n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    PartialControl (Fin (k+1)) (OnlineState H n k) (Reply H κ n) :=
  fun st j paid =>
    let heads := order.filter fun h => h ∈ st.core.active
    match gatherRows (serveRow input p bits R st j heads) (paidFinRows n paid) with
    | none => none
    | some rs =>
      let test := fun _ h i => ((findRow rs i).map fun r => answerAt heads r.answers h).getD false
      let (reply,next) := ChargedReader.control p input.value test st.core j paid
      some (reply,next.map fun s => ⟨s,fun i => (findRow rs i).map RowRecord.handle⟩)

def ValidHandle (p : Parameters H) (k : ℕ) (z : Seeds p n k) (bound : Fin n → Fin (k+1) → ℕ)
    (i : Fin n) (h : RowHandle k) : Prop :=
  z.1 ∈ entered p k h.birth i ∧ h.cache.width ≤ bound i h.birth ∧
    h.cache.code = prefixWord h.cache.width (localWord p k z h.birth i)

def HandlesValid (p : Parameters H) (k : ℕ) (z : Seeds p n k) (bound : Fin n → Fin (k+1) → ℕ)
    (paid : List ℕ) (st : OnlineState H n k) : Prop :=
  (∀ i ∈ retained n paid, ∃ h, st.handles i = some h ∧ ValidHandle p k z bound i h) ∧
  ∀ i ∉ retained n paid, st.handles i = none

theorem initialHandlesValid (p : Parameters H) (k : ℕ) (z : Seeds p n k) (bound : Fin n → Fin (k+1) → ℕ) :
    HandlesValid p k z bound [] (OnlineState.initial H n k) := by
  simp [HandlesValid,OnlineState.initial]

structure OnlineReady (input : Data H κ n d) (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (bound : Fin n → Fin (k+1) → ℕ) : Prop where
  support : ∀ i birth, localWord p k z birth i ∈ Ioc (0:ℝ) 1
  resolves : ∀ i birth h j, let R := bound i birth
    (markStage (input.numerator h i) d (fixedCap d) (n+1) (target p k) k birth j
      (p.upper h) R (prefixWord R (localWord p k z birth i))).isSome = true

theorem ae_onlineReady (input : Data H κ n d) (p : Parameters H) (k : ℕ)
    (hd : 0 < d) (hB : ∀ h, 1 ≤ p.upper h) :
    ∀ᵐ z ∂seedMeasure p n k, ∃ bound, OnlineReady input p k z bound := by
  filter_upwards [ae_installed_resolves input p k hd hB,
    (measurePreserving_snd (μ := gapSeedsLaw n (cutoffs p n k))).quasiMeasurePreserving.ae
      (ae_validLocals n (cutoffs p n k))] with z hz hw
  choose bound hb using hz
  exact ⟨bound,fun i j => hw (cutoffIndex p n k j).castSucc i,hb⟩

private theorem cachedRefine_more {X : Type*} (step : ℕ → ℤ → Option X) (bit : ℕ → Bool)
    {f g : ℕ} (hg : f ≤ g) (c : PrefixCache) {result : X × PrefixCache}
    (h : cachedRefine step bit f c = some result) : cachedRefine step bit g c = some result := by
  induction f generalizing c g with
  | zero => simp [cachedRefine] at h
  | succ f ih =>
    cases g with
    | zero => omega
    | succ g =>
      cases hs : step c.width c.code with
      | some x => simpa only [cachedRefine,hs] using h
      | none =>
        simp only [cachedRefine,hs] at h ⊢
        exact ih (by omega) _ h

private theorem cachedChecks_more {Q X : Type*} (stage : Q → ℕ → ℤ → Option X) (bit : ℕ → Bool)
    {b R : ℕ} (hR : b ≤ R) (qs : List Q) (c : PrefixCache) {out : List X × PrefixCache}
    (h : cachedChecks stage bit b qs c = some out) : cachedChecks stage bit R qs c = some out := by
  induction qs generalizing c out with
  | nil => exact h
  | cons q qs ih =>
    cases hs : cachedRefine (stage q) bit (b+1-c.width) c with
    | none => simp [cachedChecks,hs] at h
    | some r =>
      rcases r with ⟨x,c'⟩
      have hs' := cachedRefine_more (stage q) bit (g := R+1-c.width) (by omega) c hs
      cases ht : cachedChecks stage bit b qs c' with
      | none => simp [cachedChecks,hs,ht] at h
      | some r' =>
        have h' := ih c' ht
        simpa [cachedChecks,hs,hs',ht,h'] using h

private theorem askPaidRow_valid (input : Data H κ n d) (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (bound : Fin n → Fin (k+1) → ℕ) (ready : OnlineReady input p k z bound)
    (hd : 0 < d) (hB : ∀ h, 1 ≤ p.upper h) (R : ℕ) (hR : ∀ i b, bound i b ≤ R)
    (i : Fin n) (j : Fin (k+1)) (heads : List H) (a : RowHandle k) (hv : ValidHandle p k z bound i a) :
    ∃ h, askPaidRow input p j i heads a (seedLocalBits p k z) R =
      some (heads.map (fun x => completeTest p input.weight (assembled p n k z) j x i),h) ∧
      ValidHandle p k z bound i h := by
  rcases a with ⟨birth,⟨width,code⟩⟩
  obtain ⟨hb,hw,hcode⟩ := hv
  change code = prefixWord width (localWord p k z birth i) at hcode
  subst code
  let w := localWord p k z birth i
  let stage := fun h => markStage (input.numerator h i) d (fixedCap d) (n+1) (target p k) k birth j (p.upper h)
  let answer := fun x => completeTest p input.weight (assembled p n k z) j x i
  obtain ⟨c,hc,_,hle,hcv,_⟩ := cachedChecks_spec stage answer w (bound i birth)
    (fun h => ready.resolves i birth h j)
    (fun h r x hx => installed_stage_exact input p k z birth j i h hd (hB h) hb r x hx)
    heads width hw
  have hs := cachedChecks_more stage (uniformBit w) (hR i birth) heads _ hc
  refine ⟨⟨birth,c⟩,?_,hb,hle,hcv⟩
  rw [askPaidRow_eq_checks _ _ _ _ _ _ _ _ (fun x => zero_lt_one.trans_le (hB x))]
  change (cachedChecks stage (uniformBit w) R heads _).map _ = _
  rw [hs]
  rfl

/-- One online call executes the paid comparisons, computes the exact gated
reply, and carries validated birth handles into its continuing state. -/
theorem onlineControl_step [DecidableEq H] (input : Data H κ n d) (p : Parameters H) (k : ℕ)
    (z : Seeds p n k) (bound : Fin n → Fin (k+1) → ℕ) (ready : OnlineReady input p k z bound)
    (hd : 0 < d) (hB : ∀ h, 1 ≤ p.upper h) (order : List H) (allHeads : ∀ h, h ∈ order)
    (R : ℕ) (hR : ∀ i birth, bound i birth ≤ R) (st : OnlineState H n k) (j : Fin (k+1))
    (old paid : List ℕ) (valid : HandlesValid p k z bound old st)
    (born : ∀ i ∈ retained n paid, i ∉ retained n old → z.1 ∈ entered p k j i) :
    StepAgreement OnlineState.core (ChargedReader.control p input.value (completeTest p input.weight (assembled p n k z)))
      (onlineControl input p order (seedLocalBits p k z) R) st j paid (HandlesValid p k z bound paid) := by
  let heads := order.filter fun h => h ∈ st.core.active
  let test := completeTest (k := k) p input.weight (assembled p n k z)
  let bits := seedLocalBits p k z
  let serve := serveRow input p bits R st j heads
  let rowOK (i : Fin n) (r : RowRecord n k) := ValidHandle p k z bound i r.handle ∧
    r.answers = heads.map (fun h => test j h i)
  have boot (i : Fin n) (hi : i ∈ retained n paid) :
      ValidHandle p k z bound i ((st.handles i).getD (RowHandle.install j)) := by
    by_cases hold : i ∈ retained n old
    · obtain ⟨h,he,hh⟩ := valid.1 i hold
      simpa only [he,Option.getD_some] using hh
    · rw [valid.2 i hold]
      refine ⟨born i hi hold,Nat.zero_le _,?_⟩
      exact readPrefix_uniform _ (ready.support i j) 0
  have one (i : Fin n) (hi : i ∈ paidFinRows n paid) : ∃ r, serve i = some r ∧ r.row=i ∧ rowOK i r := by
    obtain ⟨h,ha,hv⟩ := askPaidRow_valid input p k z bound ready hd hB R hR i j heads _
      (boot i ((mem_paidFinRows i paid).mp hi))
    refine ⟨⟨i,h,heads.map (fun x => test j x i)⟩,?_,rfl,hv,rfl⟩
    simp only [serve,serveRow,bits,ha,Option.map_some]
    rfl
  obtain ⟨rs,hserved,hin,hout⟩ := gatherRows_spec serve rowOK (paidFinRows n paid) one
  let actual : Fin (k+1) → H → Fin n → Bool :=
    fun _ h i => ((findRow rs i).map fun r => answerAt heads r.answers h).getD false
  let carry (s : State H n) : OnlineState H n k := ⟨s,fun i => (findRow rs i).map RowRecord.handle⟩
  have hlocal : ChargedReader.control p input.value actual st.core j paid =
      ChargedReader.control p input.value test st.core j paid := by
    apply control_eq_on_paid
    intro h hh i hi
    obtain ⟨r,he,_,hr⟩ := hin i ((mem_paidFinRows i paid).mpr hi)
    have hhead : h ∈ heads := List.mem_filter.mpr ⟨allHeads h,decide_eq_true hh⟩
    exact (show actual j h i = answerAt heads r.answers h by simp [actual,he]).trans
      (hr ▸ answerAt_map heads (fun x => test j x i) h hhead)
  have hcarry (s : State H n) : HandlesValid p k z bound paid (carry s) := by
    constructor
    · intro i hi
      obtain ⟨r,hr,hv,_⟩ := hin i ((mem_paidFinRows i paid).mpr hi)
      exact ⟨r.handle,by simp [carry,hr],hv⟩
    · intro i hi
      have he := hout i (mt (mem_paidFinRows i paid).mp hi)
      simp [carry,he]
  rcases hc : ChargedReader.control p input.value test st.core j paid with ⟨reply,next⟩
  have hgate := hlocal.trans hc
  dsimp only [serve,heads,bits] at hserved
  dsimp only [actual,heads] at hgate
  refine ⟨reply,next.map carry,?_,?_,?_⟩
  · simp only [onlineControl,hserved,hgate]
    rfl
  · rw [hc]
    cases next <;> rfl
  · intro s hs
    cases next with
    | none => cases hs
    | some a =>
      have he : carry a = s := Option.some.inj hs
      exact he ▸ hcarry a

end KVReads.SharedMarks.ChargedSeedCall
