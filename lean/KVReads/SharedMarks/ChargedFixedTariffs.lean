module

public import KVReads.SharedMarks.ChargedPayloadWork
public import KVReads.SharedMarks.ChargedValueReads

/-! Fixed-format deterministic charges for paid lists, accepted coordinates and dense rows. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedFixedTariffs

open KVReads.Moments.Parity (FiniteBF16)
open ChargedGrid ChargedPayloadWork
open ChargedReader (paidFinRows paidFinRows_length_le)

/-- All structural parameters and rational accuracy inputs are constant
across the cache lengths in a uniform bound. -/
structure Structure where
  keyDim : ℕ
  heads : ℕ
  coordinates : ℕ
  levels : ℕ
  maxK : ℕ
  α : NatRatio
  β : NatRatio

def scoreCap (P : Structure) : ℕ := ChargedScores.fixedCap P.keyDim

def dotFee (P : Structure) : ℕ := 33*P.keyDim*(P.keyDim.size+525)^2

def base (P : Structure) : ℕ :=
  4*P.maxK + P.maxK.size + max P.α.num.size P.α.den.size + max P.β.num.size P.β.den.size +
    6*scoreCap P + P.levels + P.keyDim + P.coordinates + P.heads + 1000

def scale (P : Structure) (n : ℕ) : ℕ := base P+4*addressWidth n

private theorem size_le_value (a : ℕ) : a.size ≤ a :=
  Nat.size_le.mpr (Nat.lt_pow_self (by decide))

/-- Query setup includes the two exact outward header intervals per head,
bounded-width rational parameter operations, and length/cap arithmetic. -/
def setupTariff (P : Structure) (n : ℕ) : ℕ :=
  P.heads * (headerBudget P.keyDim + 100*(base P)^3) + 40*(base P+addressWidth n)^2

/-- Separate charges for the rank scan, paid-address lists, and addressed
metadata. Comparing lists of at most A+1 entries fits this quadratic
comparison count; a comparison/update uses the padded address width. -/
def bookTariff (P : Structure) (n : ℕ) : ℕ :=
  100*(P.heads+1)^2*(addressCap n P.maxK+2)^2*
    (addressWidth n+P.heads+P.coordinates+P.keyDim+4)^2

def gateTariff (P : Structure) (n : ℕ) : ℕ :=
  16*(14*gateWidth P.α P.β (scoreCap P) n P.levels+9)^2 +
    12*(addressWidth n+P.maxK.size+P.levels+6*scoreCap P+17)^2

def wordTariff (P : Structure) (n : ℕ) : ℕ :=
  let m := addressCap n P.maxK+1
  (13*m+410)*(m.size+4*scoreCap P+addressWidth n+P.levels+572)^2

def bandTariff (P : Structure) (n : ℕ) : ℕ :=
  bookTariff P n + P.heads*(gateTariff P n + addressCap n P.maxK*dotFee P + P.coordinates*wordTariff P n)

def sparseTariff (P : Structure) (n : ℕ) : ℕ := setupTariff P n + P.levels*bandTariff P n

def denseTariff (P : Structure) (n : ℕ) : ℕ :=
  P.heads*P.coordinates*((13*n+410)*(n.size+4*scoreCap P+584)^2 +
    n*rowBudget P.keyDim (2*scoreCap P+15)) +
    n*20*(P.heads+1)*(addressWidth n+P.keyDim+P.coordinates+4)^2

def fixedConstant (P : Structure) : ℕ :=
  (P.heads*(headerBudget P.keyDim + 100*(base P)^3) + 40 +
    P.levels*(100*(P.heads+1)^2 + P.heads*(3612+dotFee P+P.coordinates*14))) * (base P+4)^4

def denseConstant (P : Structure) : ℕ :=
  (P.heads*P.coordinates*(423+rowBudget P.keyDim (2*scoreCap P+15)) + 20*(P.heads+1))*(base P+4)^2

private theorem scale_pos (P : Structure) (n : ℕ) : 1 ≤ scale P n := by unfold scale base; omega

private theorem scale_le (P : Structure) (n : ℕ) : scale P n ≤ (base P+4)*(addressWidth n+1) := by
  unfold scale
  nlinarith only [Nat.zero_le (base P*addressWidth n)]

private theorem cap_le_scale (P : Structure) (n : ℕ) : addressCap n P.maxK+2 ≤ scale P n := by
  unfold addressCap scale base; omega

private theorem gate_le_scale (P : Structure) (n : ℕ) : gateTariff P n ≤ 3612*(scale P n)^2 := by
  let S := scale P n
  have h₁ : 14*gateWidth P.α P.β (scoreCap P) n P.levels+9 ≤ 15*S := by unfold gateWidth S scale base; omega
  have h₂ : addressWidth n+P.maxK.size+P.levels+6*scoreCap P+17 ≤ S := by unfold S scale base; omega
  unfold gateTariff
  exact (Nat.add_le_add (Nat.mul_le_mul_left 16 (Nat.pow_le_pow_left h₁ 2))
    (Nat.mul_le_mul_left 12 (Nat.pow_le_pow_left h₂ 2))).trans_eq (by dsimp [S]; ring)

private theorem word_le_scale (P : Structure) (n : ℕ) : wordTariff P n ≤ 14*(scale P n)^3 := by
  let S := scale P n
  let m := addressCap n P.maxK+1
  have h₁ : 13*m+410 ≤ 14*S := by unfold m addressCap S scale base; omega
  have h₂ : m.size+4*scoreCap P+addressWidth n+P.levels+572 ≤ S := by
    have h := size_le_value m
    dsimp only [m,addressCap,S,scale,base] at h ⊢
    omega
  exact (Nat.mul_le_mul h₁ (Nat.pow_le_pow_left h₂ 2)).trans_eq (by dsimp [S]; ring)

private theorem book_le_scale (P : Structure) (n : ℕ) : bookTariff P n ≤ 100*(P.heads+1)^2*(scale P n)^4 := by
  have h₁ := cap_le_scale P n
  have h₂ : addressWidth n+P.heads+P.coordinates+P.keyDim+4 ≤ scale P n := by unfold scale base; omega
  unfold bookTariff
  exact (Nat.mul_le_mul (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left h₁ 2))
      (Nat.pow_le_pow_left h₂ 2)).trans_eq (by ring)

/-- One polynomial uniformly majorizes all sparse bands and initial setup. -/
theorem sparseTariff_le (P : Structure) (n : ℕ) :
    sparseTariff P n ≤ fixedConstant P*(addressWidth n+1)^4 := by
  let S := scale P n
  have h1 := scale_pos P n
  have h₂ : S^2 ≤ S^4 := Nat.pow_le_pow_right h1 (by decide)
  have h₃ : S^3 ≤ S^4 := Nat.pow_le_pow_right h1 (by decide)
  have h₄ : 1 ≤ S^4 := Nat.one_le_pow _ _ h1
  have hS : S ≤ S^4 := by simpa using Nat.pow_le_pow_right h1 (show 1≤4 by decide)
  have hsetup : setupTariff P n ≤
      (P.heads*(headerBudget P.keyDim+100*(base P)^3)+40)*S^4 := by
    have hw : base P+addressWidth n ≤ S := by unfold S scale; omega
    unfold setupTariff
    have hc := Nat.mul_le_mul_left (P.heads*(headerBudget P.keyDim+100*(base P)^3)) h₄
    have hl := Nat.mul_le_mul_left 40 ((Nat.pow_le_pow_left hw 2).trans h₂)
    calc
      _ ≤ P.heads*(headerBudget P.keyDim+100*(base P)^3)*S^4 + 40*S^4 := Nat.add_le_add (by simpa using hc) hl
      _ = _ := by ring
  have hg := (gate_le_scale P n).trans (Nat.mul_le_mul_left _ h₂)
  have hw := (word_le_scale P n).trans (Nat.mul_le_mul_left _ h₃)
  have hcap : addressCap n P.maxK ≤ S := by have := cap_le_scale P n; dsimp [S]; omega
  have hd := Nat.mul_le_mul_right (dotFee P) (hcap.trans hS)
  have hb : bandTariff P n ≤ (100*(P.heads+1)^2+P.heads*(3612+dotFee P+P.coordinates*14))*S^4 := by
    have hh := Nat.add_le_add (book_le_scale P n) (Nat.mul_le_mul_left P.heads
      (Nat.add_le_add (Nat.add_le_add hg hd) (Nat.mul_le_mul_left P.coordinates hw)))
    exact hh.trans_eq (by ring)
  have h := Nat.add_le_add hsetup (Nat.mul_le_mul_left P.levels hb)
  unfold sparseTariff fixedConstant
  refine h.trans ?_
  calc
    _ = (P.heads*(headerBudget P.keyDim+100*(base P)^3)+40+
      P.levels*(100*(P.heads+1)^2+P.heads*(3612+dotFee P+P.coordinates*14)))*S^4 := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (scale_le P n) 4)
    _ = _ := by ring

/-- A dense pass is linear in visible rows times a quadratic in their address width. -/
theorem denseTariff_le (P : Structure) {n : ℕ} (hn : 1 ≤ n) :
    denseTariff P n ≤ n*denseConstant P*(addressWidth n+1)^2 := by
  let S := scale P n
  have hS := scale_pos P n
  have h1 : 13*n+410 ≤ n*423 := by omega
  have hw : n.size+4*scoreCap P+584 ≤ S := by rw [size_eq_addressWidth]; unfold S scale base; omega
  have hmeta : addressWidth n+P.keyDim+P.coordinates+4 ≤ S := by unfold S scale base; omega
  have hconst : 1 ≤ S^2 := Nat.one_le_pow _ _ hS
  have hc := Nat.mul_le_mul_left (n*rowBudget P.keyDim (2*scoreCap P+15)) hconst
  have hp := Nat.add_le_add (Nat.mul_le_mul h1 (Nat.pow_le_pow_left hw 2)) (by simpa using hc)
  have ht := Nat.add_le_add (Nat.mul_le_mul_left (P.heads*P.coordinates) hp)
    (Nat.mul_le_mul_left (n*20*(P.heads+1)) (Nat.pow_le_pow_left hmeta 2))
  unfold denseTariff denseConstant
  refine ht.trans ?_
  calc
    _ = n*(P.heads*P.coordinates*(423+rowBudget P.keyDim (2*scoreCap P+15))+20*(P.heads+1))*S^2 := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (scale_le P n) 2)
    _ = _ := by ring


variable {ι : Type*}

/-- Pair the choices and the meter projections of the evaluated primitives. -/
def assembleHead (V : ℕ) (gate : Bool × ℕ) (coordinate : Fin V → ChargedWords.Word × ℕ) :
    (Bool × (Fin V → ChargedWords.Word)) × ℕ :=
  ((gate.1,fun j => (coordinate j).1),gate.2+∑ j, (coordinate j).2)

private theorem assembleHead_spec (V : ℕ) (gate : Bool × ℕ) (coordinate : Fin V → ChargedWords.Word × ℕ)
    (s : Bool) (w : Fin V → ChargedWords.Word) (G W : ℕ)
    (hs : gate.1 = s) (hw : ∀ j, (coordinate j).1 = w j)
    (hg : gate.2 ≤ G) (hc : ∀ j, (coordinate j).2 ≤ W) :
    (assembleHead V gate coordinate).1.1 = s ∧
    (∀ j, (assembleHead V gate coordinate).1.2 j = w j) ∧ (assembleHead V gate coordinate).2 ≤ G+V*W := by
  have hj : (∑ j, (coordinate j).2) ≤ V*W := by
    simpa using Finset.sum_le_sum (s := (Finset.univ : Finset (Fin V))) fun j _ => hc j
  exact ⟨hs,hw,Nat.add_le_add hg hj⟩

/-- A head's integer gate and exact reductions over its addressed hits.
Charging each coordinate also covers an early stop that issues fewer coordinates. -/
def headRun (P : Structure) (q ref lo hi : ChargedScores.Key P.keyDim)
    (n K level : ℕ) (hits : List ι) (v : Option ι → Fin P.coordinates → FiniteBF16) :
    (Bool × (Fin P.coordinates → ChargedWords.Word)) × ℕ :=
  let C := scoreCap P
  let u := ChargedExp.enclosure (ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref) P.keyDim C (2*C+1)
  let p := sparseCodes u n K P.levels level
  assembleHead P.coordinates (headerGateRun P.α P.β u n K P.levels level hits.length)
    (fun j => sparseRun p.1 p.2 hits v j)

attribute [local irreducible] sparseRun ChargedAccuracy.sparseWords headerGateRun ChargedAccuracy.earnedRat
  ChargedScores.fixedCap ChargedExp.enclosure ChargedScores.shiftedDot ChargedGrid.cutoff ChargedScores.endpoints
  sparseCodes

private theorem word_cost_mono (m M C l J : ℕ) (h : m+1≤M+1) :
    (13*(m+1)+410)*((m+1).size+(4*C+l+J+7)+565)^2 ≤
    (13*(M+1)+410)*((M+1).size+4*C+l+J+572)^2 := by
  have hs := Nat.size_le_size h
  exact Nat.mul_le_mul (by omega) (Nat.pow_le_pow_left (by omega) _)

private theorem gate_cost_mono (g C l J k k₀ : ℕ) (h : k ≤ k₀) :
    16*(14*g+9)^2+12*(l+k.size+J+6*C+17)^2 ≤ 16*(14*g+9)^2+12*(l+k₀.size+J+6*C+17)^2 := by
  have hs := Nat.size_le_size h
  exact Nat.add_le_add_left (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _)) _

theorem headRun_spec (P : Structure) [DecidableEq ι] [Fintype ι]
    (hd : 0<P.keyDim) (hα : 0<P.α.den) (hβ : 0<P.β.den) (q ref lo hi : ChargedScores.Key P.keyDim)
    (n K level : ℕ) (hK : K≤P.maxK) (hits : List ι) (hn : hits.Nodup)
    (hbudget : hits.length ≤ addressCap n K) (hpool : hits.length ≤ n)
    (v : Option ι → Fin P.coordinates → FiniteBF16) :
    let B := (ChargedScores.endpoints q ref lo hi).2
    let τ := B/cutoff n K P.levels level
    let run := headRun P q ref lo hi n K level hits v
    run.1.1 = ChargedAccuracy.earnedRat P.α.value P.β.value τ B n hits.toFinset ∧
    (∀ j, run.1.2 j = ChargedAccuracy.sparseWords τ hits.toFinset v j) ∧
    run.2 ≤ gateTariff P n + P.coordinates*wordTariff P n := by
  let C := scoreCap P
  let c := ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref
  let u := ChargedExp.enclosure c P.keyDim C (2*C+1)
  let p := sparseCodes u n K P.levels level
  have hc := List.toFinset_card_of_nodup hn
  obtain ⟨hg,hgw⟩ := headerGateRun_spec hd q ref lo hi P.α P.β hα hβ n K P.levels level hits.toFinset (hc.trans_le hpool)
  rw [hc] at hg hgw
  have hw (j : Fin P.coordinates) := sparseHeaderRun_spec hd q ref lo hi n K P.levels level hits hn v j
  have hm := Nat.succ_le_succ (hbudget.trans (Nat.add_le_add_right (Nat.mul_le_mul_left 4 hK) _))
  have hcj (j : Fin P.coordinates) : (sparseRun p.1 p.2 hits v j).2 ≤ wordTariff P n :=
    (hw j).2.trans (word_cost_mono hits.length (addressCap n P.maxK) C (addressWidth n) P.levels hm)
  have hgate : (headerGateRun P.α P.β u n K P.levels level hits.length).2 ≤ gateTariff P n :=
    hgw.trans (gate_cost_mono _ C (addressWidth n) P.levels K P.maxK hK)
  exact assembleHead_spec P.coordinates (headerGateRun P.α P.β u n K P.levels level hits.length)
    (fun j => sparseRun p.1 p.2 hits v j) _ _ _ _ hg (fun j => (hw j).1) hgate hcj

theorem densePass_le (P : Structure) [DecidableEq ι] [Fintype ι] [Nonempty ι] (hd : 0<P.keyDim)
    (q ref lo hi : ChargedScores.Key P.keyDim) (keys : ι → ChargedScores.Key P.keyDim)
    (v : ι → Fin P.coordinates → FiniteBF16) (rows : List ι) (hn : rows.Nodup)
    (hall : ∀ i, i ∈ rows) (j : Fin P.coordinates) :
    let a := (ChargedScores.endpoints q ref lo hi).1
    (densePass q ref keys a v rows j).2 ≤ (13*rows.length+410)*(rows.length.size+4*scoreCap P+584)^2 +
      rows.length*rowBudget P.keyDim (2*scoreCap P+15) :=
  (densePass_spec hd q ref lo hi keys v rows hn hall j).2

theorem headerRuns_le (P : Structure) (n : ℕ) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) :
    ∑ h, (paidHeaderRun (q h) ref lo hi).2 ≤ setupTariff P n := by
  have hi := Finset.sum_le_sum (s := (Finset.univ : Finset (Fin P.heads))) fun h _ =>
    (paidHeaderRun_spec (q h) ref lo hi).2
  simp only [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul] at hi
  refine hi.trans ?_
  unfold setupTariff
  exact (Nat.mul_le_mul_left _ (Nat.le_add_right ..)).trans (Nat.le_add_right ..)


def memberRun [DecidableEq ι] (a : ι) : List ι → Bool × ℕ
  | [] => (false,0)
  | x :: xs => if a=x then (true,1) else
      let tail := memberRun a xs
      (tail.1,tail.2+1)

theorem memberRun_spec [DecidableEq ι] (a : ι) (xs : List ι) :
    ((memberRun a xs).1 = true ↔ a ∈ xs) ∧ (memberRun a xs).2 ≤ xs.length := by
  induction xs with
  | nil => simp [memberRun]
  | cons x xs ih =>
    by_cases h : a=x <;> simp [memberRun,h,ih]

def uniqueRun [DecidableEq ι] : List ι → List ι × ℕ
  | [] => ([],0)
  | a :: xs =>
    let tail := uniqueRun xs
    let h := memberRun a tail.1
    (if h.1 then tail.1 else a::tail.1,tail.2+h.2)

theorem uniqueRun_spec [DecidableEq ι] (xs : List ι) :
    (uniqueRun xs).1.Nodup ∧ (∀ i, i ∈ (uniqueRun xs).1 ↔ i ∈ xs) ∧
      (uniqueRun xs).1.length ≤ xs.length ∧ (uniqueRun xs).2 ≤ xs.length^2 := by
  induction xs with
  | nil => simp [uniqueRun]
  | cons x xs ih =>
    obtain ⟨hn,hm,hl,hw⟩ := ih
    obtain ⟨hx,hc⟩ := memberRun_spec x (uniqueRun xs).1
    have hcost : (uniqueRun xs).2+(memberRun x (uniqueRun xs).1).2 ≤ (xs.length+1)^2 := by
      nlinarith only [hw,hc.trans hl,Nat.zero_le xs.length]
    by_cases h : (memberRun x (uniqueRun xs).1).1=true
    · simp only [uniqueRun,h,↓reduceIte,List.length_cons]
      refine ⟨hn,?_,by omega,hcost⟩
      intro i
      rw [hm,List.mem_cons]
      exact ⟨Or.inr, fun hi => hi.elim (fun e => e ▸ (hm x).mp (hx.mp h)) id⟩
    · simp only [uniqueRun,h,Bool.false_eq_true,↓reduceIte,List.length_cons]
      exact ⟨List.nodup_cons.mpr ⟨fun hi => h (hx.mpr hi),hn⟩,
        fun i => by simp only [List.mem_cons,hm],by omega,hcost⟩

def paidListRun (n : ℕ) (paid : List ℕ) (test : Fin n → Bool) : List (Fin n) × ℕ :=
  let xs := (paidFinRows n paid).filter test
  let out := uniqueRun xs
  (out.1,out.2+2*paid.length)

theorem paidListRun_spec {H : Type*} {n k : ℕ} (paid : List ℕ)
    (test : Fin (k+1) → H → Fin n → Bool) (j : Fin (k+1)) (h : H) :
    let v := paidListRun n paid (test j h)
    v.1.toFinset = ChargedReader.paidHits test j paid h ∧ v.1.Nodup ∧
      v.1.length ≤ paid.length ∧ v.2 ≤ (paid.length+2)^2 := by
  let xs := (paidFinRows n paid).filter (test j h)
  obtain ⟨hn,hm,hl,hw⟩ := uniqueRun_spec xs
  have hx : xs.length ≤ paid.length := (List.length_filter_le ..).trans (paidFinRows_length_le n paid)
  refine ⟨?_,hn,hl.trans hx,?_⟩
  · ext i
    change i ∈ (uniqueRun xs).1.toFinset ↔ i ∈ ChargedReader.paidHits test j paid h
    rw [List.mem_toFinset,hm]
    simp [xs,ChargedReader.paidHits,ChargedReader.retained]
  · change (uniqueRun xs).2+2*paid.length ≤ _
    have hh := hw.trans (Nat.pow_le_pow_left hx 2)
    nlinarith only [hh,Nat.zero_le paid.length]

private theorem fin_cost_le (H : ℕ) (f : Fin H → ℕ) (B : ℕ) (hb : ∀ i, f i ≤ B) :
    ∑ i, f i ≤ H*B := by
  simpa using
    (Finset.sum_le_sum (s := (Finset.univ : Finset (Fin H))) fun i _ => hb i)

def cacheCheck (H : ℕ) [DecidableEq ι] (active : Fin H → Bool)
    (hits : Fin H → List ι) (cached : List ι) (i : ι) : Bool × ℕ :=
  let old := memberRun i cached
  let row := fun h => memberRun i (hits h)
  ((!old.1) && (List.finRange H).any (fun h => active h && (row h).1),
    old.2+(∑ h, (row h).2)+H+1)

theorem cacheCheck_value (H : ℕ) [DecidableEq ι] (active : Fin H → Bool)
    (hits : Fin H → List ι) (cached : List ι) (i : ι) :
    (cacheCheck H active hits cached i).1 = true ↔ i ∉ cached ∧ ∃ h, active h=true ∧ i ∈ hits h := by
  simp only [cacheCheck,Bool.and_eq_true,Bool.not_eq_true',List.any_eq_true,List.mem_finRange,true_and]
  have h := (memberRun_spec i cached).1
  constructor
  · rintro ⟨hc,j,hj,hm⟩
    exact ⟨fun hi => by have := h.mpr hi; simp_all, j,hj,(memberRun_spec i _).1.mp hm⟩
  · rintro ⟨hc,j,hj,hm⟩
    refine ⟨?_,j,hj,(memberRun_spec i _).1.mpr hm⟩
    cases hh : (memberRun i cached).1 <;> simp_all

theorem cacheCheck_work (H : ℕ) [DecidableEq ι] (active : Fin H → Bool)
    (hits : Fin H → List ι) (cached : List ι) (i : ι) (A : ℕ)
    (hcache : cached.length ≤ A) (hhits : ∀ h, (hits h).length ≤ A) :
    (cacheCheck H active hits cached i).2 ≤ (H+1)*(A+1) := by
  have ho := (memberRun_spec i cached).2.trans hcache
  have h := fin_cost_le H (fun j => (memberRun i (hits j)).2) A
    (fun j => (memberRun_spec i _).2.trans (hhits j))
  change (memberRun i cached).2+(∑ h, (memberRun i (hits h)).2)+H+1 ≤ _
  nlinarith only [h,ho]


/-- The actual complement-rank scans and cache-membership checks for a paid
band. All lists are addressed lists. The Boolean mark tests read their cached
answers here; their refinement work has its own charge. -/
def bookRun (P : Structure) (m n : ℕ) (old ranks paid : List ℕ) (cached : List (Fin m))
    (active : Fin P.heads → Bool) (test : Fin P.heads → Fin m → Bool) : List (Fin m) × ℕ :=
  let unique := uniqueRun (paidFinRows m paid)
  let hits := fun h => paidListRun m paid (test h)
  let check := fun i => cacheCheck P.heads active (fun h => (hits h).1) cached i
  let ranksCost := (ranks.map fun r => (ChargedDiscovery.scanRank old r).2).sum
  let admin := 2*(P.heads+1)*(old.length+ranks.length+paid.length+cached.length+1)
  let checks := ranksCost+unique.2+(∑ h, (hits h).2)+(unique.1.map fun i => (check i).2).sum+admin
  let width := addressWidth n+P.heads+P.coordinates+P.keyDim+4
  (unique.1.filter (fun i => (check i).1), 4*checks*width^2)

theorem bookRun_newValues (P : Structure) (m n : ℕ) (old ranks paid : List ℕ) (cached : List (Fin m))
    (active : Fin P.heads → Bool) (test : Fin P.heads → Fin m → Bool) (i : Fin m) :
    i ∈ (bookRun P m n old ranks paid cached active test).1 ↔
      i ∈ paidFinRows m paid ∧ i ∉ cached ∧ ∃ h, active h = true ∧
        i ∈ ChargedReader.paidHits (k:=0) (fun _ => test) 0 paid h := by
  simp only [bookRun,List.mem_filter,cacheCheck_value,(uniqueRun_spec _).2.1]
  refine and_congr_right fun _ => and_congr_right fun _ => exists_congr fun h => and_congr_right fun _ => ?_
  rw [← (paidListRun_spec paid (k:=0) (fun _ => test) 0 h).1,List.mem_toFinset]

private theorem book_count (H A rank dedup pick cache admin : ℕ)
    (hr : rank ≤ (A+2)^2) (hd : dedup ≤ (A+2)^2) (hp : pick ≤ H*(A+2)^2)
    (hc : cache ≤ (H+1)*(A+2)^2) (ha : admin ≤ 8*(H+1)*(A+2)^2) :
    4*(rank+dedup+pick+cache+admin) ≤ 100*(H+1)^2*(A+2)^2 := by
  have hx : H+1 ≤ (H+1)^2 := by simpa using Nat.pow_le_pow_right (Nat.succ_pos _) (show 1≤2 by decide)
  have hg := Nat.mul_le_mul_right ((A+2)^2) hx
  have h₁ : (A+2)^2 ≤ (H+1)*(A+2)^2 := Nat.le_mul_of_pos_left _ (Nat.succ_pos _)
  have h₂ := Nat.mul_le_mul_right ((A+2)^2) (Nat.le_succ H)
  nlinarith only [hr,hd,hp,hc,ha,hg,h₁,h₂,Nat.zero_le ((H+1)^2*(A+2)^2)]

theorem bookRun_le (P : Structure) (m n : ℕ) (old ranks paid : List ℕ) (cached : List (Fin m))
    (active : Fin P.heads → Bool) (test : Fin P.heads → Fin m → Bool)
    (hold : old.length ≤ addressCap n P.maxK) (hr : ranks.length ≤ addressCap n P.maxK+1)
    (hp : paid.length ≤ addressCap n P.maxK) (hc : cached.length ≤ addressCap n P.maxK) :
    (bookRun P m n old ranks paid cached active test).2 ≤ bookTariff P n := by
  let A := addressCap n P.maxK
  let u := uniqueRun (paidFinRows m paid)
  let hits := fun h => paidListRun m paid (test h)
  let look := cacheCheck P.heads active (fun h => (hits h).1) cached
  have hpow : A+2 ≤ (A+2)^2 := by simpa using Nat.pow_le_pow_right (by omega : 0<A+2) (show 1≤2 by decide)
  have hside : A*(A+1)≤(A+2)^2 := by nlinarith only [Nat.zero_le A]
  have hu := uniqueRun_spec (paidFinRows m paid)
  have ha := (paidFinRows_length_le m paid).trans hp
  have hul : u.1.length ≤ A := hu.2.2.1.trans ha
  have hdr : u.2 ≤ (A+2)^2 := hu.2.2.2.trans (Nat.pow_le_pow_left (ha.trans (Nat.le_add_right ..)) _)
  have hhit (h : Fin P.heads) := paidListRun_spec paid (k:=0) (fun _ => test) 0 h
  have hlen (h : Fin P.heads) : (hits h).1.length ≤ A := (hhit h).2.2.1.trans hp
  have hlook (i : Fin m) : (look i).2 ≤ (P.heads+1)*(A+1) := cacheCheck_work P.heads active (fun h => (hits h).1) cached i A hc hlen
  have hpay := sum_map_le_mul u.1 (fun i => (look i).2) hul (fun i _ => hlook i)
  have hcache : (u.1.map fun i => (look i).2).sum ≤ (P.heads+1)*(A+2)^2 := hpay.trans <| calc
    A*((P.heads+1)*(A+1)) = (P.heads+1)*(A*(A+1)) := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ hside
  have hl := sum_map_le_mul ranks (fun r => (ChargedDiscovery.scanRank old r).2) hr
    (fun r _ => (ChargedDiscovery.lift_checks_le old r).trans hold)
  have hrank := hl.trans ((Nat.mul_comm ..).le.trans hside)
  have hpick := fin_cost_le P.heads (fun h => (hits h).2) ((A+2)^2)
    (fun h => (hhit h).2.2.2.trans (Nat.pow_le_pow_left (Nat.add_le_add_right hp 2) _))
  have hlens : old.length+ranks.length+paid.length+cached.length+1 ≤ 4*(A+2) := by
    change old.length ≤ A at hold
    change ranks.length ≤ A+1 at hr
    change paid.length ≤ A at hp
    change cached.length ≤ A at hc
    omega
  have hadmin := Nat.mul_le_mul_left (2*(P.heads+1)) (hlens.trans (Nat.mul_le_mul_left 4 hpow))
  have hadmin' : 2*(P.heads+1)*(old.length+ranks.length+paid.length+cached.length+1) ≤
      8*(P.heads+1)*(A+2)^2 := hadmin.trans_eq (by ring)
  exact Nat.mul_le_mul_right _ (book_count _ _ _ _ _ _ _ hrank hdr hpick hcache hadmin')


/-- A full paid band's deterministic ledger. Every paid address can be scored
once for each head, every head can be checked and every coordinate can be
issued. Stopped heads and unreached coordinates may be omitted. -/
def bandWork (P : Structure) (m n K level : ℕ) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) (key : Fin m → ChargedScores.Key P.keyDim)
    (v : Option (Fin m) → Fin P.coordinates → FiniteBF16) (old ranks paid : List ℕ)
    (cached : List (Fin m)) (active : Fin P.heads → Bool) (test : Fin P.heads → Fin m → Bool) : ℕ :=
  let hits := fun h => (paidListRun m paid (test h)).1
  let dots := fun h => ((paidFinRows m paid).map fun i => (dotRun (q h) (key i) ref).2).sum
  (bookRun P m n old ranks paid cached active test).2+∑ h,
    ((headRun P (q h) ref lo hi n K level (hits h) v).2+dots h)

theorem bandWork_le (P : Structure) {m n K : ℕ} (hm : m≤n) (hK : K≤P.maxK)
    (hd : 0<P.keyDim) (hα : 0<P.α.den) (hβ : 0<P.β.den) (level : ℕ)
    (q : Fin P.heads → ChargedScores.Key P.keyDim) (ref lo hi : ChargedScores.Key P.keyDim)
    (key : Fin m → ChargedScores.Key P.keyDim) (v : Option (Fin m) → Fin P.coordinates → FiniteBF16)
    (old ranks paid : List ℕ) (cached : List (Fin m))
    (active : Fin P.heads → Bool) (test : Fin P.heads → Fin m → Bool)
    (hold : old.length ≤ addressCap n K) (hr : ranks.length ≤ addressCap n K+1)
    (hp : paid.length ≤ addressCap n K) (hc : cached.length ≤ addressCap n K) :
    bandWork P m n K level q ref lo hi key v old ranks paid cached active test ≤ bandTariff P n := by
  let A := addressCap n P.maxK
  let hits := fun h => (paidListRun m paid (test h)).1
  let dots := fun h => ((paidFinRows m paid).map fun i => (dotRun (q h) (key i) ref).2).sum
  have hcap : addressCap n K ≤ A := Nat.add_le_add_right (Nat.mul_le_mul_left 4 hK) _
  have hbook := bookRun_le P m n old ranks paid cached active test
    (hold.trans hcap) (hr.trans (Nat.succ_le_succ hcap)) (hp.trans hcap) (hc.trans hcap)
  have hh (h : Fin P.heads) : (headRun P (q h) ref lo hi n K level (hits h) v).2 + dots h ≤
      gateTariff P n + A*dotFee P + P.coordinates*wordTariff P n := by
    obtain ⟨_,hn,hl,_⟩ := paidListRun_spec paid (k:=0) (fun _ => test) 0 h
    have hm' : (hits h).length ≤ m := by
      rw [← List.toFinset_card_of_nodup hn]
      simpa using Finset.card_le_univ (hits h).toFinset
    have hhead := (headRun_spec P hd hα hβ (q h) ref lo hi n K level hK (hits h) hn
      (hl.trans hp) (hm'.trans hm) v).2.2
    have hdot := sum_map_le_mul (b := dotFee P) (paidFinRows m paid) (fun i => (dotRun (q h) (key i) ref).2)
      ((paidFinRows_length_le m paid).trans (hp.trans hcap)) (fun i _ => (dotRun_spec (q h) (key i) ref).2)
    refine (Nat.add_le_add hhead hdot).trans_eq ?_
    ac_rfl
  exact Nat.add_le_add hbook (fin_cost_le P.heads _ _ hh)

/-- Summing a funded sublist of the scheduled bands never exceeds the
fixed sparse tariff. -/
theorem funded_sparse_le (P : Structure) (n initial : ℕ) (bands : List ℕ)
    (hi : initial ≤ setupTariff P n) (hl : bands.length ≤ P.levels)
    (hb : ∀ b ∈ bands, b ≤ bandTariff P n) : initial+bands.sum ≤ sparseTariff P n := by
  have hsum : bands.sum ≤ bands.length * bandTariff P n := by
    simpa using List.sum_le_length_nsmul bands (bandTariff P n) hb
  exact Nat.add_le_add hi (hsum.trans (Nat.mul_le_mul_right _ hl))

def allDenseWork (P : Structure) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) (keys : ι → ChargedScores.Key P.keyDim)
    (v : ι → Fin P.coordinates → FiniteBF16) (rows : List ι) : ℕ :=
  (∑ h, ∑ j : Fin P.coordinates,
    (densePass (q h) ref keys (ChargedScores.endpoints (q h) ref lo hi).1 v rows j).2) +
    rows.length*20*(P.heads+1)*(addressWidth rows.length+P.keyDim+P.coordinates+4)^2

theorem allDenseWork_le (P : Structure) [DecidableEq ι] [Fintype ι] [Nonempty ι] (hd : 0<P.keyDim)
    (q : Fin P.heads → ChargedScores.Key P.keyDim) (ref lo hi : ChargedScores.Key P.keyDim)
    (keys : ι → ChargedScores.Key P.keyDim) (v : ι → Fin P.coordinates → FiniteBF16)
    (rows : List ι) (hn : rows.Nodup) (hall : ∀ i, i ∈ rows) :
    allDenseWork P q ref lo hi keys v rows ≤ denseTariff P rows.length := by
  let a := fun h => (ChargedScores.endpoints (q h) ref lo hi).1
  let L := (13*rows.length+410)*(rows.length.size+4*scoreCap P+584)^2 +
    rows.length*rowBudget P.keyDim (2*scoreCap P+15)
  have h (h : Fin P.heads) : ∑ j, (densePass (q h) ref keys (a h) v rows j).2 ≤ P.coordinates*L :=
    fin_cost_le _ _ _ (densePass_le P hd (q h) ref lo hi keys v rows hn hall)
  have ht := fin_cost_le P.heads _ _ h
  unfold allDenseWork denseTariff
  apply Nat.add_le_add_right
  exact ht.trans_eq (Nat.mul_assoc ..).symm


/-- A positive initial interval has fixed-width integer fields at the same
scale at every head, so a paid B/a ratio is represented without reduction. -/
def ratioFields (lo hi : ChargedExp.Interval) : NatRatio :=
  ⟨hi.upperNumerator.toNat,lo.lowerNumerator.toNat⟩

private theorem initialFields (c : ChargedExp.Dyadic) (d C : ℕ) (hd : 0<d)
    (hC : |ChargedExp.score c d|+1 ≤ C) :
    let u := ChargedExp.enclosure c d C (2*C+1)
    0 < u.lowerNumerator ∧ 0 < u.upperNumerator ∧
    u.lowerNumerator.toNat.size ≤ 4*C+7 ∧ u.upperNumerator.toNat.size ≤ 4*C+7 := by
  let r := 2*C+1
  let u := ChargedExp.enclosure c d C r
  have hL := ChargedExp.positive_initial_lower c d C hd hC
  have hU := ChargedExp.enclosure_positive_upper c d C r hd hC
  have hab := ChargedExp.enclosure_sound c d C r hd hC
  have hLU := (Rat.cast_le (K:=ℝ)).mp (hab.1.trans hab.2.1)
  change (0:ℚ)<(u.lowerNumerator:ℚ)/2^u.fractionalBits at hL
  change (0:ℚ)<(u.upperNumerator:ℚ)/2^u.fractionalBits at hU
  change (u.lowerNumerator:ℚ)/2^u.fractionalBits ≤ (u.upperNumerator:ℚ)/2^u.fractionalBits at hLU
  rw [lt_div_iff₀ (by positivity),zero_mul] at hL hU
  rw [div_le_div_iff_of_pos_right (by positivity)] at hLU
  have hL' : 0<u.lowerNumerator := by exact_mod_cast hL
  have hU' : 0<u.upperNumerator := by exact_mod_cast hU
  have hZ : u.lowerNumerator ≤ u.upperNumerator := by exact_mod_cast hLU
  have h := (sparseCodes_spec c d C r 0 1 0 0 hd hC).2.2
  have hmax : u.upperNumerator.toNat.size ≤ 4*C+7 := by
    have hh := (le_max_left ..).trans h
    unfold sparseCodes at hh
    change (u.upperNumerator.toNat * 2^(gridExponent 0 1+(0-1-0))).size ≤ r+2*C+addressWidth 0+0+6 at hh
    simp only [gridExponent,Nat.zero_div,Nat.log_zero_right,Nat.zero_sub,Nat.sub_zero,Nat.add_zero,
      pow_zero,mul_one] at hh
    rw [show addressWidth 0=0 by decide] at hh
    dsimp only [r] at hh
    omega
  exact ⟨hL',hU',(Nat.size_le_size (Int.toNat_le_toNat hZ)).trans hmax,hmax⟩

theorem ratioFields_spec (d : ℕ) (hd : 0<d) (q ref lo hi : ChargedScores.Key d) :
    let run := paidHeaderRun q ref lo hi
    let R := ratioFields run.1.1 run.1.2
    0<R.den ∧ R.value = (ChargedScores.endpoints q ref lo hi).2/(ChargedScores.endpoints q ref lo hi).1 ∧
    max R.num.size R.den.size ≤ 4*ChargedScores.fixedCap d+7 := by
  let C := ChargedScores.fixedCap d
  let r := 2*C+1
  let cl := ChargedScores.shiftedDot q (ChargedScores.lowKey q lo hi) ref
  let ch := ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref
  let l := ChargedExp.enclosure cl d C r
  let u := ChargedExp.enclosure ch d C r
  have hlow := initialFields cl d C hd (ChargedScores.fixedCap_spec hd q _ ref)
  have hhigh := initialFields ch d C hd (ChargedScores.fixedCap_spec hd q _ ref)
  have hq (x : FiniteBF16) : ChargedScores.units x < 0 ↔ x.toRat < 0 := by
    rw [ChargedScores.units_exact,div_lt_iff₀ (by positivity),zero_mul]
    exact_mod_cast Iff.rfl
  have e1 : (fun j => if ChargedScores.units (q j)<0 then hi j else lo j) = ChargedScores.lowKey q lo hi := by
    funext j; simp only [ChargedScores.lowKey,hq]
  have e2 : (fun j => if ChargedScores.units (q j)<0 then lo j else hi j) = ChargedScores.highKey q lo hi := by
    funext j; simp only [ChargedScores.highKey,hq]
  have he : (paidHeaderRun q ref lo hi).1 = (l,u) := by
    simp only [paidHeaderRun,e1,e2,(dotRun_spec ..).1,ChargedExp.enclosureRun_value]; rfl
  dsimp only
  rw [he, ChargedScores.endpoints]
  change 0<l.lowerNumerator.toNat ∧ (u.upperNumerator.toNat:ℚ)/l.lowerNumerator.toNat = u.upper/l.lower ∧ _
  have hl : 0<l.lowerNumerator := hlow.1
  have hu : 0<u.upperNumerator := hhigh.2.1
  have positive (z : ℤ) (h : 0<z) : 0<z.toNat := by omega
  refine ⟨positive _ hl,?_,max_le hhigh.2.2.2 hlow.2.2.1⟩
  have hcast (z : ℤ) (h : 0 < z) : (z.toNat:ℚ) = (z:ℚ) := by rw [← Int.cast_natCast,Int.toNat_of_nonneg h.le]
  rw [hcast _ hl,hcast _ hu]
  have hbits : u.fractionalBits=l.fractionalBits := by simp only [u,l,ChargedExp.enclosure,ChargedExp.roundOut]
  rw [ChargedExp.Interval.upper, ChargedExp.Interval.lower, hbits]
  field_simp

def ratioMax (a b : NatRatio) : NatRatio × ℕ :=
  let x := a.num*b.den
  let y := b.num*a.den
  (if x ≤ y then b else a, ChargedExp.schoolbook a.num b.den +
    ChargedExp.schoolbook b.num a.den + ChargedExp.schoolbook x y)

private theorem ratioMax_spec (a b : NatRatio) (ha : 0<a.den) (hb : 0<b.den) :
    (ratioMax a b).1.value = max a.value b.value ∧ ((ratioMax a b).1 = a ∨ (ratioMax a b).1 = b) := by
  have h : a.value ≤ b.value ↔ a.num*b.den ≤ b.num*a.den := by
    unfold NatRatio.value
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    exact_mod_cast Iff.rfl
  by_cases hx : a.num*b.den ≤ b.num*a.den
  · simp [ratioMax,hx,max_eq_right (h.mpr hx)]
  · simp [ratioMax,hx,max_eq_left (le_of_not_ge (fun ht => hx (h.mp ht)))]

private theorem ratioMax_work (a b : NatRatio) (W : ℕ)
    (ha : max a.num.size a.den.size ≤ W) (hb : max b.num.size b.den.size ≤ W) :
    (ratioMax a b).2 ≤ 3*(2*W+2)^2 := by
  have small (x : ℕ) (hx : x.size ≤ W) : x ≤ 2^W := (Nat.lt_size_self _).le.trans (Nat.pow_le_pow_right (by decide) hx)
  obtain ⟨han,had⟩ := max_le_iff.mp ha
  obtain ⟨hbn,hbd⟩ := max_le_iff.mp hb
  have hx (x y : ℕ) (hx : x.size≤W) (hy : y.size≤W) : x*y ≤ 2^(2*W) :=
    (Nat.mul_le_mul (small _ hx) (small _ hy)).trans_eq (by rw [← pow_add]; congr 1; omega)
  have lift (x : ℕ) (h : x.size≤W) : x≤2^(2*W) := (small x h).trans (Nat.pow_le_pow_right (by decide) (by omega))
  have h1 := ChargedExp.schoolbook_le (lift _ han) (lift _ hbd)
  have h2 := ChargedExp.schoolbook_le (lift _ hbn) (lift _ had)
  have h3 := ChargedExp.schoolbook_le (hx _ _ han hbd) (hx _ _ hbn had)
  change ChargedExp.schoolbook a.num b.den+ChargedExp.schoolbook b.num a.den+_ ≤ _
  omega

def ratioScan : List NatRatio → NatRatio × ℕ
  | [] => (⟨0,1⟩,0)
  | x :: xs =>
    let tail := ratioScan xs
    let step := ratioMax x tail.1
    (step.1,tail.2+step.2)

theorem ratioScan_spec (rows : List NatRatio) (W : ℕ) (hW : 1≤W)
    (hrows : ∀ a ∈ rows, 0<a.den ∧ max a.num.size a.den.size ≤ W) :
    let r := ratioScan rows
    (∀ y : ℚ, r.1.value ≤ y ↔ 0≤y ∧ ∀ a ∈ rows, a.value ≤ y) ∧ 0<r.1.den ∧
    max r.1.num.size r.1.den.size ≤ W ∧ r.2 ≤ rows.length*(3*(2*W+2)^2) := by
  induction rows with
  | nil => simpa [ratioScan,NatRatio.value] using hW
  | cons a xs ih =>
    obtain ⟨hval,htd,htw,hwork⟩ := ih (fun x hx => hrows _ (List.mem_cons_of_mem a hx))
    obtain ⟨had,haw⟩ := hrows a (by simp)
    obtain ⟨hv,hh⟩ := ratioMax_spec a (ratioScan xs).1 had htd
    have hcost := ratioMax_work a (ratioScan xs).1 W haw htw
    refine ⟨?_,?_,?_,?_⟩
    · intro y
      simp only [ratioScan,hv,max_le_iff,hval,List.mem_cons,forall_eq_or_imp]
      tauto
    · change 0<(ratioMax a (ratioScan xs).1).1.den
      rcases hh with h|h <;> rw [h] <;> assumption
    · change max (ratioMax a (ratioScan xs).1).1.num.size (ratioMax a (ratioScan xs).1).1.den.size ≤ W
      rcases hh with h|h <;> rw [h] <;> assumption
    · change (ratioScan xs).2+(ratioMax a (ratioScan xs).1).2 ≤ (xs.length+1)*_
      rw [Nat.add_mul,one_mul]
      exact Nat.add_le_add hwork hcost


/-- Compute the ceiling target at accuracy radius 1/50 by signed integer
division. Ratios are stored as pairs rather than normalized fractions. -/
def targetRun (R β : NatRatio) : ℕ × ℕ :=
  let x := 20008*R.num
  let L := x*β.den
  let D := R.den*β.num
  ((-((-(L:ℤ))/(D:ℤ))).toNat, ChargedExp.schoolbook 20008 R.num+
    ChargedExp.schoolbook x β.den+ChargedExp.schoolbook R.den β.num+3*ChargedExp.schoolbook L D)

theorem targetRun_value (R β : NatRatio) (hR : 0<R.den) (hb : 0<β.den) (hp : 0<β.num) :
    (targetRun R β).1 = ⌈8*(1+(ChargedReader.accuracyRadius^2)⁻¹)*R.value/β.value⌉₊ := by
  have hv : 8*(1+(ChargedReader.accuracyRadius^2)⁻¹)*R.value/β.value =
      ((20008*R.num*β.den:ℕ):ℚ)/(R.den*β.num:ℕ) := by
    norm_num [ChargedReader.accuracyRadius,NatRatio.value]
    field_simp
  rw [hv,← Int.ceil_toNat,Rat.ceil_natCast_div_natCast]
  rfl

theorem targetRun_work (R β : NatRatio) (W : ℕ) (hw : 15≤W)
    (hr : max R.num.size R.den.size≤W) (hb : max β.num.size β.den.size≤W) :
    (targetRun R β).2 ≤ 6*(3*W+2)^2 := by
  obtain ⟨hrn,hrd⟩ := max_le_iff.mp hr
  obtain ⟨hbn,hbd⟩ := max_le_iff.mp hb
  have x (x : ℕ) (h : x.size≤W) : x ≤ 2^W := (Nat.lt_size_self x).le.trans (Nat.pow_le_pow_right (by decide) h)
  have hg : 20008 ≤ 2^W := (show 20008≤2^15 by decide).trans (Nat.pow_le_pow_right (by decide) hw)
  have prod {x y i j : ℕ} (hx : x≤2^i) (hy : y≤2^j) : x*y ≤ 2^(i+j) :=
    (Nat.mul_le_mul hx hy).trans_eq (pow_add ..).symm
  have lift {x i : ℕ} (hx : x≤2^i) (hi : i≤3*W) : x≤2^(3*W) := hx.trans (Nat.pow_le_pow_right (by decide) hi)
  have h₁ := ChargedExp.schoolbook_le (lift hg (by omega)) (lift (x _ hrn) (by omega))
  have h₂ := ChargedExp.schoolbook_le (lift (prod hg (x _ hrn)) (by omega)) (lift (x _ hbd) (by omega))
  have h₃ := ChargedExp.schoolbook_le (lift (x _ hrd) (by omega)) (lift (x _ hbn) (by omega))
  have h₄ := ChargedExp.schoolbook_le (lift (prod (prod hg (x _ hrn)) (x _ hbd)) (by omega))
    (lift (prod (x _ hrd) (x _ hbn)) (by omega))
  change ChargedExp.schoolbook 20008 R.num+_+_+3*_ ≤ _
  omega

/-- The returned paid ratio, ceiling target and address cap use only the
published extrema and the original query/reference. -/
def setupRun (P : Structure) (n : ℕ) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) : (NatRatio × ℕ × ℕ) × ℕ :=
  let run := List.ofFn fun h => paidHeaderRun (q h) ref lo hi
  let R := ratioScan (run.map fun t => ratioFields t.1.1 t.1.2)
  let K := targetRun R.1 P.β
  ((R.1,K.1,4*K.1+3*n.size), (run.map Prod.snd).sum+R.2+K.2+40*(base P+addressWidth n)^2)

private theorem bound_setup_steps (H B s t : ℕ) (hH : 1≤H) (hB : 1000≤B)
    (hs : s≤H*(3*(2*B+2)^2)) (ht : t≤6*(3*B+2)^2) :
    s+t ≤ H*(100*B^3) := by
  have h2 : 2*B+2 ≤ 3*B := by omega
  have h3 : 3*B+2 ≤ 4*B := by omega
  have hS := hs.trans (Nat.mul_le_mul_left H (Nat.mul_le_mul_left 3 (Nat.pow_le_pow_left h2 2)))
  have hT := ht.trans (Nat.mul_le_mul_left 6 (Nat.pow_le_pow_left h3 2))
  have hT' := hT.trans (Nat.le_mul_of_pos_left _ hH)
  have num : 3*(3*B)^2+6*(4*B)^2 ≤ 100*B^3 := by
    have h := Nat.mul_le_mul_right (B^2) (show 123≤100*B by omega)
    nlinarith only [h]
  exact (Nat.add_le_add hS hT').trans ((Nat.mul_add ..).symm.le.trans (Nat.mul_le_mul_left H num))

theorem setupRun_spec (P : Structure) (n : ℕ) (hh : 0<P.heads) (hd : 0<P.keyDim)
    (hb : 0<P.β.den) (hp : 0<P.β.num) (q : Fin P.heads → ChargedScores.Key P.keyDim)
    (ref lo hi : ChargedScores.Key P.keyDim) :
    let run := setupRun P n q ref lo hi
    let R := Finset.univ.sup' (show (Finset.univ : Finset (Fin P.heads)).Nonempty from ⟨⟨0,hh⟩,by simp⟩)
      (fun h => (ChargedScores.endpoints (q h) ref lo hi).2/(ChargedScores.endpoints (q h) ref lo hi).1)
    run.1.1.value = R ∧ run.1.2.1 = ⌈8*(1+(ChargedReader.accuracyRadius^2)⁻¹)*R/P.β.value⌉₊ ∧
    run.1.2.2 = addressCap n run.1.2.1 ∧ run.2 ≤ setupTariff P n := by
  let I := fun h => paidHeaderRun (q h) ref lo hi
  let codes := fun h => ratioFields (I h).1.1 (I h).1.2
  let rows := (List.ofFn I).map fun t => ratioFields t.1.1 t.1.2
  let M := (ratioScan rows).1
  let cost := (ratioScan rows).2
  let value := fun h => (ChargedScores.endpoints (q h) ref lo hi).2/(ChargedScores.endpoints (q h) ref lo hi).1
  let hne : (Finset.univ : Finset (Fin P.heads)).Nonempty := ⟨⟨0,hh⟩,by simp⟩
  let R := Finset.univ.sup' hne value
  have hel (a : NatRatio) : a ∈ rows ↔ ∃ h, codes h = a := by simp [rows,codes,List.mem_ofFn]
  have hcode (h : Fin P.heads) := ratioFields_spec P.keyDim hd (q h) ref lo hi
  have hw : 4*scoreCap P+7 ≤ base P := by unfold base; omega
  have hB : 1000≤base P := by unfold base; omega
  have hall (a : NatRatio) (ha : a ∈ rows) : 0<a.den ∧ max a.num.size a.den.size ≤ base P := by
    obtain ⟨i,rfl⟩ := (hel a).mp ha
    exact ⟨(hcode i).1,(hcode i).2.2.trans hw⟩
  obtain ⟨hmax,hmden,hmsize,hwS⟩ := ratioScan_spec rows (base P) (by omega) hall
  have hup (h : Fin P.heads) : value h ≤ M.value := by
    rw [← (show (codes h).value = value h from (hcode h).2.1)]
    exact ((hmax M.value).mp le_rfl).2 _ ((hel _).mpr ⟨h,rfl⟩)
  have hnon : 0≤R := by
    let i : Fin P.heads := ⟨0,hh⟩
    have h0 : 0≤(codes i).value := by unfold NatRatio.value; positivity
    have he := (show (codes i).value = value i from (hcode i).2.1)
    exact (h0.trans he.le).trans (Finset.le_sup' (f:=value) (Finset.mem_univ i))
  have hM : M.value=R := le_antisymm ((hmax R).mpr ⟨hnon,fun a ha => by
    obtain ⟨i,rfl⟩ := (hel a).mp ha
    exact (hcode i).2.1.le.trans (Finset.le_sup' (f:=value) (Finset.mem_univ i))⟩)
    ((Finset.sup'_le_iff hne value).mpr fun i _ => hup i)
  have htarget := targetRun_value M P.β hmden hb hp
  rw [hM] at htarget
  have hβwidth : max P.β.num.size P.β.den.size ≤ base P := by unfold base; omega
  have hwnd := targetRun_work M P.β (base P) (by omega) hmsize hβwidth
  have hrows : rows.length = P.heads := by simp [rows]
  rw [hrows] at hwS
  have harith := bound_setup_steps P.heads (base P) cost _ hh hB hwS hwnd
  have heval : ((List.ofFn I).map Prod.snd).sum = ∑ h, (I h).2 := by
    rw [List.map_ofFn,List.sum_ofFn]; rfl
  have hhead := fin_cost_le P.heads (fun h => (I h).2) _ (fun h => (paidHeaderRun_spec (q h) ref lo hi).2)
  refine ⟨hM,htarget,?_,?_⟩
  · change 4*_+3*n.size = addressCap n _
    rw [size_eq_addressWidth]; rfl
  · change ((List.ofFn I).map Prod.snd).sum+cost+(targetRun M P.β).2+_ ≤ _
    rw [heval, show (∑ h, (I h).2)+cost+(targetRun M P.β).2 = (∑ h, (I h).2)+(cost+(targetRun M P.β).2) by ac_rfl]
    exact Nat.add_le_add_right ((Nat.add_le_add hhead harith).trans_eq (Nat.mul_add ..).symm) _

end KVReads.SharedMarks.ChargedFixedTariffs
