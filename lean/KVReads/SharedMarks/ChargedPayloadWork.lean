module

public import KVReads.SharedMarks.ChargedScores
public import KVReads.SharedMarks.ChargedAccuracyWords
public import KVReads.SharedMarks.ChargedGrid

/-! Common-denominator arithmetic over the rows that are actually accumulated,
followed by finite binary32 search on integer cross-products. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadWork
open KVReads.Moments.Parity (FiniteBF16)
open ChargedWords (Word magnitudeCount ticks)
open ChargedExp (schoolbook)
open ChargedScores (units)

set_option exponentiation.threshold 1024

/-- A pre-shifted absolute numerator represents X·2^149, the fixed conversion
to units of the least FP32 subnormal. -/
def intTest (X D k : ℕ) : Bool := decide (k < magnitudeCount ∧ ticks k * D ≤ X)

def intLow (X D k : ℕ) : Bool :=
  let mid := (ticks k + ticks (k+1))*D
  decide (2*X < mid ∨ (2*X = mid ∧ k%2 = 0))

private theorem intTest_eq (X D k : ℕ) (hD : 0 < D) :
    intTest (X*2^149) D k = ChargedWords.admissible ((X:ℚ)/D) k := by
  have h : ticks k * D ≤ X*2^149 ↔ (ChargedWords.magnitude k:ℚ) ≤ (X:ℚ)/D := by
    rw [ChargedWords.magnitude, div_le_div_iff₀ (by positivity) (by positivity)]
    norm_cast
  simp only [intTest, ChargedWords.admissible, h]

private theorem intLow_eq (X D k : ℕ) (hD : 0 < D) :
    intLow (X*2^149) D k = ChargedWords.lowAt ((X:ℚ)/D) k := by
  have h1 : 2*(X*2^149) < (ticks k+ticks (k+1))*D ↔ 2*((X:ℚ)/D) <
      ChargedWords.magnitude k + ChargedWords.magnitude (k+1) := by
    rw [ChargedWords.magnitude, ChargedWords.magnitude, ← add_div,
      ← mul_div_assoc, div_lt_div_iff₀ (by positivity) (by positivity), mul_assoc]; norm_cast
  have h2 : 2*(X*2^149) = (ticks k+ticks (k+1))*D ↔ 2*((X:ℚ)/D) =
      ChargedWords.magnitude k + ChargedWords.magnitude (k+1) := by
    rw [ChargedWords.magnitude, ChargedWords.magnitude, ← add_div,
      ← mul_div_assoc, div_eq_div_iff (by positivity) (by positivity), mul_assoc]; norm_cast
  simp only [intLow, ChargedWords.lowAt, h1, h2]

/-- Trace exactly the midpoint tests used by the fixed-depth binary search. -/
def search (test : ℕ → Bool) : ℕ → ℕ → ℕ → ℕ × List ℕ
  | 0, lo, _ => (lo,[])
  | fuel+1, lo, hi =>
    if hi ≤ lo+1 then (lo,[]) else
      let k := (lo+hi)/2
      let next := if test k then search test fuel k hi else search test fuel lo k
      (next.1, k :: next.2)

private theorem search_spec (test : ℕ → Bool) (fuel lo hi : ℕ) (h : lo ≤ hi) :
    (search test fuel lo hi).1 = ChargedWords.bisect test fuel lo hi ∧
    (search test fuel lo hi).1 ≤ hi ∧ (search test fuel lo hi).2.length ≤ fuel ∧
    ∀ k ∈ (search test fuel lo hi).2, k ≤ hi := by
  induction fuel generalizing lo hi with
  | zero => simp [search, ChargedWords.bisect, h]
  | succ fuel ih =>
    by_cases hx : hi ≤ lo+1
    · simp [search, ChargedWords.bisect, hx, h]
    · let m := (lo+hi)/2
      have hl : lo ≤ m := by dsimp [m]; omega
      have hh : m ≤ hi := by dsimp [m]; omega
      by_cases hb : test m = true
      · obtain ⟨h₁,h₂,h₃,h₄⟩ := ih m hi hh
        simpa [search, ChargedWords.bisect, hx, ← show m=(lo+hi)/2 from rfl, hb, hh] using
          ⟨h₁,h₂,h₃,h₄⟩
      · obtain ⟨h₁,h₂,h₃,h₄⟩ := ih lo m hl
        simp only [search, ChargedWords.bisect, hx, ← show m=(lo+hi)/2 from rfl, hb, ↓reduceIte]
        exact ⟨h₁,h₂.trans hh,Nat.succ_le_succ h₃, fun k hk =>
          (List.mem_cons.mp hk).elim (fun e => e ▸ hh) (fun q => (h₄ _ q).trans hh)⟩

/-- A fixed-width schoolbook comparison includes the bitfield split, the
dyadic shift, its cross-product and the address update. The final allowance
covers the sign, the optional upper word, and the midpoint tie comparison. -/
def roundRatio (z : ℤ) (D : ℕ) : Word × ℕ :=
  let X := z.natAbs * 2^149
  let result := search (intTest X D) 31 0 magnitudeCount
  let k := result.1
  let j := if k+1 < magnitudeCount ∧ intLow X D k = false then k+1 else k
  let width := max z.natAbs.size D.size + 300
  (⟨decide (z < 0 ∧ j ≠ 0), ⟨j % magnitudeCount, Nat.mod_lt _ (by decide)⟩⟩,
    (12*result.2.length + 30)*(width+2)^2)

theorem roundRatio_word (z : ℤ) {D : ℕ} (hD : 0 < D) :
    (roundRatio z D).1 = ChargedWords.roundRat ((z:ℚ)/D) := by
  let y : ℚ := (z:ℚ)/D
  have ht : |y| = (z.natAbs:ℚ)/D := by
    simp only [y, abs_div, abs_of_nonneg (Nat.cast_nonneg D : (0:ℚ) ≤ D)]
    rw [← Int.cast_abs, ← Int.natCast_natAbs, Int.cast_natCast]
  have hp : intTest (z.natAbs*2^149) D = ChargedWords.admissible |y| := by
    funext k; rw [ht]; exact intTest_eq _ _ _ hD
  have hlow : (search (intTest (z.natAbs*2^149) D) 31 0 magnitudeCount).1 = ChargedWords.lower |y| := by
    rw [(search_spec _ _ _ _ (Nat.zero_le _)).1, hp]; rfl
  have hchoose : (if ChargedWords.lower |y| + 1 < magnitudeCount ∧
      intLow (z.natAbs*2^149) D (ChargedWords.lower |y|) = false
      then ChargedWords.lower |y|+1 else ChargedWords.lower |y|) = ChargedWords.chosen |y| := by
    rw [intLow_eq _ _ _ hD, ← ht]; rfl
  have hsign : y < 0 ↔ z < 0 := by
    dsimp only [y]
    rw [div_lt_iff₀ (by positivity), zero_mul]
    norm_cast
  change (roundRatio z D).1 = ChargedWords.roundRat y
  simp only [roundRatio, hlow, hchoose, ChargedWords.roundRat, ChargedWords.roundWord, hsign,
    Nat.mod_eq_of_lt (ChargedWords.chosen_lt (abs_nonneg y))]

theorem roundRatio_work (z : ℤ) (D : ℕ) (B : ℕ) (hz : z.natAbs ≤ 2^B) (hD : D ≤ 2^B) :
    (roundRatio z D).2 ≤ 402*(B+303)^2 := by
  have h := (search_spec (intTest (z.natAbs*2^149) D) 31 0 magnitudeCount (by decide)).2.2.1
  have hpow : (2:ℕ)^B < 2^(B+1) := Nat.pow_lt_pow_right (by decide) (by omega)
  have hlen := max_le (Nat.size_le.mpr (hz.trans_lt hpow)) (Nat.size_le.mpr (hD.trans_lt hpow))
  change (12*_+30)*(max z.natAbs.size D.size+300+2)^2 ≤ _
  exact Nat.mul_le_mul (by omega) (Nat.pow_le_pow_left (by omega) _)

/-- Every exact product in each charged comparison fits the advertised width.
The final permitted rank includes the upper endpoint of the last interval. -/
theorem roundRatio_operands (X D B k : ℕ) (hx : X ≤ 2^B) (hd : D ≤ 2^B) (hk : k < magnitudeCount) :
    X*2^149 ≤ 2^(B+300) ∧ 2*(X*2^149) ≤ 2^(B+300) ∧
    (ticks k + ticks (k+1))*D ≤ 2^(B+300) := by
  have hbound : ticks magnitudeCount ≤ 2^278 := by norm_num [ticks,magnitudeCount,ChargedWords.fractions]
  have h0 := (ChargedWords.ticks_strictMono.monotone hk.le).trans hbound
  have h1 : ticks (k+1) ≤ 2^278 := (ChargedWords.ticks_strictMono.monotone hk).trans hbound
  have hs : ticks k+ticks (k+1) ≤ 2^300 := by omega
  rw [pow_add]
  constructor
  · exact Nat.mul_le_mul hx (by decide)
  constructor
  · calc
      _ = X*(2*2^149) := by ring
      _ ≤ _ := Nat.mul_le_mul hx (by decide)
  · rw [mul_comm]
    exact Nat.mul_le_mul hd hs

theorem units_bound (x : FiniteBF16) : (units x).natAbs ≤ 2^261 := by
  have h := (ChargedWords.bf16_range x).1
  rw [ChargedScores.units_exact] at h
  push_cast at h
  rw [abs_div, abs_of_pos (by positivity : (0:ℝ)<2^133)] at h
  have ht := (div_le_iff₀ (by positivity)).mp h
  have hv : (ChargedWords.bfMax:ℝ) * 2^133 ≤ 2^261 := by norm_num [ChargedWords.bfMax]
  have hi : |units x| ≤ (2:ℤ)^261 := by exact_mod_cast ht.trans hv
  rw [← Int.natCast_natAbs] at hi
  exact_mod_cast hi

structure Reduction where
  total : ℕ
  numerator : ℤ
  work : ℕ
  deriving DecidableEq, Repr

variable {ι κ : Type*}

/-- Run common-denominator reductions over precisely the supplied address list.
The integer numerator counts products in BF16 units; its denominator is
the total integer weight times 2^133. -/
def reduce (w : ι → ℕ) (v : ι → FiniteBF16) : List ι → Reduction
  | [] => ⟨0,0,0⟩
  | i :: is =>
    let s := reduce w v is
    let u := units (v i)
    let a := w i
    let p := (a:ℤ)*u
    ⟨a+s.total,p+s.numerator,s.work + schoolbook a u.natAbs +
      schoolbook p.natAbs s.numerator.natAbs + schoolbook a s.total + 10*263^2⟩

theorem reduce_sums [DecidableEq ι] (w : ι → ℕ) (v : ι → FiniteBF16) (rows : List ι) (hn : rows.Nodup) :
    (reduce w v rows).total = ∑ i ∈ rows.toFinset, w i ∧
    (reduce w v rows).numerator = ∑ i ∈ rows.toFinset, (w i:ℤ)*units (v i) := by
  induction rows with
  | nil => simp [reduce]
  | cons i is ih =>
    obtain ⟨hnot,hno⟩ := List.nodup_cons.mp hn
    simpa [reduce, List.toFinset_cons, hnot] using And.intro (congrArg (w i + ·) (ih hno).1)
      (congrArg ((w i:ℤ)*units (v i)+ ·) (ih hno).2)

theorem reduce_bounds (w : ι → ℕ) (v : ι → FiniteBF16) (rows : List ι) (b : ℕ)
    (hw : ∀ i ∈ rows, w i ≤ 2^b) :
    (reduce w v rows).total ≤ rows.length*2^b ∧
    (reduce w v rows).numerator.natAbs ≤ rows.length*(2^b*2^261) := by
  induction rows with
  | nil => simp [reduce]
  | cons i is ih =>
    obtain ⟨ht,hn⟩ := ih (fun j hj => hw j (by simp [hj]))
    have ha := hw i (by simp)
    have hp : ((w i:ℤ)*units (v i)).natAbs ≤ 2^b*2^261 := by
      rw [Int.natAbs_mul, Int.natAbs_natCast]; exact Nat.mul_le_mul ha (units_bound _)
    simp only [reduce,List.length_cons,Nat.succ_mul]
    exact ⟨(Nat.add_le_add ha ht).trans_eq (Nat.add_comm ..),
      ((Int.natAbs_add_le ..).trans (Nat.add_le_add hp hn)).trans_eq (Nat.add_comm ..)⟩

theorem reduce_work (w : ι → ℕ) (v : ι → FiniteBF16) (rows : List ι) (b : ℕ)
    (hw : ∀ i ∈ rows, w i ≤ 2^b) :
    (reduce w v rows).work ≤ 13*rows.length*(rows.length.size+b+263)^2 := by
  induction rows with
  | nil => simp [reduce]
  | cons i is ih =>
    let W := (i::is).length.size+b+261
    have hwt (j) (hj : j ∈ is) := hw j (List.mem_cons_of_mem i hj)
    obtain ⟨ht,hn⟩ := reduce_bounds w v is b hwt
    have hp : 2^b*2^261 ≤ 2^W := by rw [← pow_add]; exact Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
    have ha := hw i (by simp)
    have hsize : is.length.size ≤ (i::is).length.size := Nat.size_le_size (by simp)
    have hl : is.length ≤ 2^(i::is).length.size := (Nat.lt_size_self _).le.trans (Nat.pow_le_pow_right (by decide) hsize)
    have hu : (units (v i)).natAbs ≤ 2^W := (units_bound _).trans (Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega))
    have hA : w i ≤ 2^W := ha.trans (Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega))
    have hN : (reduce w v is).numerator.natAbs ≤ 2^W := hn.trans <| calc
      _ ≤ 2^(i::is).length.size * (2^b*2^261) := Nat.mul_le_mul_right _ hl
      _ = _ := by dsimp [W]; simp [pow_add, mul_assoc]
    have hT : (reduce w v is).total ≤ 2^W := ht.trans <| calc
      _ ≤ 2^(i::is).length.size * 2^b := Nat.mul_le_mul_right _ hl
      _ ≤ _ := by rw [← pow_add]; exact Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
    have hP : ((w i:ℤ)*units (v i)).natAbs ≤ 2^W := by
      rw [Int.natAbs_mul, Int.natAbs_natCast]; exact (Nat.mul_le_mul ha (units_bound _)).trans hp
    have h1 := ChargedExp.schoolbook_le hA hu
    have h2 := ChargedExp.schoolbook_le hP hN
    have h3 := ChargedExp.schoolbook_le hA hT
    have h4 : 263^2 ≤ (W+2)^2 := Nat.pow_le_pow_left (by dsimp [W]; omega) _
    have hprev : (reduce w v is).work ≤ 13*is.length*(W+2)^2 := (ih hwt).trans
      (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (show is.length.size+b+263 ≤ (i::is).length.size+b+261+2 by omega) _))
    change (reduce w v is).work+_+_+_+10*263^2 ≤ 13*(is.length+1)*(W+2)^2
    nlinarith only [hprev,h1,h2,h3,h4]


def clipInteger (z : ℤ) (D : ℕ) : ℤ :=
  let cap : ℤ := (ChargedScores.bfCap:ℤ)*D
  max (-cap) (min cap z)

theorem clipInteger_value (z : ℤ) {D : ℕ} (hD : 0 < D) :
    (clipInteger z D : ℚ) / D = ChargedWords.clipRat ((z:ℚ)/D) := by
  have hd : (D:ℚ) ≠ 0 := by exact_mod_cast hD.ne'
  simp only [clipInteger, Int.cast_max, Int.cast_min, Int.cast_neg, Int.cast_mul,
    Int.cast_natCast, ← max_div_div_right (Nat.cast_nonneg D : (0:ℚ)≤D),
    ← min_div_div_right (Nat.cast_nonneg D : (0:ℚ)≤D), neg_div, mul_div_cancel_right₀ _ hd]
  norm_num [ChargedWords.clipRat, ChargedWords.bfMax, ChargedScores.bfCap]

private theorem clipInteger_abs (z : ℤ) (D : ℕ) : (clipInteger z D).natAbs ≤ z.natAbs := by
  have hcap : (0:ℤ) ≤ (ChargedScores.bfCap:ℤ)*D := by positivity
  have h : |clipInteger z D| ≤ |z| := by
    dsimp only [clipInteger]
    rw [abs_le]
    have h1 := neg_abs_le z
    have h2 := le_abs_self z
    have h3 := abs_nonneg z
    omega
  rwa [← Int.natCast_natAbs, ← Int.natCast_natAbs, Int.ofNat_le] at h

def coordinateRun (clip : Bool) (w : ι → ℕ) (v : ι → FiniteBF16) (rows : List ι) : Word × ℕ :=
  let s := reduce w v rows
  let D := s.total*2^133
  let z := if clip then clipInteger s.numerator D else s.numerator
  let result := roundRatio z D
  (result.1, s.work + result.2 + 8*(max s.numerator.natAbs.size D.size+303)^2)

theorem coordinateRun_work (clip : Bool) (w : ι → ℕ) (v : ι → FiniteBF16) (rows : List ι)
    (b : ℕ) (hw : ∀ i ∈ rows, w i ≤ 2^b) :
    (coordinateRun clip w v rows).2 ≤ (13*rows.length+410)*(rows.length.size+b+565)^2 := by
  let s := reduce w v rows
  let D := s.total*2^133
  let B := rows.length.size+b+261
  have hl : rows.length ≤ 2^rows.length.size := (Nat.lt_size_self _).le
  obtain ⟨ht,hn⟩ := reduce_bounds w v rows b hw
  have hN : s.numerator.natAbs ≤ 2^B := hn.trans <| calc
    _ ≤ 2^rows.length.size*(2^b*2^261) := Nat.mul_le_mul_right _ hl
    _ = _ := by dsimp [B]; simp [pow_add, mul_assoc]
  have hD : D ≤ 2^B := calc
    _ ≤ (rows.length*2^b)*2^133 := Nat.mul_le_mul_right _ ht
    _ ≤ (2^rows.length.size*2^b)*2^261 :=
      Nat.mul_le_mul (Nat.mul_le_mul_right _ hl) (by decide)
    _ = _ := by dsimp [B]; simp [pow_add]
  have hz : (if clip then clipInteger s.numerator D else s.numerator).natAbs ≤ 2^B := by
    cases clip <;> simp only [Bool.false_eq_true, ↓reduceIte]
    · exact hN
    · exact (clipInteger_abs _ _).trans hN
  have hr := roundRatio_work _ D B hz hD
  have hl' : (2:ℕ)^B < 2^(B+1) := Nat.pow_lt_pow_right (by decide) (by omega)
  have hm := max_le (Nat.size_le.mpr (hN.trans_lt hl')) (Nat.size_le.mpr (hD.trans_lt hl'))
  have hO : (max s.numerator.natAbs.size D.size+303)^2 ≤ (B+304)^2 := Nat.pow_le_pow_left (by omega) _
  have hP : (reduce w v rows).work ≤ 13*rows.length*(B+304)^2 :=
    (reduce_work w v rows b hw).trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by dsimp [B]; omega) _))
  have hR := hr.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (show B+303 ≤ B+304 by omega) 2))
  change (reduce w v rows).work+_+8*(max s.numerator.natAbs.size D.size+303)^2 ≤
    (13*rows.length+410)*(B+304)^2
  nlinarith only [hR,hO,hP]

/-- Common-denominator reductions agree with the rational mathematical mean.
Unlisted addresses can be omitted whenever their coefficient is zero. -/
private theorem coordinate_ratio [DecidableEq ι] [Fintype ι] (w : ι → ℕ) (q : ι → ℚ)
    (v : ι → κ → FiniteBF16) (j : κ) (rows : List ι) (hn : rows.Nodup) (scale : ℕ)
    (hscale : 0 < scale) (hm : ∀ i ∈ rows, q i = (w i:ℚ)/scale)
    (hout : ∀ i, i ∉ rows → q i = 0) (ht : 0 < (reduce w (fun i => v i j) rows).total) :
    let s := reduce w (fun i => v i j) rows
    (s.numerator:ℚ)/(s.total*2^133:ℕ) = ChargedWords.rationalMean q v j := by
  let s := reduce w (fun i => v i j) rows
  let A := rows.toFinset
  have hh := reduce_sums w (fun i => v i j) rows hn
  have hscl : (scale:ℚ) ≠ 0 := by exact_mod_cast hscale.ne'
  have htot : (s.total:ℚ) ≠ 0 := by exact_mod_cast ht.ne'
  have h0 : ∑ i, q i = ∑ i ∈ A, q i := (Finset.sum_subset (Finset.subset_univ _) (by
    intro i _ hi; exact hout i (by simpa [A] using hi))).symm
  have h1 : (∑ i, q i*(v i j).toRat) = ∑ i ∈ A, q i*(v i j).toRat :=
    (Finset.sum_subset (Finset.subset_univ _) (by intro i _ hi; rw [hout i (by simpa [A] using hi), zero_mul])).symm
  have hq : (∑ i, q i) = (s.total:ℚ)/scale := by
    rw [h0, show s.total = _ from hh.1, Nat.cast_sum, Finset.sum_div]
    exact Finset.sum_congr rfl fun i hi => hm i (by simpa [A] using hi)
  have hnum : (∑ i, q i*(v i j).toRat) = (s.numerator:ℚ)/((scale:ℚ)*2^133) := by
    rw [h1, show s.numerator = _ from hh.2, Int.cast_sum, Finset.sum_div]
    refine Finset.sum_congr rfl fun i hi => ?_
    rw [hm i (by simpa [A] using hi), ChargedScores.units_exact, Int.cast_mul, Int.cast_natCast]
    ring
  change (s.numerator:ℚ)/(s.total*2^133:ℕ) = _
  rw [ChargedWords.rationalMean,hnum,hq]
  push_cast
  field_simp
  norm_num

def hitRows (hits : List ι) : List (Option ι) := none :: hits.map some

def sparseRun (a b : ℕ) (hits : List ι) (v : Option ι → κ → FiniteBF16) (j : κ) : Word × ℕ :=
  coordinateRun false (fun i : Option ι => i.elim b (fun _ => a)) (fun i => v i j) (hitRows hits)

attribute [local irreducible] roundRatio ChargedWords.roundRat

theorem sparseRun_spec [DecidableEq ι] [Fintype ι] (a b : ℕ) (hb : 0 < b) (hits : List ι)
    (hn : hits.Nodup) (v : Option ι → κ → FiniteBF16) (j : κ) :
    (sparseRun a b hits v j).1 = ChargedAccuracy.sparseWords ((a:ℚ)/b) hits.toFinset v j ∧
    (sparseRun a b hits v j).2 ≤ (13*(hits.length+1)+410)*
      ((hits.length+1).size+max a.size b.size+565)^2 := by
  let rows := hitRows hits
  let w := fun i : Option ι => i.elim b (fun _ => a)
  let s := reduce w (fun i => v i j) rows
  let q := ChargedAccuracy.rationalHT ((a:ℚ)/b) hits.toFinset
  have hrows : rows.Nodup := by simp [rows, hitRows, hn.map (Option.some_injective ι)]
  have ht : 0 < s.total := by change 0 < b+_; omega
  have hm (i : Option ι) (hi : i ∈ rows) : q i = (w i:ℚ)/b := by
    cases i with
    | none => simp [q,w,ChargedAccuracy.rationalHT,ChargedAccuracy.extendWeights,hb.ne']
    | some i =>
      have h : i ∈ hits := by simpa [rows,hitRows] using hi
      simp [q,w,ChargedAccuracy.rationalHT,ChargedAccuracy.extendWeights,h]
  have ho (i : Option ι) (hi : i ∉ rows) : q i = 0 := by
    cases i with
    | none => simp [rows,hitRows] at hi
    | some i =>
      have h : i ∉ hits := by simpa [rows,hitRows] using hi
      simp [q, ChargedAccuracy.rationalHT, ChargedAccuracy.extendWeights, h]
  have hr := coordinate_ratio w q v j rows hrows b hb hm ho ht
  constructor
  · simp only [sparseRun, coordinateRun, Bool.false_eq_true, ↓reduceIte]
    refine (roundRatio_word s.numerator (D := s.total*2^133) (Nat.mul_pos ht (by positivity))).trans ?_
    apply congrArg ChargedWords.roundRat
    exact hr.trans (congrFun (ChargedAccuracy.sparseMean_eq_rationalMean ((a:ℚ)/b) hits.toFinset v) j).symm
  · have h := coordinateRun_work false w (fun i => v i j) rows (max a.size b.size) (by
      intro i hi
      cases i with
      | none => exact (Nat.lt_size_self b).le.trans (Nat.pow_le_pow_right (by decide) (le_max_right ..))
      | some i => exact (Nat.lt_size_self a).le.trans (Nat.pow_le_pow_right (by decide) (le_max_left ..)))
    simpa only [sparseRun, rows, hitRows, List.length_cons, List.length_map, w] using h

def denseRun (w : ι → ℕ) (v : ι → κ → FiniteBF16) (rows : List ι) (j : κ) : Word × ℕ :=
  coordinateRun true w (fun i => v i j) rows

theorem denseRun_spec [DecidableEq ι] [Fintype ι] [Nonempty ι] (w : ι → ℕ) (q : ι → ℚ)
    (v : ι → κ → FiniteBF16) (rows : List ι) (hn : rows.Nodup) (hrows : ∀ i, i ∈ rows)
    (f b : ℕ) (hq : ∀ i, q i = (w i:ℚ)/2^f) (hp : ∀ i, 0 < w i)
    (hw : ∀ i, w i ≤ 2^b) (j : κ) :
    (denseRun w v rows j).1 = ChargedWords.denseWords q v j ∧
    (denseRun w v rows j).2 ≤ (13*rows.length+410)*(rows.length.size+b+565)^2 := by
  let s := reduce w (fun i => v i j) rows
  have hfull : rows.toFinset = Finset.univ := by ext i; simp [hrows]
  have ht : 0 < s.total := by
    rw [show s.total = _ from (reduce_sums w (fun i => v i j) _ hn).1, hfull]
    exact Finset.sum_pos (fun i _ => hp i) Finset.univ_nonempty
  have hD := Nat.mul_pos ht (by positivity : 0 < 2^133)
  have hr := coordinate_ratio w q v j rows hn (2^f) (by positivity)
    (fun i _ => by simpa using hq i) (fun i hi => (hi (hrows i)).elim) ht
  constructor
  · simp only [denseRun,coordinateRun,↓reduceIte]
    refine (roundRatio_word _ hD).trans ?_
    apply congrArg ChargedWords.roundRat
    rw [clipInteger_value _ hD, hr]
  · exact coordinateRun_work _ _ _ _ _ fun i _ => hw i


private theorem enclosure_code (c : ChargedExp.Dyadic) (d C r : ℕ) (hd : 0 < d)
    (hC : |ChargedExp.score c d|+1 ≤ C) :
    let v := ChargedExp.enclosure c d C r
    0 < v.upperNumerator.toNat ∧
      v.upper = (v.upperNumerator.toNat:ℚ)/2^(r+3) ∧
      v.upperNumerator.toNat ≤ 2^(r+3+2*C+1) := by
  let v := ChargedExp.enclosure c d C r
  have hv := ChargedExp.enclosure_sound c d C r hd hC
  have hpos := ChargedExp.enclosure_positive_upper c d C r hd hC
  have hU : 0 < v.upperNumerator := by
    change 0 < (v.upperNumerator:ℚ)/2^(r+3) at hpos
    have h := (lt_div_iff₀ (by positivity)).mp hpos
    simp only [zero_mul] at h
    exact_mod_cast h
  have hupper : v.upper = (v.upperNumerator.toNat:ℚ)/2^(r+3) := by
    change (v.upperNumerator:ℚ)/_ = _
    rw [← Int.cast_natCast, Int.toNat_of_nonneg hU.le]
    rfl
  have he : Real.exp (ChargedExp.score c d) ≤ (2:ℝ)^(2*C) :=
    (Real.exp_le_exp.mpr (by linarith [le_abs_self (ChargedExp.score c d)])).trans (ChargedExp.exp_bound_C C)
  have hw : (v.upper:ℝ) - (v.lower:ℝ) ≤ 1/(2:ℝ)^r := by
    have h := (Rat.cast_le (K := ℝ)).mpr hv.2.2
    push_cast at h
    exact h
  have hlo : (v.lower:ℝ) ≤ Real.exp (ChargedExp.score c d) := hv.1
  have hu : (v.upper:ℝ) ≤ (2:ℝ)^(2*C) * 2 := by
    have hh : (1:ℝ)/2^r ≤ 1 := div_le_one_of_le₀ (one_le_pow₀ (by norm_num)) (by positivity)
    linarith [one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2) (n:=2*C)]
  rw [hupper] at hu
  push_cast at hu
  have hcode := (div_le_iff₀ (by positivity)).mp hu
  have hfin : (v.upperNumerator.toNat:ℝ) ≤ (2:ℝ)^(r+3+2*C+1) := by
    refine hcode.trans_eq ?_; rw [pow_succ, pow_add]; ring
  exact ⟨by change 0 < v.upperNumerator.toNat; omega, hupper, by exact_mod_cast hfin⟩

def denseCode (c : ChargedExp.Dyadic) (d C : ℕ) (a : ℚ) : ℕ :=
  if c.numerator = 0 then 2^(ChargedExp.densePrecision a+3)
  else (ChargedExp.enclosure c d C (ChargedExp.densePrecision a)).upperNumerator.toNat

theorem denseCode_spec (c : ChargedExp.Dyadic) (d C : ℕ) (a : ℚ) (hd : 0 < d)
    (hC : |ChargedExp.score c d|+1 ≤ C) :
    0 < denseCode c d C a ∧
    ChargedExp.denseWeight c d C a = (denseCode c d C a:ℚ)/2^(ChargedExp.densePrecision a+3) ∧
    denseCode c d C a ≤ 2^(ChargedExp.densePrecision a+3+2*C+1) := by
  by_cases hz : c.numerator = 0
  · simp only [denseCode, ChargedExp.denseWeight, hz, ↓reduceIte, Nat.cast_pow, Nat.cast_ofNat,
      div_self (by positivity : (2:ℚ)^(ChargedExp.densePrecision a+3) ≠ 0), true_and]
    exact ⟨by positivity, Nat.pow_le_pow_right (by decide) (by omega)⟩
  · simpa [denseCode, ChargedExp.denseWeight, hz] using
      enclosure_code c d C (ChargedExp.densePrecision a) hd hC

theorem interval_den_width (v : ChargedExp.Interval) : v.lower.den.size ≤ v.fractionalBits+1 := by
  have he : v.lower = Rat.divInt v.lowerNumerator ((2:ℤ)^v.fractionalBits) := by
    simp [ChargedExp.Interval.lower, Rat.divInt_eq_div]
  have hden : v.lower.den ≤ 2^v.fractionalBits := by
    rw [he,Rat.den_divInt]
    simp only [ne_of_gt (by positivity : (0:ℤ)<2^v.fractionalBits), ↓reduceIte,Int.natAbs_pow]
    exact Nat.div_le_self _ _
  exact Nat.size_le.mpr (hden.trans_lt (Nat.pow_lt_pow_right (by decide) (by omega)))

theorem fixed_dense_precision {d : ℕ} (q ref lo hi : ChargedScores.Key d) :
    ChargedExp.densePrecision (ChargedScores.endpoints q ref lo hi).1 ≤ 2*ChargedScores.fixedCap d+15 := by
  let C := ChargedScores.fixedCap d
  let v := ChargedExp.enclosure (ChargedScores.shiftedDot q (ChargedScores.lowKey q lo hi) ref) d C (2*C+1)
  have h := interval_den_width v
  change v.lower.den.size ≤ (2*C+1+3)+1 at h
  change v.lower.den.size+10 ≤ 2*C+15
  omega

/-- The sparse coefficient is an integer numerator shifted up by the grid exponent,
with the paid endpoint's fixed dyadic denominator. -/
def sparseCodes (upper : ChargedExp.Interval) (n K J j : ℕ) : ℕ × ℕ :=
  (upper.upperNumerator.toNat * 2^(ChargedGrid.gridExponent n K+(J-1-j)), 2^upper.fractionalBits)

theorem gridExponent_le_width (n K : ℕ) : ChargedGrid.gridExponent n K ≤ ChargedGrid.addressWidth n :=
  (Nat.log_mono_right (Nat.div_le_self n K)).trans ((Nat.log_le_clog 2 n).trans
    (Nat.clog_mono_right 2 (Nat.le_add_right ..)))

theorem sparseCodes_spec (c : ChargedExp.Dyadic) (d C r n K J j : ℕ) (hd : 0 < d)
    (hC : |ChargedExp.score c d|+1 ≤ C) :
    let v := ChargedExp.enclosure c d C r
    let p := sparseCodes v n K J j
    0 < p.2 ∧ (p.1:ℚ)/p.2 = v.upper / ChargedGrid.cutoff n K J j ∧
      max p.1.size p.2.size ≤ r+2*C+ChargedGrid.addressWidth n+J+6 := by
  let v := ChargedExp.enclosure c d C r
  let g := ChargedGrid.gridExponent n K+(J-1-j)
  let p := sparseCodes v n K J j
  obtain ⟨_, hvalue,hbound⟩ := enclosure_code c d C r hd hC
  have hg : g ≤ ChargedGrid.addressWidth n+J := by dsimp [g]; have := gridExponent_le_width n K; omega
  have hn : p.1 ≤ 2^(r+3+2*C+1+g) := by
    change v.upperNumerator.toNat*2^g ≤ _
    rw [pow_add 2 (r+3+2*C+1) g]; exact Nat.mul_le_mul_right _ hbound
  have hd' : p.2 = 2^(r+3) := rfl
  refine ⟨by change 0<2^(r+3); positivity, ?_, ?_⟩
  · change ((v.upperNumerator.toNat*2^g:ℕ):ℚ)/(2^(r+3):ℕ) = _
    rw [hvalue]
    change _ = (v.upperNumerator.toNat:ℚ)/2^(r+3)/(1/2^g)
    push_cast
    simp [div_eq_mul_inv, mul_assoc, mul_comm]
  · apply max_le
    · apply Nat.size_le.mpr
      exact hn.trans_lt (Nat.pow_lt_pow_right (by decide) (by omega))
    · apply Nat.size_le.mpr
      rw [hd']
      exact Nat.pow_lt_pow_right (by decide) (by omega)


/-- Form each shifted dot product directly in signed BF16 units. The debit
charges three fixed-format decodes, a subtraction, a multiplication and an
accumulator addition at their actual operand lengths. -/
def dotTrace {d : ℕ} (q k ref : ChargedScores.Key d) : List (Fin d) → ℤ × ℕ
  | [] => (0,0)
  | j :: js =>
    let tail := dotTrace q k ref js
    let x := units (q j)
    let y := units (k j)
    let z := units (ref j)
    let p := x * (y-z)
    (p + tail.1, tail.2 + 30*263^2 + schoolbook y.natAbs z.natAbs +
      schoolbook x.natAbs (y-z).natAbs + schoolbook p.natAbs tail.1.natAbs)

private theorem dot_term (x y z : FiniteBF16) :
    (units y - units z).natAbs ≤ 2^262 ∧ (units x * (units y-units z)).natAbs ≤ 2^523 := by
  have hδ : (units y - units z).natAbs ≤ 2^261+2^261 := by
    rw [sub_eq_add_neg]
    exact (Int.natAbs_add_le ..).trans (Nat.add_le_add (units_bound _) (by simpa using units_bound z))
  have hδ' : (units y - units z).natAbs ≤ 2^262 := hδ.trans_eq (by decide)
  exact ⟨hδ', (Int.natAbs_mul ..).trans_le ((Nat.mul_le_mul (units_bound x) hδ').trans_eq (by decide))⟩

theorem dotTrace_spec {d : ℕ} (q k ref : ChargedScores.Key d) (js : List (Fin d)) :
    (dotTrace q k ref js).1 = (js.map fun j => units (q j)*(units (k j)-units (ref j))).sum ∧
    (dotTrace q k ref js).1.natAbs ≤ js.length*2^523 := by
  induction js with
  | nil => simp [dotTrace]
  | cons j js ih =>
    simp only [dotTrace,List.map_cons,List.sum_cons,List.length_cons,Nat.succ_mul]
    exact ⟨congrArg (_+·) ih.1, ((Int.natAbs_add_le ..).trans (Nat.add_le_add
      (dot_term (q j) (k j) (ref j)).2 ih.2)).trans_eq (Nat.add_comm ..)⟩

theorem dotTrace_work {d : ℕ} (q k ref : ChargedScores.Key d) (js : List (Fin d)) (hl : js.length ≤ d) :
    (dotTrace q k ref js).2 ≤ 33*js.length*(d.size+525)^2 := by
  induction js with
  | nil => simp [dotTrace]
  | cons j js ih =>
    have hlen : js.length ≤ d := by simp only [List.length_cons] at hl; omega
    have h := (dotTrace_spec q k ref js).2
    let B := d.size+523
    have hacc : (dotTrace q k ref js).1.natAbs ≤ 2^B := h.trans <| calc
      _ ≤ 2^d.size*2^523 := Nat.mul_le_mul_right _ (hlen.trans (Nat.lt_size_self d).le)
      _ = _ := (pow_add ..).symm
    have hu (x : FiniteBF16) : (units x).natAbs ≤ 2^B :=
      (units_bound _).trans (Nat.pow_le_pow_right (by decide) (by dsimp [B]; omega))
    obtain ⟨hδ,hp⟩ := dot_term (q j) (k j) (ref j)
    have hp' := hp.trans (Nat.pow_le_pow_right (by decide) (show 523 ≤ B by dsimp [B]; omega))
    have hδ' := hδ.trans (Nat.pow_le_pow_right (by decide) (show 262 ≤ B by dsimp [B]; omega))
    have h1 := ChargedExp.schoolbook_le (hu (k j)) (hu (ref j))
    have h2 := ChargedExp.schoolbook_le (hu (q j)) hδ'
    have h3 := ChargedExp.schoolbook_le hp' hacc
    have h4 : 263^2 ≤ (B+2)^2 := Nat.pow_le_pow_left (by dsimp [B]; omega) _
    have hprev := ih hlen
    change (dotTrace q k ref js).2+30*263^2+_+_+_ ≤ 33*(js.length+1)*(B+2)^2
    change (dotTrace q k ref js).2 ≤ 33*js.length*(B+2)^2 at hprev
    nlinarith only [h1,h2,h3,h4,hprev]

def dotRun {d : ℕ} (q k ref : ChargedScores.Key d) : ChargedExp.Dyadic × ℕ :=
  let h := dotTrace q k ref (List.finRange d)
  (⟨h.1,266⟩,h.2)

theorem dotRun_spec {d : ℕ} (q k ref : ChargedScores.Key d) :
    (dotRun q k ref).1 = ChargedScores.shiftedDot q k ref ∧
      (dotRun q k ref).2 ≤ 33*d*(d.size+525)^2 := by
  constructor
  · apply congrArg (fun z => ChargedExp.Dyadic.mk z 266)
    refine (dotTrace_spec q k ref _).1.trans ?_
    rw [← List.ofFn_eq_map,List.sum_ofFn]
  · simpa [dotRun] using dotTrace_work q k ref (List.finRange d) (by simp)

/-- The actual sparse endpoint/cutoff coefficient from the paid extrema. -/
theorem sparseHeaderRun_spec [DecidableEq ι] [Fintype ι] {d : ℕ} (hd : 0<d)
    (q ref lo hi : ChargedScores.Key d) (n K J level : ℕ)
    (hits : List ι) (hn : hits.Nodup) (v : Option ι → κ → FiniteBF16) (j : κ) :
    let C := ChargedScores.fixedCap d
    let u := ChargedExp.enclosure (ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref) d C (2*C+1)
    let p := sparseCodes u n K J level
    (sparseRun p.1 p.2 hits v j).1 =
      ChargedAccuracy.sparseWords ((ChargedScores.endpoints q ref lo hi).2 /
        ChargedGrid.cutoff n K J level) hits.toFinset v j ∧
      (sparseRun p.1 p.2 hits v j).2 ≤ (13*(hits.length+1)+410)*
        ((hits.length+1).size+(4*C+ChargedGrid.addressWidth n+J+7)+565)^2 := by
  let C := ChargedScores.fixedCap d
  let c := ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref
  let u := ChargedExp.enclosure c d C (2*C+1)
  let p := sparseCodes u n K J level
  obtain ⟨hD,hv,hb⟩ := sparseCodes_spec c d C (2*C+1) n K J level hd
    (ChargedScores.fixedCap_spec hd q (ChargedScores.highKey q lo hi) ref)
  obtain ⟨hword,hwork⟩ := sparseRun_spec p.1 p.2 hD hits hn v j
  change (sparseRun p.1 p.2 hits v j).1 = _ ∧ (sparseRun p.1 p.2 hits v j).2 ≤ _
  refine ⟨hword.trans (congrArg (fun t => ChargedAccuracy.sparseWords t hits.toFinset v j) hv), hwork.trans ?_⟩
  apply Nat.mul_le_mul_left
  apply Nat.pow_le_pow_left
  change max p.1.size p.2.size ≤ 2*C+1+2*C+ChargedGrid.addressWidth n+J+6 at hb
  change (hits.length+1).size+max p.1.size p.2.size+565 ≤
    (hits.length+1).size+(4*C+ChargedGrid.addressWidth n+J+7)+565
  omega


/-- Evaluate one dense coefficient from a raw query, key and reference. The
zero-shift branch emits the exactly shared code for one. -/
def codeRun {d : ℕ} (q k ref : ChargedScores.Key d) (a : ℚ) : ℕ × ℕ :=
  let C := ChargedScores.fixedCap d
  let r := ChargedExp.densePrecision a
  let h := dotRun q k ref
  let extra := 8*(r+2*C+d.size+532)^2
  if h.1.numerator = 0 then (2^(r+3), h.2+extra)
  else
    let v := ChargedExp.enclosureRun h.1 d C r
    (v.1.upperNumerator.toNat, h.2+v.2+extra)

def rowBudget (d r : ℕ) : ℕ := 33*d*(d.size+525)^2 +
  640*(ChargedScores.formatSetup d+r)^5 + 8*(r+2*ChargedScores.fixedCap d+d.size+532)^2

theorem codeRun_spec {d : ℕ} (q k ref : ChargedScores.Key d) (a : ℚ) :
    (codeRun q k ref a).1 = denseCode (ChargedScores.shiftedDot q k ref) d (ChargedScores.fixedCap d) a ∧
      (codeRun q k ref a).2 ≤ rowBudget d (ChargedExp.densePrecision a) := by
  let r := ChargedExp.densePrecision a
  obtain ⟨hv, hw⟩ := dotRun_spec q k ref
  have he := ChargedScores.shiftedDot_work q k ref r
  by_cases hz : (ChargedScores.shiftedDot q k ref).numerator = 0
  · refine ⟨by simp [codeRun,hv,hz,denseCode], ?_⟩
    simp only [codeRun,hv,hz,↓reduceIte, rowBudget]
    omega
  · refine ⟨by simp [codeRun,hv,hz,denseCode,ChargedExp.enclosureRun_value], ?_⟩
    simp only [codeRun,hv,hz,↓reduceIte, rowBudget]
    exact Nat.add_le_add_right (Nat.add_le_add hw he) _

private theorem reduce_map {α : Type*} (w : α → ℕ) (v : α → FiniteBF16) (f : ι → α) (rows : List ι) :
    reduce w v (rows.map f) = reduce (fun i => w (f i)) (fun i => v (f i)) rows := by
  induction rows with
  | nil => rfl
  | cons i is ih => simp only [List.map_cons,reduce,ih]

theorem sum_map_le_mul (xs : List ι) (f : ι → ℕ) {a b : ℕ} (hlen : xs.length ≤ a)
    (h : ∀ x ∈ xs, f x ≤ b) : (xs.map f).sum ≤ a * b := by
  calc
    (xs.map f).sum ≤ xs.length * b := by simpa using List.sum_le_sum (g := fun _ => b) h
    _ ≤ a * b := Nat.mul_le_mul_right b hlen

/-- A dense pass keeps each coefficient run with its addressed BF16 value.
The reducer consumes the computed coefficient, and the work projection adds
the actual debits for those same runs. -/
def densePass {d : ℕ} (q ref : ChargedScores.Key d) (keys : ι → ChargedScores.Key d) (a : ℚ)
    (v : ι → κ → FiniteBF16) (rows : List ι) (j : κ) : Word × ℕ :=
  let entries := rows.map fun i => (codeRun q (keys i) ref a, v i j)
  let out := coordinateRun true (fun t => t.1.1) Prod.snd entries
  (out.1,out.2+(entries.map fun t => t.1.2).sum)

attribute [local irreducible] codeRun denseCode ChargedExp.densePrecision ChargedScores.fixedCap

private theorem rowBudget_mono (d : ℕ) : Monotone (rowBudget d) := by
  intro r s h
  unfold rowBudget
  gcongr

theorem densePass_spec {d : ℕ} (hd : 0 < d) [DecidableEq ι] [Fintype ι] [Nonempty ι]
    (q ref lo hi : ChargedScores.Key d) (keys : ι → ChargedScores.Key d)
    (v : ι → κ → FiniteBF16) (rows : List ι) (hn : rows.Nodup) (hrows : ∀ i, i ∈ rows) (j : κ) :
    let C := ChargedScores.fixedCap d
    let a := (ChargedScores.endpoints q ref lo hi).1
    (densePass q ref keys a v rows j).1 = ChargedWords.denseWords (fun i => ChargedScores.rowWeight q (keys i) ref a) v j ∧
    (densePass q ref keys a v rows j).2 ≤ (13*rows.length+410)*(rows.length.size+4*C+584)^2 +
        rows.length * rowBudget d (2*C+15) := by
  let C := ChargedScores.fixedCap d
  let a := (ChargedScores.endpoints q ref lo hi).1
  let r := ChargedExp.densePrecision a
  let w := fun i => (codeRun q (keys i) ref a).1
  have hprec : r ≤ 2*C+15 := fixed_dense_precision q ref lo hi
  have H (i : ι) := denseCode_spec (ChargedScores.shiftedDot q (keys i) ref) d C a hd
    (ChargedScores.fixedCap_spec hd q (keys i) ref)
  have hcode (i : ι) : w i = _ := (codeRun_spec q (keys i) ref a).1
  have HP (i : ι) : 0 < w i := (H i).1.trans_eq (hcode i).symm
  have HW (i : ι) : w i ≤ 2^(4*C+19) := by
    rw [hcode]
    exact (H i).2.2.trans (Nat.pow_le_pow_right (by decide) (show r+3+2*C+1 ≤ 4*C+19 by omega))
  have HQ (i : ι) : ChargedScores.rowWeight q (keys i) ref a = (w i:ℚ)/2^(r+3) := by
    rw [hcode]; exact (H i).2.1
  obtain ⟨hword,hwork⟩ := denseRun_spec w _ v rows hn hrows (r+3) (4*C+19) HQ HP HW j
  have hc (i : ι) : (codeRun q (keys i) ref a).2 ≤ rowBudget d (2*C+15) := by
    exact (codeRun_spec ..).2.trans (rowBudget_mono d hprec)
  have he := sum_map_le_mul rows (fun i => (codeRun q (keys i) ref a).2) le_rfl (fun i _ => hc i)
  have heq : coordinateRun true (fun t : (ℕ × ℕ) × FiniteBF16 => t.1.1) Prod.snd
      (rows.map fun i => (codeRun q (keys i) ref a, v i j)) = denseRun w v rows j := by
    simp only [denseRun,coordinateRun,reduce_map,w]
  change (densePass q ref keys a v rows j).1 = _ ∧ (densePass q ref keys a v rows j).2 ≤ _
  simp only [densePass,heq,List.map_map,Function.comp_def]
  have hcoef : rows.length.size+(4*C+19)+565 = rows.length.size+4*C+584 := by omega
  rw [hcoef] at hwork
  exact ⟨hword,Nat.add_le_add hwork he⟩


/-- Signed-unit comparison implements exact ordering including BF16 signed zero. -/
theorem units_lt_iff (x y : FiniteBF16) : units x < units y ↔ x.toRat < y.toRat := by
  rw [ChargedScores.units_exact,ChargedScores.units_exact,div_lt_div_iff_of_pos_right (by positivity)]
  exact_mod_cast Iff.rfl

private theorem units_negative (x : FiniteBF16) : units x < 0 ↔ x.toRat < 0 := by
  rw [ChargedScores.units_exact,div_lt_iff₀ (by positivity),zero_mul]
  exact_mod_cast Iff.rfl

/-- The writer updates both extrema with signed integer comparisons. Each
coordinate fits the format decoder and comparison widths proved above. -/
def appendRun {d : ℕ} (e : ChargedScores.Extrema d) (k : ChargedScores.Key d) : ChargedScores.Extrema d × ℕ :=
  (⟨fun j => if units (k j) < units (e.lo j) then k j else e.lo j,
    fun j => if units (e.hi j) < units (k j) then k j else e.hi j⟩,
    42*d*263^2)

theorem appendRun_spec {d : ℕ} (e : ChargedScores.Extrema d) (k : ChargedScores.Key d) :
    (appendRun e k).1 = e.append k ∧ (appendRun e k).2 = 42*d*263^2 := by
  simp only [appendRun, ChargedScores.Extrema.append,units_lt_iff,and_self]

/-- Two metered interval computations from the raw paid extrema. Only the
dyadic interval endpoints need to be retained. -/
def paidHeaderRun {d : ℕ} (q ref lo hi : ChargedScores.Key d) :
    (ChargedExp.Interval × ChargedExp.Interval) × ℕ :=
  let l := dotRun q (fun j => if units (q j)<0 then hi j else lo j) ref
  let h := dotRun q (fun j => if units (q j)<0 then lo j else hi j) ref
  let C := ChargedScores.fixedCap d
  let A := ChargedExp.enclosureRun l.1 d C (2*C+1)
  let B := ChargedExp.enclosureRun h.1 d C (2*C+1)
  ((A.1,B.1), l.2+h.2+A.2+B.2+24*d*263^2)

def headerBudget (d : ℕ) : ℕ :=
  2*(33*d*(d.size+525)^2 + 640*(ChargedScores.formatSetup d+(2*ChargedScores.fixedCap d+1))^5) +
    24*d*263^2

theorem paidHeaderRun_spec {d : ℕ} (q ref lo hi : ChargedScores.Key d) :
    let h := paidHeaderRun q ref lo hi
    (h.1.1.lower,h.1.2.upper) = ChargedScores.endpoints q ref lo hi ∧ h.2 ≤ headerBudget d := by
  let C := ChargedScores.fixedCap d
  let r := 2*C+1
  let l := ChargedScores.lowKey q lo hi
  let h := ChargedScores.highKey q lo hi
  obtain ⟨hl,hwl⟩ := dotRun_spec q l ref
  obtain ⟨hh,hwh⟩ := dotRun_spec q h ref
  have heL := ChargedScores.shiftedDot_work q l ref r
  have heH := ChargedScores.shiftedDot_work q h ref r
  have leq : (fun j => if units (q j)<0 then hi j else lo j) = l := by funext j; simp only [l,ChargedScores.lowKey,units_negative]
  have heq : (fun j => if units (q j)<0 then lo j else hi j) = h := by funext j; simp only [h,ChargedScores.highKey,units_negative]
  simp only [paidHeaderRun,leq,heq,hl,hh,ChargedExp.enclosureRun_value,ChargedScores.endpoints]
  refine ⟨rfl,?_⟩
  change (dotRun q l ref).2+(dotRun q h ref).2+
    (ChargedExp.enclosureRun (ChargedScores.shiftedDot q l ref) d C r).2+
    (ChargedExp.enclosureRun (ChargedScores.shiftedDot q h ref) d C r).2+_ ≤
    2*(33*d*(d.size+525)^2+640*(ChargedScores.formatSetup d+r)^5)+_
  change (ChargedExp.enclosureRun (ChargedScores.shiftedDot q l ref) d C r).2 ≤ _ at heL
  change (ChargedExp.enclosureRun (ChargedScores.shiftedDot q h ref) d C r).2 ≤ _ at heH
  omega


/-- Nonnegative rational input in an unreduced numerator/denominator representation. -/
structure NatRatio where
  num : ℕ
  den : ℕ
  deriving DecidableEq, Repr

def NatRatio.value (s : NatRatio) : ℚ := (s.num:ℚ)/s.den

def productRun : List ℕ → ℕ × ℕ
  | [] => (1,0)
  | a :: xs =>
    let s := productRun xs
    (a*s.1,s.2+schoolbook a s.1)

theorem productRun_spec (xs : List ℕ) (B : ℕ) (hw : ∀ x ∈ xs, x ≤ 2^B) :
    (productRun xs).1 = xs.prod ∧ (productRun xs).1 ≤ 2^(xs.length*B) ∧
    (productRun xs).2 ≤ xs.length*(xs.length*B+2)^2 := by
  induction xs with
  | nil => simp [productRun]
  | cons a xs ih =>
    obtain ⟨hv,hp,hc⟩ := ih (fun x hx => hw _ (List.mem_cons_of_mem a hx))
    have hA := hw a (by simp)
    let E := (xs.length+1)*B
    have hl : xs.length*B ≤ E := Nat.mul_le_mul_right _ (Nat.le_succ _)
    have hB : B ≤ E := by dsimp [E]; rw [Nat.add_mul,one_mul]; omega
    have hop := ChargedExp.schoolbook_le (hA.trans (Nat.pow_le_pow_right (by decide) hB))
      (hp.trans (Nat.pow_le_pow_right (by decide) hl))
    have hcost := hc.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Nat.add_le_add_right hl 2) _))
    refine ⟨by simp [productRun,hv], ?_, ?_⟩
    · change a*(productRun xs).1 ≤ 2^((xs.length+1)*B)
      rw [Nat.add_mul,one_mul,pow_add,mul_comm]
      exact Nat.mul_le_mul hp hA
    · change (productRun xs).2+schoolbook a (productRun xs).1 ≤ (xs.length+1)*(E+2)^2
      rw [Nat.add_mul,one_mul]
      exact Nat.add_le_add hcost hop

/-- Integer gate with ties accepted, using the observed count alone. -/
def gateRun (α β τ u : NatRatio) (n m : ℕ) : Bool × ℕ :=
  let p := m*τ.num
  let mass := τ.den+p
  let L := productRun [τ.num,u.num,n,α.den,α.den,β.den,τ.den]
  let R := productRun [α.num,α.num,β.num,mass,mass,u.den]
  (decide (L.1 ≤ R.1), schoolbook m τ.num + schoolbook τ.den p + L.2+R.2+schoolbook L.1 R.1)

theorem gateRun_value (α β τ u : NatRatio) (n : ℕ) (hits : Finset ι)
    (hα : 0<α.den) (hβ : 0<β.den) (hτ : 0<τ.den) (hu : 0<u.den) :
    (gateRun α β τ u n hits.card).1 = ChargedAccuracy.earnedRat α.value β.value τ.value u.value n hits := by
  have hden (x : ℕ) (hx : 0<x) : (0:ℚ)<x := by exact_mod_cast hx
  let m := hits.card
  let D : ℚ := (α.den:ℚ)^2 * β.den * (τ.den:ℚ)^2 * u.den
  have hD : 0<D := by dsimp [D]; positivity [hden _ hα,hden _ hβ,hden _ hτ,hden _ hu]
  have hm : ChargedAccuracy.sparseMass τ.value hits = ((τ.den:ℚ)+m*τ.num)/τ.den := by
    simp only [ChargedAccuracy.sparseMass,NatRatio.value,m]
    field_simp
  have hl : τ.value*u.value*n*D = ((τ.num*u.num*n*α.den^2*β.den*τ.den:ℕ):ℚ) := by
    dsimp [NatRatio.value,D]
    push_cast
    field_simp
  have hr : α.value^2*β.value*(ChargedAccuracy.sparseMass τ.value hits)^2*D =
      ((α.num^2*β.num*(τ.den+m*τ.num)^2*u.den:ℕ):ℚ) := by
    rw [hm]
    dsimp [NatRatio.value,D]
    push_cast
    field_simp
  have hrule : (τ.value*u.value*n ≤ α.value^2*β.value*(ChargedAccuracy.sparseMass τ.value hits)^2) ↔
      τ.num*u.num*n*α.den^2*β.den*τ.den ≤ α.num^2*β.num*(τ.den+m*τ.num)^2*u.den := by
    rw [← mul_le_mul_iff_left₀ hD,hl,hr]
    exact_mod_cast Iff.rfl
  simp only [gateRun,productRun,ChargedAccuracy.earnedRat,hrule]
  congr 1
  simp only [mul_one,pow_two,m]
  ac_rfl

theorem gateRun_work (α β τ u : NatRatio) (n m b : ℕ)
    (hw : ∀ x ∈ [α.num,α.den,β.num,β.den,τ.num,τ.den,u.num,u.den,n,m], x ≤ 2^b) :
    (gateRun α β τ u n m).2 ≤ 16*(14*b+9)^2 := by
  let E := 2*b+1
  let L := [τ.num,u.num,n,α.den,α.den,β.den,τ.den]
  let mass := τ.den+m*τ.num
  let R := [α.num,α.num,β.num,mass,mass,u.den]
  have hτ := hw τ.num (by simp)
  have hD := hw τ.den (by simp)
  have hm := hw m (by simp)
  have hsmall : b ≤ E := by dsimp [E]; omega
  have hbig : E ≤ 14*b+7 := by dsimp [E]; omega
  have hp : m*τ.num ≤ 2^(2*b) := (Nat.mul_le_mul hm hτ).trans_eq (by rw [← pow_add]; congr 1; omega)
  have hs : mass ≤ 2^E := by
    change τ.den+m*τ.num ≤ 2^(2*b+1)
    rw [pow_succ]
    have h := hD.trans (Nat.pow_le_pow_right (by decide) (show b ≤ 2*b by omega))
    omega
  have hLift (x : ℕ) (hx : x ≤ 2^b) : x ≤ 2^E := hx.trans (Nat.pow_le_pow_right (by decide) hsmall)
  have hL (x : ℕ) (hx : x ∈ L) : x ≤ 2^E := by
    apply hLift
    apply hw
    simp only [L,List.mem_cons,List.not_mem_nil,or_false] at hx
    simp only [List.mem_cons,List.not_mem_nil,or_false]
    tauto
  have hR (x : ℕ) (hx : x ∈ R) : x ≤ 2^E := by
    simp only [R,List.mem_cons,List.not_mem_nil,or_false] at hx
    rcases hx with h|h|h|h|h|h <;> subst x
    all_goals first | exact hs | exact hLift _ (hw _ (by simp))
  obtain ⟨_,hl,wl⟩ := productRun_spec L E hL
  obtain ⟨_,hr,wr⟩ := productRun_spec R E hR
  have hle : L.length*E ≤ 14*b+7 := by change 7*(2*b+1)≤_; omega
  have hre : R.length*E ≤ 14*b+7 := by change 6*(2*b+1)≤_; omega
  have hfull (x : ℕ) (hx : x ≤ 2^b) : x ≤ 2^(14*b+7) :=
    hx.trans (Nat.pow_le_pow_right (by decide) (hsmall.trans hbig))
  have h1 := ChargedExp.schoolbook_le (hfull _ hm) (hfull _ hτ)
  have h2 := ChargedExp.schoolbook_le (hfull _ hD)
    (hp.trans (Nat.pow_le_pow_right (by decide) (show 2*b ≤ 14*b+7 by omega)))
  have h3 := ChargedExp.schoolbook_le (hl.trans (Nat.pow_le_pow_right (by decide) hle))
    (hr.trans (Nat.pow_le_pow_right (by decide) hre))
  have wL : (productRun L).2 ≤ 7*(14*b+9)^2 := wl.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _))
  have wR : (productRun R).2 ≤ 6*(14*b+9)^2 := wr.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _))
  change schoolbook m τ.num + schoolbook τ.den (m*τ.num) + (productRun L).2+(productRun R).2+
    schoolbook (productRun L).1 (productRun R).1 ≤ _
  nlinarith only [h1,h2,h3,wL,wR]


def NatRatio.ofRat (q : ℚ) : NatRatio := ⟨q.num.toNat, q.den⟩

theorem NatRatio.ofRat_value (q : ℚ) (hq : 0 ≤ q) : (NatRatio.ofRat q).value = q := by
  change (q.num.toNat:ℚ)/q.den = q
  rw [← Int.cast_natCast,Int.toNat_of_nonneg (Rat.num_nonneg.mpr hq),Rat.num_div_den]

theorem size_eq_addressWidth (n : ℕ) : n.size = ChargedGrid.addressWidth n := by
  apply Nat.le_antisymm
  · exact Nat.size_le.mpr ((Nat.lt_succ_self n).trans_le (Nat.le_pow_clog (by decide) (n+1)))
  · exact (Nat.clog_le_iff_le_pow (by decide)).mpr (Nat.lt_size_self n)

def upperRatio (v : ChargedExp.Interval) : NatRatio := ⟨v.upperNumerator.toNat,2^v.fractionalBits⟩

private theorem upperRatio_spec (c : ChargedExp.Dyadic) (d C r : ℕ) (hd : 0<d)
    (hC : |ChargedExp.score c d|+1 ≤ C) :
    let u := ChargedExp.enclosure c d C r
    (upperRatio u).value = u.upper ∧ max (upperRatio u).num.size (upperRatio u).den.size ≤ r+2*C+5 := by
  let u := ChargedExp.enclosure c d C r
  obtain ⟨_,he,hb⟩ := enclosure_code c d C r hd hC
  change (upperRatio u).value = u.upper ∧ _
  constructor
  · change (u.upperNumerator.toNat:ℚ)/(2^(r+3):ℕ) = u.upper
    simpa using he.symm
  · exact max_le (Nat.size_le.mpr (hb.trans_lt (Nat.pow_lt_pow_right (by decide) (by omega))))
      (by change (2^(r+3):ℕ).size ≤ r+2*C+5; rw [Nat.size_pow]; omega)

def gateWidth (α β : NatRatio) (C n J : ℕ) : ℕ :=
  max α.num.size α.den.size + max β.num.size β.den.size + 4*C + ChargedGrid.addressWidth n + J + 8

/-- The same dyadic upper endpoint supplies both gate factors. Its rising
coefficient is constructed directly by a shift, before the integer comparison. -/
def headerGateRun (α β : NatRatio) (u : ChargedExp.Interval) (n K J level m : ℕ) : Bool × ℕ :=
  let p := sparseCodes u n K J level
  let v := gateRun α β ⟨p.1,p.2⟩ (upperRatio u) n m
  let width := n.size+K.size+J+u.fractionalBits+u.upperNumerator.natAbs.size+5
  (v.1,v.2+12*(width+2)^2)

private theorem gate_width_inputs (α β t U : NatRatio) (n m C J : ℕ)
    (hm : m ≤ n) (ht : max t.num.size t.den.size ≤ 4*C+ChargedGrid.addressWidth n+J+7)
    (hu : max U.num.size U.den.size ≤ 4*C+6)
    (x : ℕ) (hx : x ∈ [α.num,α.den,β.num,β.den,t.num,t.den,U.num,U.den,n,m]) :
    x ≤ 2^gateWidth α β C n J := by
  apply (Nat.lt_size_self x).le.trans
  apply Nat.pow_le_pow_right (by decide)
  have hn := size_eq_addressWidth n
  have hm' := Nat.size_le_size hm
  have hα := max_le_iff.mp (le_refl (max α.num.size α.den.size))
  have hβ := max_le_iff.mp (le_refl (max β.num.size β.den.size))
  obtain ⟨htn,htd⟩ := max_le_iff.mp ht
  obtain ⟨hun,hud⟩ := max_le_iff.mp hu
  simp only [List.mem_cons,List.not_mem_nil,or_false] at hx
  unfold gateWidth
  rcases hx with hx|hx|hx|hx|hx|hx|hx|hx|hx|hx <;> subst x <;> omega

attribute [local irreducible] gateRun ChargedAccuracy.earnedRat sparseCodes

private theorem abs_eq_toNat (z : ℤ) (h : 0 < z.toNat) : z.natAbs = z.toNat := by omega

private theorem pad_gate_width (n k J C s : ℕ) (h : s ≤ (2*C+1)+2*C+5) :
    n.size+k+J+((2*C+1)+3)+s+5+2 ≤ ChargedGrid.addressWidth n+k+J+6*C+17 := by
  rw [size_eq_addressWidth]
  omega

theorem headerGateRun_spec {d : ℕ} (hd : 0<d) (q ref lo hi : ChargedScores.Key d)
    (α β : NatRatio) (hα : 0<α.den) (hβ : 0<β.den) (n K J level : ℕ)
    (hits : Finset ι) (hm : hits.card ≤ n) :
    let C := ChargedScores.fixedCap d
    let c := ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref
    let u := ChargedExp.enclosure c d C (2*C+1)
    let v := headerGateRun α β u n K J level hits.card
    v.1 = ChargedAccuracy.earnedRat α.value β.value
      ((ChargedScores.endpoints q ref lo hi).2 / ChargedGrid.cutoff n K J level)
      (ChargedScores.endpoints q ref lo hi).2 n hits ∧
      v.2 ≤ 16*(14*gateWidth α β C n J+9)^2 +
        12*(ChargedGrid.addressWidth n+K.size+J+6*C+17)^2 := by
  let C := ChargedScores.fixedCap d
  let c := ChargedScores.shiftedDot q (ChargedScores.highKey q lo hi) ref
  let r := 2*C+1
  let u := ChargedExp.enclosure c d C r
  let p := sparseCodes u n K J level
  let t : NatRatio := ⟨p.1,p.2⟩
  let U := upperRatio u
  let b := gateWidth α β C n J
  have hC : |ChargedExp.score c d|+1 ≤ C := ChargedScores.fixedCap_spec hd q _ ref
  obtain ⟨htd,ht,htw⟩ := sparseCodes_spec c d C r n K J level hd hC
  obtain ⟨hu,huw⟩ := upperRatio_spec c d C r hd hC
  have hposU : 0<U.den := by change 0<2^(r+3); positivity
  have he := gateRun_value α β t U n hits hα hβ htd hposU
  change t.value = u.upper / ChargedGrid.cutoff n K J level at ht
  change U.value = u.upper at hu
  change max t.num.size t.den.size ≤ r+2*C+ChargedGrid.addressWidth n+J+6 at htw
  change max U.num.size U.den.size ≤ r+2*C+5 at huw
  have hwidth := gate_width_inputs α β t U n hits.card C J hm
    (htw.trans (by dsimp only [r]; omega)) (huw.trans (by dsimp only [r]; omega))
  have hw := gateRun_work α β t U n hits.card b hwidth
  have hab : u.upperNumerator.natAbs = U.num := abs_eq_toNat _ (enclosure_code c d C r hd hC).1
  have hpad : n.size+K.size+J+u.fractionalBits+u.upperNumerator.natAbs.size+5+2 ≤
      ChargedGrid.addressWidth n+K.size+J+6*C+17 := by
    rw [hab]
    exact pad_gate_width n K.size J C _ ((le_max_left ..).trans huw)
  change (gateRun α β t U n hits.card).1 = _ ∧ (gateRun α β t U n hits.card).2+_ ≤ _
  refine ⟨?_,Nat.add_le_add hw (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hpad _))⟩
  rw [he,ht,hu]
  rfl

/-- The exact equality case accepts and increasing the row count by one rejects. -/
theorem gate_equality_fixture :
    (gateRun ⟨1,1⟩ ⟨1,1⟩ ⟨1,1⟩ ⟨1,1⟩ 4 1).1 = true ∧
    (gateRun ⟨1,1⟩ ⟨1,1⟩ ⟨1,1⟩ ⟨1,1⟩ 5 1).1 = false := by decide +kernel

end KVReads.SharedMarks.ChargedPayloadWork
