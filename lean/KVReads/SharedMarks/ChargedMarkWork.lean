module

public import KVReads.SharedMarks.ChargedCachedMarks
public import KVReads.SharedMarks.ChargedExecutionBudget

/-! The birth-band change of variables and directed mark test use bounded integer products. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedMarkWork

open ChargedBits ChargedExp ChargedGrid ChargedLevelArithmetic ChargedScores ChargedRefinement
open ChargedWorkMeasure ChargedSeedCall

/-- Divide the signed powers of two before constructing the stage registers. -/
def scaleNumerator (k : ℕ) (birth : Fin (k+1)) (B : ℚ) : ℕ :=
  (if birth.val = 0 then 1 else 2) * 2^(k-birth.val) * B.den

def scaleDenominator (k : ℕ) (j : Fin (k+1)) (B : ℚ) : ℕ :=
  2^(k-j.val) * B.num.natAbs

def offsetDigit (k : ℕ) (birth : Fin (k+1)) : ℕ := if birth.val = 0 then 0 else 1

private theorem B_num {B : ℚ} (hB : 0 < B) : (B.num.natAbs : ℚ) = (B.num : ℚ) := by
  have h := Int.natAbs_of_nonneg (Rat.num_pos.mpr hB).le
  exact (Int.cast_natCast (R := ℚ) B.num.natAbs).symm.trans (congrArg (fun z : ℤ => (z:ℚ)) h)

theorem denominator_pos (k : ℕ) (j : Fin (k+1)) (B : ℚ) (hB : 0 < B) :
    0 < scaleDenominator k j B := by
  have hn := Int.natAbs_pos.mpr (Rat.num_pos.mpr hB).ne'
  exact Nat.mul_pos (by positivity) hn

theorem localOffset_digit (n K k : ℕ) (birth : Fin (k+1)) :
    localOffset n K k birth = (offsetDigit k birth : ℚ) := by
  have h := (upperCut_pos n K k birth).ne'
  by_cases hb : birth.val = 0
  · simp [localOffset, offsetDigit, lowerCut, bandWidth, hb]
  · simp only [localOffset, bandWidth, lowerCut, offsetDigit, hb, ↓reduceIte, Nat.cast_one]
    apply (div_eq_iff (by linarith [upperCut_pos n K k birth])).2
    ring

/-- The common absolute grid exponent cancels. The remaining dyadic ratio depends
only on the two level indices, followed by division by the fixed header endpoint. -/
theorem localScale_ratio (n K k : ℕ) (birth j : Fin (k+1)) (B : ℚ) (hB : 0 < B) :
    localScale n K k birth j B = (scaleNumerator k birth B : ℚ) / scaleDenominator k j B := by
  have hd : 0 < (B.den : ℚ) := by exact_mod_cast B.pos
  have hn : (B.num : ℚ) ≠ 0 := by exact_mod_cast (Rat.num_pos.mpr hB).ne'
  unfold localScale bandWidth scaleNumerator scaleDenominator
  rw [lowerCut]
  conv_lhs => rw [← B.num_div_den]
  by_cases hb : birth.val = 0
  · simp only [hb, ↓reduceIte, sub_zero, one_mul, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat, B_num hB,
      upperCut, cutoff, Nat.add_sub_cancel, pow_add]
    field_simp
  · simp only [hb, ↓reduceIte, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat, B_num hB, upperCut, cutoff,
      Nat.add_sub_cancel, pow_add]
    have hp : 0 < (2:ℚ)^(gridExponent n K) * 2^(k-birth.val) := by positivity
    field_simp
    ring

/-- The lower or upper sample endpoint and threshold share the factor `S`. -/
private theorem cross_le (u off y : ℤ) (S T N D : ℕ) (hS : 0 < S) (hT : 0 < T) (hD : 0 < D) :
    (u:ℚ)/S ≤ ((N:ℚ)/D)*((y:ℚ)/(S*T)) - off ↔
      (u + off*S)*(D*T:ℤ) ≤ (N:ℤ)*y := by
  have hs : 0 < (S:ℚ) := by exact_mod_cast hS
  have ht : 0 < (T:ℚ) := by exact_mod_cast hT
  have hd : 0 < (D:ℚ) := by exact_mod_cast hD
  rw [le_sub_iff_add_le, div_add' _ _ _ hs.ne', div_mul_div_comm, div_le_div_iff₀ hs (by positivity)]
  have hiff : ((u:ℚ) + (off:ℚ)*S) * ((D:ℚ)*(S*T)) ≤ (N*y:ℚ)*S ↔
      (((u:ℚ)+(off:ℚ)*S)*(D*T))*S ≤ (N*y:ℚ)*S := by ring_nf
  rw [hiff, mul_le_mul_iff_left₀ hs]
  norm_cast

/-- Comparison on two dyadic prefix endpoints, reusing the two integer threshold
products. The right-shift difference is just the fixed extra precision `k+3`. -/
def integerCertify (k b N D off : ℕ) (code lo hi : ℤ) : Option Bool :=
  let span : ℤ := D * 2^(k+3)
  let a : ℤ := code + (off:ℤ)*2^b
  if (a+1)*span ≤ N*lo then some true
  else if N*hi < a*span then some false else none

theorem integerCertify_value (d C n K k : ℕ) (c : ChargedExp.Dyadic) (birth j : Fin (k+1)) (B : ℚ)
    (b : ℕ) (code : ℤ) (hB : 0 < B) :
    let v := (enclosureRun c d C (b+k)).1
    integerCertify k b (scaleNumerator k birth B) (scaleDenominator k j B) (offsetDigit k birth)
      code v.lowerNumerator v.upperNumerator = markStage c d C n K k birth j B b code := by
  let N := scaleNumerator k birth B
  let D := scaleDenominator k j B
  let off := offsetDigit k birth
  let v := enclosure c d C (b+k)
  have hd := denominator_pos k j B hB
  have hh (u y : ℤ) : (u:ℚ)/2^b ≤ ((N:ℚ)/D)*((y:ℚ)/2^(b+k+3)) - off ↔
      (u + (off:ℤ)*2^b)*((D:ℤ)*2^(k+3)) ≤ (N:ℤ)*y := by
    rw [show b+k+3 = b+(k+3) by omega, pow_add]
    exact_mod_cast cross_le u (off:ℤ) y (2^b) (2^(k+3)) N D (by positivity) (by positivity) hd
  have hlo := hh (code+1) v.lowerNumerator
  have hhi := not_congr (hh code v.upperNumerator)
  push_cast at hlo hhi
  simp only [not_le] at hhi
  have hre : code+1+(off:ℤ)*2^b = code+(off:ℤ)*2^b+1 := by ring
  rw [hre] at hlo
  simp only [enclosureRun_value]
  unfold markStage markBox scaledWindow certify cellBox scale
  rw [localScale_ratio _ _ _ _ _ _ hB, localOffset_digit]
  change integerCertify k b N D off code v.lowerNumerator v.upperNumerator = _
  unfold integerCertify
  change _ = (if (code+1:ℚ)/2^b ≤ ((N:ℚ)/D)*((v.lowerNumerator:ℚ)/2^(b+k+3)) - off then some true
    else if ((N:ℚ)/D)*((v.upperNumerator:ℚ)/2^(b+k+3)) - off < (code:ℚ)/2^b then some false else none)
  simp only [hlo, hhi]

/-- A header and horizon dependent allowance; it has no absolute pool-size operand. -/
def bandBits (k : ℕ) (B : ℚ) : ℕ := B.num.natAbs.size + B.den.size + 3*k + 10

theorem ratioWidths (k : ℕ) (birth j : Fin (k+1)) (B : ℚ) :
    scaleNumerator k birth B ≤ 2^(bandBits k B) ∧
    scaleDenominator k j B * 2^(k+3) ≤ 2^(bandBits k B) ∧ offsetDigit k birth ≤ 1 := by
  let W := bandBits k B
  have hb : (if birth.val = 0 then 1 else 2 : ℕ) ≤ 2^1 := by split <;> decide
  have hn := Nat.mul_le_mul (Nat.mul_le_mul hb
    (Nat.pow_le_pow_right (n := 2) (by decide) (Nat.sub_le k birth.val))) (Nat.lt_size_self B.den).le
  have hd := Nat.mul_le_mul_right (2^(k+3)) (Nat.mul_le_mul
    (Nat.pow_le_pow_right (n := 2) (by decide) (Nat.sub_le k j.val)) (Nat.lt_size_self B.num.natAbs).le)
  refine ⟨hn.trans ?_, hd.trans ?_, ?_⟩
  · simp only [← pow_add]
    apply Nat.pow_le_pow_right (by decide)
    dsimp [bandBits]
    omega
  · simp only [← pow_add]
    apply Nat.pow_le_pow_right (by decide)
    dsimp [bandBits]
    omega
  · unfold offsetDigit
    split <;> decide

private theorem expRegisters (c : ChargedExp.Dyadic) (d C r : ℕ) (B : ℚ)
    (hd : 0 < d) (hC : |score c d|+1 ≤ C) (hB : 0 < B) (hupper : Real.exp (score c d) ≤ B) :
    let v := (enclosureRun c d C r).1
    v.lowerNumerator.natAbs ≤ 2^(B.num.natAbs.size + 1 + (r+3)) ∧
    v.upperNumerator.natAbs ≤ 2^(B.num.natAbs.size + 1 + (r+3)) := by
  rw [enclosureRun_value]
  let v := enclosure c d C r
  let L := B.num.natAbs.size
  have hnum : (0:ℚ) ≤ B.num := by exact_mod_cast (Rat.num_pos.mpr hB).le
  have hBbound : (B:ℝ) ≤ 2^L := by
    have ha : B ≤ (B.num.natAbs:ℚ) := by
      calc
        _ = (B.num:ℚ)/B.den := B.num_div_den.symm
        _ ≤ (B.num:ℚ) := div_le_self hnum (by exact_mod_cast B.pos)
        _ = _ := (B_num hB).symm
    exact (by exact_mod_cast ha : (B:ℝ) ≤ B.num.natAbs).trans (by exact_mod_cast (Nat.lt_size_self B.num.natAbs).le)
  obtain ⟨hl,hh,hw⟩ := enclosure_sound c d C r hd hC
  have width : (v.upper:ℝ) - v.lower ≤ 1 := by
    exact_mod_cast hw.trans (one_div_le_one_div_of_le (by norm_num : (0:ℚ)<1)
      (one_le_pow₀ (by norm_num : (1:ℚ)≤2)) |>.trans_eq (by norm_num))
  change (v.lower:ℝ) ≤ _ at hl
  change _ ≤ (v.upper:ℝ) at hh
  have hM : (B:ℝ)+1 ≤ 2^(L+1) := by
    rw [pow_succ]
    linarith [one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2) (n := L)]
  have hpositive := Real.exp_pos (score c d)
  let M : ℝ := 2^(L+1)
  have hM' : 1 ≤ M := one_le_pow₀ (by norm_num)
  have hlow : -M ≤ (v.lower:ℝ) := by linarith only [hh,width,hpositive,hM']
  have hhigh : (v.upper:ℝ) ≤ M := by linarith only [hl,width,hupper,hM]
  have hp : (0:ℝ) < 2^(r+3) := by positivity
  have bound (z : ℤ) (h₁ : -M ≤ (z:ℝ)/2^(r+3)) (h₂ : (z:ℝ)/2^(r+3) ≤ M) :
      z.natAbs ≤ 2^(L+1+(r+3)) := by
    have ha : |(z:ℝ)| ≤ 2^(L+1+(r+3)) := by
      rw [pow_add]
      apply abs_le.2
      refine ⟨?_,(div_le_iff₀ hp).1 h₂⟩
      simpa [M] using (le_div_iff₀ hp).1 h₁
    have hz : |z| ≤ (2:ℤ)^(L+1+(r+3)) := by exact_mod_cast ha
    rw [← Int.natCast_natAbs] at hz
    exact_mod_cast hz
  have hlow' : (v.lower:ℝ) = (v.lowerNumerator:ℝ)/2^(r+3) := by
    simp only [Interval.lower, Rat.cast_div, Rat.cast_intCast, Rat.cast_pow, Rat.cast_ofNat]
    rfl
  have hhigh' : (v.upper:ℝ) = (v.upperNumerator:ℝ)/2^(r+3) := by
    simp only [Interval.upper, Rat.cast_div, Rat.cast_intCast, Rat.cast_pow, Rat.cast_ofNat]
    rfl
  have hle : (v.lower:ℝ) ≤ v.upper := hl.trans hh
  exact ⟨bound _ (hlow' ▸ hlow) (hlow' ▸ hle.trans hhigh),
    bound _ (hhigh' ▸ hlow.trans hle) (hhigh' ▸ hhigh)⟩

/-- Largest storage width for intermediate affine registers and the two comparisons. -/
def registerBits (k b : ℕ) (B : ℚ) : ℕ := 2*bandBits k B + b + 2

/-- All integer operands and results of the two cross-products fit the charged width. -/
theorem integerRegisters (d C k : ℕ) (c : ChargedExp.Dyadic) (birth j : Fin (k+1)) (B : ℚ)
    (b : ℕ) (code : ℤ) (hc : code.natAbs ≤ 2^b) (hd : 0 < d) (hC : |score c d|+1 ≤ C)
    (hB : 0 < B) (hupper : Real.exp (score c d) ≤ B) :
    let v := (enclosureRun c d C (b+k)).1
    let N := scaleNumerator k birth B
    let S := scaleDenominator k j B * 2^(k+3)
    let a := code + (offsetDigit k birth : ℤ)*2^b
    ∀ x ∈ [((2:ℤ)^b), (N:ℤ), (S:ℤ), a, a+1, (a+1)*S, a*S,
      v.lowerNumerator, v.upperNumerator, (N:ℤ)*v.lowerNumerator, (N:ℤ)*v.upperNumerator],
      x.natAbs ≤ 2^(registerBits k b B) := by
  intro v N S a
  let W := bandBits k B
  obtain ⟨hN, hS, ho⟩ := ratioWidths k birth j B
  change N ≤ 2^W at hN
  change S ≤ 2^W at hS
  have grow {x y : ℕ} (h : x ≤ y) : 2^x ≤ 2^y := Nat.pow_le_pow_right (by decide) h
  have hp (z t : ℤ) (A D : ℕ) (hz : z.natAbs ≤ 2^A) (ht : t.natAbs ≤ 2^D) :
      (z*t).natAbs ≤ 2^(A+D) := by rw [Int.natAbs_mul, pow_add]; exact Nat.mul_le_mul hz ht
  have hoff : ((offsetDigit k birth : ℤ)*2^b).natAbs ≤ 2^b := by
    rw [Int.natAbs_mul, Int.natAbs_natCast, Int.natAbs_pow, show (2:ℤ).natAbs = 2 from rfl]
    exact (Nat.mul_le_mul_right (2^b) ho).trans_eq (Nat.one_mul _)
  have ha : a.natAbs ≤ 2^(b+1) := by
    exact (Int.natAbs_add_le ..).trans ((Nat.add_le_add hc hoff).trans_eq (by rw [pow_succ]; omega))
  have ha' : (a+1).natAbs ≤ 2^(b+2) := by
    have hp1 : 1 ≤ 2^(b+1) := Nat.one_le_two_pow
    exact (Int.natAbs_add_le ..).trans ((Nat.add_le_add ha hp1).trans_eq (by rw [pow_succ 2 (b+1)]; omega))
  obtain ⟨hl,hh⟩ := expRegisters c d C (b+k) B hd hC hB hupper
  have hs : B.num.natAbs.size + 1 + (b+k+3) ≤ W+b := by dsimp [W,bandBits]; omega
  have hL : v.lowerNumerator.natAbs ≤ 2^(W+b) := hl.trans (grow hs)
  have hH : v.upperNumerator.natAbs ≤ 2^(W+b) := hh.trans (grow hs)
  have hNN : (N:ℤ).natAbs ≤ 2^W := hN
  have hSS : (S:ℤ).natAbs ≤ 2^W := hS
  have f (x : ℤ) {a' : ℕ} (h : x.natAbs ≤ 2^a') (hle : a' ≤ 2*W+b+2) :
      x.natAbs ≤ 2^(registerBits k b B) := h.trans (grow hle)
  intro x hx
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with h|h|h|h|h|h|h|h|h|h|h <;> subst x
  · exact f _ (le_of_eq (by simp : ((2:ℤ)^b).natAbs = 2^b)) (by omega)
  · exact f _ hNN (by omega)
  · exact f _ hSS (by omega)
  · exact f _ ha (by omega)
  · exact f _ ha' (by omega)
  · exact f _ (hp _ _ _ _ ha' hSS) (by omega)
  · exact f _ (hp _ _ _ _ ha hSS) (by omega)
  · exact f _ hL (by omega)
  · exact f _ hH (by omega)
  · exact f _ (hp _ _ _ _ hNN hL) (by omega)
  · exact f _ (hp _ _ _ _ hNN hH) (by omega)

/-- One traced enclosure and a fixed allowance for computing the scaled grid integers,
shifts, additions, products, comparisons, and prefix maintenance. -/
def meteredMark (d C k : ℕ) (c : ChargedExp.Dyadic) (birth j : Fin (k+1)) (B : ℚ)
    (b : ℕ) (code : ℤ) : Option Bool × ℕ :=
  let v := enclosureRun c d C (b+k)
  (integerCertify k b (scaleNumerator k birth B) (scaleDenominator k j B) (offsetDigit k birth)
    code v.1.lowerNumerator v.1.upperNumerator, v.2 + 36*(registerBits k b B+2)^2 + prefixTariff b)

theorem meteredMark_value (d C n K k : ℕ) (c : ChargedExp.Dyadic) (birth j : Fin (k+1)) (B : ℚ)
    (b : ℕ) (code : ℤ) (hB : 0 < B) :
    (meteredMark d C k c birth j B b code).1 = markStage c d C n K k birth j B b code :=
  integerCertify_value _ _ _ _ _ _ _ _ _ _ _ hB

/-- Polynomial starting width depends only on dimension, header and number of planned levels. -/
def markBase (d k : ℕ) (B : ℚ) : ℕ := formatSetup d + 2*bandBits k B + k + 5

theorem meteredMark_work {d : ℕ} (q key ref : Key d) (k : ℕ) (birth j : Fin (k+1)) (B : ℚ)
    (b : ℕ) (code : ℤ) :
    (meteredMark d (fixedCap d) k (shiftedDot q key ref) birth j B b code).2 ≤
      680*(markBase d k B+b)^5 := by
  have hx := shiftedDot_work q key ref (b+k)
  let A := markBase d k B+b
  have he : formatSetup d + (b+k) ≤ A := by dsimp [A, markBase]; omega
  have hW : registerBits k b B+2 ≤ A := by dsimp [A, registerBits, markBase]; omega
  have hb : b+1 ≤ A := by dsimp [A, markBase]; omega
  have hA : 0 < A := by omega
  have h₂ := (Nat.pow_le_pow_left hW 2).trans (Nat.pow_le_pow_right hA (by decide : 2≤5))
  have h₃ := (Nat.pow_le_pow_left hb 3).trans (Nat.pow_le_pow_right hA (by decide : 3≤5))
  have h₅ := hx.trans (Nat.mul_le_mul_left 640 (Nat.pow_le_pow_left he 5))
  change _ + 36 * (registerBits k b B+2)^2 + 4*(b+1)^3 ≤ 680*A^5
  omega

/-- A cache retry with one metered stage per visited precision. -/
def meteredRefine {X : Type*} (stage : ℕ → ℤ → Option X × ℕ) (bits : ℕ → Bool) :
    ℕ → PrefixCache → Option (X × PrefixCache × ℕ)
  | 0, _ => none
  | f+1, c =>
    let (decision,fee) := stage c.width c.code
    match decision with
    | some x => some (x,c,fee)
    | none => (meteredRefine stage bits f (c.append (bits c.width))).map
        fun res => (res.1,res.2.1,fee+res.2.2)

/-- Continue from the returned cache at the next requested head/level pair. -/
def meteredChecks {Q X : Type*} (stage : Q → ℕ → ℤ → Option X × ℕ) (bits : ℕ → Bool)
    (R : ℕ) : List Q → PrefixCache → Option (List X × PrefixCache × ℕ)
  | [], c => some ([],c,0)
  | q :: qs, c => do
    let (x,c',fee) ← meteredRefine (stage q) bits (R+1-c.width) c
    let (xs,c'',rest) ← meteredChecks stage bits R qs c'
    pure (x::xs,c'',fee+rest)

private def prefixFees (F : ℕ → ℕ) (b : ℕ) : ℕ := ∑ r ∈ Finset.range b, F r

private theorem prefixFees_mono (F : ℕ → ℕ) : Monotone (prefixFees F) := by
  intro b b' hbb
  exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_subset_range.mpr hbb) (by simp)

private theorem meteredRefine_spec {X : Type*} (stage : ℕ → ℤ → Option X × ℕ)
    (w : ℝ) (F : ℕ → ℕ) (bound : ∀ b, (stage b (prefixWord b w)).2 ≤ F b)
    (b fuel : ℕ) {x : X} {c' : PrefixCache}
    (hc : cachedRefine (fun p z => (stage p z).1) (uniformBit w) fuel ⟨b,prefixWord b w⟩ = some (x,c')) :
    ∃ fee, meteredRefine stage (uniformBit w) fuel ⟨b,prefixWord b w⟩ = some (x,c',fee) ∧
      fee + prefixFees F b ≤ prefixFees F (c'.width+1) := by
  induction fuel generalizing b with
  | zero => simp [cachedRefine] at hc
  | succ fuel ih =>
    rcases ht : stage b (prefixWord b w) with ⟨dec,paid⟩
    have hf := bound b
    rw [ht] at hf
    have hp : prefixFees F (b+1) = prefixFees F b + F b := Finset.sum_range_succ ..
    cases dec with
    | some a =>
      simp only [cachedRefine, ht, Option.some.injEq, Prod.mk.injEq] at hc
      obtain ⟨rfl,rfl⟩ := hc
      exact ⟨paid,by simp [meteredRefine,ht],by dsimp only; rw [hp]; dsimp only at hf; omega⟩
    | none =>
      simp only [cachedRefine, ht, PrefixCache.append, append_uniformBit] at hc
      obtain ⟨fee,hr,hle⟩ := ih (b+1) hc
      refine ⟨paid+fee, ?_, ?_⟩
      · simp [meteredRefine, ht, PrefixCache.append, append_uniformBit, hr]
      · rw [hp] at hle
        dsimp only at hf
        omega

private theorem meteredChecks_spec {Q X : Type*} (stage : Q → ℕ → ℤ → Option X × ℕ)
    (w : ℝ) (F : ℕ → ℕ) (bound : ∀ q b, (stage q b (prefixWord b w)).2 ≤ F b)
    (R : ℕ) (qs : List Q) (b : ℕ) {answers : List X} {last : PrefixCache}
    (hc : cachedChecks (fun q p z => (stage q p z).1) (uniformBit w) R qs ⟨b,prefixWord b w⟩ =
      some (answers,last)) :
    ∃ fee, meteredChecks stage (uniformBit w) R qs ⟨b,prefixWord b w⟩ = some (answers,last,fee) ∧
      b ≤ last.width ∧ fee ≤ qs.length * prefixFees F (last.width+1) := by
  induction qs generalizing b answers with
  | nil =>
    simp only [cachedChecks, Option.some.injEq, Prod.mk.injEq] at hc
    obtain ⟨rfl,rfl⟩ := hc
    exact ⟨0,rfl,le_rfl,by simp⟩
  | cons q qs ih =>
    let c : PrefixCache := ⟨b,prefixWord b w⟩
    let stages := fun q p z => (stage q p z).1
    cases hfirst : cachedRefine (stages q) (uniformBit w) (R+1-b) c with
    | none =>
      change cachedChecks stages _ _ (q::qs) c = _ at hc
      simp only [cachedChecks, show c.width=b from rfl, hfirst] at hc
      cases hc
    | some pair =>
      obtain ⟨x,c'⟩ := pair
      obtain ⟨ht,hcode,_,_⟩ := cachedRefine_spec _ _ hfirst
      obtain ⟨fee,hfee,hf⟩ := meteredRefine_spec (stage q) w F (bound q) b _ hfirst
      have heqc : c' = ⟨c'.width,prefixWord c'.width w⟩ := by cases c'; simp_all
      cases htcall : cachedChecks stages (uniformBit w) R qs c' with
      | none =>
        change cachedChecks stages _ _ (q::qs) c = _ at hc
        simp [cachedChecks, show c.width=b from rfl, hfirst, htcall] at hc
      | some pair' =>
        obtain ⟨xs,endCache⟩ := pair'
        change cachedChecks stages _ _ (q::qs) c = _ at hc
        simp [cachedChecks, show c.width=b from rfl, hfirst, htcall] at hc
        obtain ⟨rfl,rfl⟩ := hc
        have htcall' : cachedChecks stages (uniformBit w) R qs ⟨c'.width,prefixWord c'.width w⟩ =
            some (xs,endCache) := by simpa only [← heqc] using htcall
        obtain ⟨rest,hrest,htend,hr⟩ := ih _ htcall'
        have hrest' : meteredChecks stage (uniformBit w) R qs c' = some (xs,endCache,rest) := by
          simpa only [← heqc] using hrest
        refine ⟨fee+rest, ?_, ht.trans htend, ?_⟩
        · change meteredChecks stage (uniformBit w) R (q::qs) c = _
          change meteredRefine _ _ _ c = _ at hfee
          simp [meteredChecks, show c.width=b from rfl, hfee, hrest']
        · have hbound : fee ≤ prefixFees F (endCache.width+1) :=
            (Nat.le_add_right fee _).trans (hf.trans (prefixFees_mono _ (Nat.succ_le_succ htend)))
          simp only [List.length_cons, Nat.succ_mul]
          omega

/-- A crossed cached precision witnesses ambiguity in the full head/level family.
Consequently all charges through the final width fit the common retry budget. -/
private theorem crossedFees_le (E : ℕ → Set ℝ) (w : ℝ) (u A : ℕ)
    (hcross : ∀ t < u, w ∈ E t) :
    (prefixFees (fun b => 680*(A+b)^5) (u+1) : ℝ≥0∞) ≤
      680 * stageBudget E (A+1) 5 w := by
  let fee (b : ℕ) (_ : ℝ) : ℝ≥0∞ := ↑(680*(A+b)^5 : ℕ)
  have hprefix : (prefixFees (fun b => 680*(A+b)^5) (u+1):ℝ≥0∞) ≤ executedCharge E fee w := by
    simp only [prefixFees, Finset.sum_range_succ', Nat.cast_add, Nat.cast_sum]
    rw [add_comm]
    change fee 0 w + (∑ j ∈ Finset.range u, fee (j+1) w) ≤ fee 0 w + _
    apply add_le_add_right
    calc
      _ = ∑ j ∈ Finset.range u, (retryEvent E j).indicator (fee (j+1)) w := by
        apply Finset.sum_congr rfl
        intro j hj
        apply (Set.indicator_of_mem _ _).symm
        exact mem_iInter.2 fun x : Fin (j+1) => hcross x.val (by have := Finset.mem_range.1 hj; omega)
      _ ≤ _ := sum_le_tsum _
  have hcast (r : ℕ) : ENNReal.ofReal ((A+1+r:ℝ)^5) = ↑((A+1+r)^5:ℕ) := by
    rw [← ENNReal.ofReal_natCast ((A+1+r)^5)]
    norm_cast
  apply hprefix.trans (executedCharge_le E E fee 680 (A+1) 5 w (fun _ => Set.Subset.rfl) ?_ ?_)
  · have he := hcast 0
    simp only [Nat.cast_zero, add_zero] at he
    rw [he]
    dsimp only [fee]
    exact_mod_cast Nat.mul_le_mul_left 680 (Nat.pow_le_pow_left (show A+0 ≤ A+1 by omega) 5)
  · intro r
    rw [hcast]
    have hf : A + (r+1) = A+1+r := by omega
    dsimp only [fee]
    rw [hf, Nat.cast_mul, Nat.cast_ofNat]

open ChargedBF16Call ChargedReader

def familyBase {H : Type*} [Fintype H] (d k : ℕ) (B : H → ℚ) : ℕ :=
  Finset.univ.sup (fun h => markBase d k (B h))

/-- On any entered row, any list without duplicate head/level tests runs exactly the
metered integer stages. The full list of possible tests pays at most HJ copies of
the same prefix budget, including bit acquisition and repeated successful checks. -/
theorem ae_metered_installed {H κ : Type*} [Fintype H] {d n : ℕ}
    (input : Data H κ n d) (p : Parameters H) (k : ℕ) (hd : 0 < d) (hB : ∀ h, 1 ≤ p.upper h) :
    ∀ᵐ z ∂seedMeasure p n k, ∀ (i : Fin n) (birth : Fin (k+1)), z.1 ∈ entered p k birth i →
    let w := localWord p k z birth i
    let stages := fun q : H × Fin (k+1) => meteredMark d (fixedCap d) k (input.numerator q.1 i)
      birth q.2 (p.upper q.1)
    let answer := fun q : H × Fin (k+1) => completeTest p input.weight (assembled p n k z) q.2 q.1 i
    ∃ R, ∀ qs : List (H × Fin (k+1)), qs.Nodup → ∃ c fee,
      meteredChecks stages (uniformBit w) R qs PrefixCache.empty = some (qs.map answer, c, fee) ∧
      (fee:ℝ≥0∞) ≤ (Fintype.card H * (k+1) : ℕ) * 680 *
        markFee input p k (familyBase d k p.upper+1) 5 birth i w := by
  filter_upwards [ae_cached_installed_checks input p k hd hB,
    (measurePreserving_snd (μ := ChargedGapLaw.gapSeedsLaw n (cutoffs p n k))).quasiMeasurePreserving.ae
      (ChargedGapLaw.ae_validLocals n (cutoffs p n k))] with z hcache hlocal
  intro i birth hb w stages answer
  obtain ⟨R,hR⟩ := hcache i birth hb
  refine ⟨R,fun qs hnodup => ?_⟩
  obtain ⟨c,hc,_,_,hcross⟩ := hR qs
  let A := familyBase d k p.upper
  let F := fun b : ℕ => 680*(A+b)^5
  have hu : w ∈ Ioc (0:ℝ) 1 := hlocal (cutoffIndex p n k birth).castSucc i
  have hzero : (⟨0,prefixWord 0 w⟩ : PrefixCache) = PrefixCache.empty := by
    have he := readPrefix_uniform w hu 0
    change 0 = prefixWord 0 w at he
    rw [← he]
    rfl
  have hstage : (fun (q : H × Fin (k+1)) b v => (stages q b v).1) =
      fun q => markStage (input.numerator q.1 i) d (fixedCap d) (n+1) (target p k) k birth q.2 (p.upper q.1) := by
    funext q b v
    exact meteredMark_value _ _ _ _ _ _ _ _ _ _ _ (zero_lt_one.trans_le (hB _))
  have bound (q : H × Fin (k+1)) (b : ℕ) : (stages q b (prefixWord b w)).2 ≤ F b := by
    apply (meteredMark_work (input.query q.1) (input.poolKey i) input.refKey k birth q.2 _ b _).trans
    apply Nat.mul_le_mul_left
    apply Nat.pow_le_pow_left
    exact Nat.add_le_add_right (Finset.le_sup (s:=Finset.univ) (f:=fun h => markBase d k (p.upper h))
      (Finset.mem_univ q.1)) b
  obtain ⟨fee,hfee,_,hbound⟩ := meteredChecks_spec stages w F bound R qs 0
    (last:=c) (answers:=qs.map answer) (by rw [hzero,hstage]; exact hc)
  refine ⟨c,fee,by simpa only [hzero] using hfee,?_⟩
  let E := markAmbiguity (fun h => input.numerator h i) p.upper d (fixedCap d) (n+1) (target p k) k birth
  have hbudget := crossedFees_le E w c.width A hcross
  have hlen : qs.length ≤ Fintype.card H * (k+1) := by simpa using hnodup.length_le_card
  have hnat := hbound.trans (Nat.mul_le_mul_right _ hlen)
  calc
    (fee:ℝ≥0∞) ≤ (Fintype.card H * (k+1) : ℕ) * (prefixFees F (c.width+1):ℝ≥0∞) := by exact_mod_cast hnat
    _ ≤ (Fintype.card H * (k+1) : ℕ) * (680 * stageBudget E (A+1) 5 w) := mul_le_mul_right hbudget _
    _ = _ := (mul_assoc ..).symm

end KVReads.SharedMarks.ChargedMarkWork
