module

public import KVReads.SharedMarks.ChargedBitsPower
public import Mathlib.Analysis.SpecificLimits.Normed

/-! # Cached fair prefixes and the cost of ambiguous comparisons

The binary representation uses right-closed dyadic cells. A stage compares
only rational endpoints. The same prefix is used by every comparison in
that stage; its next bit chooses one of two equiprobable subcells.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedBits

/-- `j` is the integer encoded by the bits read so far. -/
def cellBox (b : ℕ) (j : ℤ) : Box :=
  ⟨(j : ℚ) / scale b, ((j : ℚ) + 1) / scale b⟩

noncomputable def cell (b : ℕ) (j : ℤ) : Set ℝ :=
  Ioc ((j : ℝ) / 2^b) (((j : ℝ) + 1) / 2^b)

/-- The integer prefix of a reference uniform. This projection is used
only to prove the law of inputs to the rational comparison program. -/
noncomputable def prefixWord (b : ℕ) (w : ℝ) : ℤ := ⌈w * (2:ℝ)^b⌉ - 1

theorem prefixWord_iff (b : ℕ) (w : ℝ) (j : ℤ) :
    prefixWord b w = j ↔ w ∈ cell b j := by
  unfold prefixWord cell
  rw [sub_eq_iff_eq_add, Int.ceil_eq_iff]
  simp only [Int.cast_add, Int.cast_one, add_sub_cancel_right, mem_Ioc]
  rw [div_lt_iff₀ (by positivity), le_div_iff₀ (by positivity)]

theorem prefix_mem (b : ℕ) (w : ℝ) : w ∈ cell b (prefixWord b w) :=
  (prefixWord_iff b w _).mp rfl

/-- All words of the given length have the fair-coin cylinder mass. -/
theorem prefix_mass (b : ℕ) (j : Fin (2^b)) :
    intervalLaw 0 1 {w | prefixWord b w = (j.val : ℤ)} = ENNReal.ofReal (1 / (2:ℝ)^b) := by
  have he : {w | prefixWord b w = (j.val : ℤ)} = cell b (j.val : ℤ) := by
    ext w; exact prefixWord_iff b w _
  have hu : ((j.val : ℝ) + 1) / (2:ℝ)^b ≤ 1 := by
    rw [div_le_one (by positivity)]
    exact_mod_cast j.isLt
  rw [he, cell, intervalLaw_subinterval (by norm_num) (by positivity) (by simpa using hu)]
  congr 1
  push_cast
  ring

/-- Conditioning on any old prefix, the next appended bit is fair. -/
theorem prefix_fair_child (b : ℕ) (j : ℤ) (bit : Bool) :
    intervalLaw ((j:ℝ)/2^b) (((j:ℝ)+1)/2^b) (cell (b+1) (2*j + if bit then 1 else 0)) =
      ENNReal.ofReal (1 / 2 : ℝ) := by
  have hd : (0:ℝ) < 2 ^ b := by positivity
  have hpos : (j:ℝ)/2^b < ((j:ℝ)+1)/2^b := (div_lt_div_iff_of_pos_right hd).mpr (by linarith)
  cases bit <;> simp only [cell, Bool.false_eq_true, ↓reduceIte, Int.cast_add, Int.cast_mul,
    Int.cast_ofNat, Int.cast_zero, Int.cast_one, pow_succ] <;>
    rw [intervalLaw_subinterval hpos (by apply (div_le_div_iff₀ hd (by positivity)).mpr; nlinarith [hd])
      (by apply (div_le_div_iff₀ (by positivity) hd).mpr; nlinarith [hd])] <;>
    congr 1 <;> field_simp <;> ring

def Box.Contains (box : Box) (x : ℝ) : Prop := (box.lo : ℝ) ≤ x ∧ x ≤ (box.hi : ℝ)

private theorem cell_contains (b : ℕ) (w : ℝ) : (cellBox b (prefixWord b w)).Contains w := by
  have h := prefix_mem b w
  dsimp [Box.Contains, cellBox, scale]
  push_cast
  exact ⟨h.1.le, h.2⟩

private theorem cell_width (b : ℕ) (j : ℤ) : (cellBox b j).width = ulp b := by
  dsimp [Box.width, cellBox, ulp]
  ring

/-- Equality at the threshold is a hit. All successful decisions follow
from disjoint or touching bounds on integer/rational grid points. -/
def certify (sample threshold : Box) : Option Bool :=
  if sample.hi ≤ threshold.lo then some true
  else if threshold.hi < sample.lo then some false else none

theorem certify_sound {sample threshold : Box} {w c : ℝ}
    (hs : sample.Contains w) (ht : threshold.Contains c) {bit : Bool}
    (h : certify sample threshold = some bit) : bit = decide (w ≤ c) := by
  by_cases lo : sample.hi ≤ threshold.lo
  · have hlo : (sample.hi : ℝ) ≤ threshold.lo := by exact_mod_cast lo
    have hwc := hs.2.trans (hlo.trans ht.1)
    simpa [certify, lo, hwc] using h.symm
  · by_cases hi : threshold.hi < sample.lo
    · have hhi : (threshold.hi : ℝ) < sample.lo := by exact_mod_cast hi
      have hwc : ¬ w ≤ c := (ht.2.trans_lt (hhi.trans_le hs.1)).not_ge
      simpa [certify, lo, hi, hwc] using h.symm
    · simp [certify, lo, hi] at h

theorem certify_ambiguous {sample threshold : Box} {w c : ℝ}
    (hs : sample.Contains w) (ht : threshold.Contains c) (h : certify sample threshold = none) :
    w ∈ Icc (c - (sample.width + threshold.width : ℚ)) (c + (sample.width + threshold.width : ℚ)) := by
  have h1 : ¬ sample.hi ≤ threshold.lo := by intro false'; simp [certify, false'] at h
  have h2 : ¬ threshold.hi < sample.lo := by intro false'; simp [certify, h1, false'] at h
  have h1' : (threshold.lo : ℝ) ≤ sample.hi := by exact_mod_cast (le_of_not_ge h1)
  have h2' : (sample.lo : ℝ) ≤ threshold.hi := by exact_mod_cast (le_of_not_gt h2)
  obtain ⟨hs₁, hs₂⟩ := hs
  obtain ⟨ht₁, ht₂⟩ := ht
  dsimp only [Box.width, mem_Icc]
  push_cast
  constructor <;> linarith

/-- A rational comparison against a survival power. Ranks past the
truncation boundary require no power or random test. -/
def gapTest (b : ℕ) (j : ℤ) (q : ℚ) (m k : ℕ) : Option Bool :=
  if k ≤ m then certify (cellBox b j) (survivalBox b q k) else some false

/-- Abort the current precision if a visited midpoint is ambiguous. -/
def stageSearch (test : ℕ → Option Bool) : ℕ → ℕ → Option ℕ
  | 0, lo => some lo
  | d + 1, lo =>
    let mid := lo + 2^d
    match test mid with
    | none => none
    | some bit => stageSearch test d (if bit then mid else lo)

private theorem stageSearch_sound {test : ℕ → Option Bool} {target : ℕ → Bool}
    (hs : ∀ i v, test i = some v → v = target i) (d lo answer : ℕ)
    (h : stageSearch test d lo = some answer) : answer = (bisect target d lo).1 := by
  induction d generalizing lo with
  | zero => simpa [bisect, stageSearch] using h.symm
  | succ d ih =>
    cases ht : test (lo + 2^d) with
    | none => simp [stageSearch, ht] at h
    | some v =>
      simp only [stageSearch, ht] at h
      simpa [bisect, ← hs _ _ ht] using ih _ h

private theorem stageSearch_none {test : ℕ → Option Bool} (d lo : ℕ)
    (h : stageSearch test d lo = none) : ∃ k, test k = none := by
  induction d generalizing lo with
  | zero => simp [stageSearch] at h
  | succ d ih =>
    cases ht : test (lo + 2^d) with
    | none => exact ⟨_, ht⟩
    | some v => exact ih _ (by simpa [stageSearch, ht] using h)

def gapStage (q : ℚ) (m b : ℕ) (j : ℤ) : Option ℕ :=
  stageSearch (gapTest b j q m) (addressBits m) 0

private theorem power_contains {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (b k : ℕ) :
    (survivalBox b q k).Contains ((q:ℝ)^k) := by
  obtain ⟨_, hl, hh, _⟩ := (survivalBox_spec h₀ h₁ b k).1
  exact ⟨by exact_mod_cast hl, by exact_mod_cast hh⟩

theorem gapStage_sound {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m b : ℕ) (w : ℝ)
    {g : ℕ} (h : gapStage q m b (prefixWord b w) = some g) : g = inverse q w m := by
  apply stageSearch_sound (test := gapTest b (prefixWord b w) q m) _ _ _ _ h
  intro k v hv
  by_cases hk : k ≤ m
  · simp only [gapTest, hk, ↓reduceIte] at hv
    simpa [hk] using certify_sound (cell_contains b w) (power_contains h₀ h₁ b k) hv
  · simpa [gapTest, hk] using hv.symm

theorem gapStage_near {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m b : ℕ) (w : ℝ)
    (h : gapStage q m b (prefixWord b w) = none) :
    ∃ k : Fin (m+1), w ∈ Icc (((q:ℝ)^k.val) - (3*m+1) / 2^b)
                              (((q:ℝ)^k.val) + (3*m+1) / 2^b) := by
  obtain ⟨k, hk⟩ := stageSearch_none _ _ h
  by_cases hm : k ≤ m
  · simp only [gapTest, hm, ↓reduceIte] at hk
    have ha := certify_ambiguous (cell_contains b w) (power_contains h₀ h₁ b k) hk
    rw [cell_width] at ha
    have hw := (survivalBox_spec h₀ h₁ b k).2
    have hwide : ulp b + (survivalBox b q k).width ≤ (3*(m:ℚ)+1) * ulp b := by
      have hkm : (k:ℚ) ≤ m := by exact_mod_cast hm
      by_cases hz : k = 0
      · subst k; simp only [↓reduceIte, zero_mul] at hw
        nlinarith [mul_nonneg (show (0:ℚ) ≤ m by positivity) (ulp_pos b).le]
      · simp only [hz, ↓reduceIte] at hw
        nlinarith [mul_le_mul_of_nonneg_right hkm (ulp_pos b).le, ulp_pos b]
    have hwreal : ((ulp b + (survivalBox b q k).width : ℚ) : ℝ) ≤ (3*m+1) / 2^b := by
      simpa [ulp, scale, div_eq_mul_inv] using (Rat.cast_le (K := ℝ)).mpr hwide
    exact ⟨⟨k, Nat.lt_succ_of_le hm⟩, (sub_le_sub_left hwreal _).trans ha.1,
      ha.2.trans (add_le_add_right hwreal _)⟩
  · simp [gapTest, hm] at hk

/-- Finite union bound valid for any fixed family of cuts, including
thresholds outside the support. -/
theorem near_cuts_mass {ι : Type*} [Fintype ι] (cut : ι → ℝ) (δ : ℝ) :
    intervalLaw 0 1 (⋃ i, Icc (cut i - δ) (cut i + δ)) ≤
      ENNReal.ofReal ((Fintype.card ι : ℝ) * (2 * δ)) := by
  have hu : intervalLaw 0 1 = volume.restrict (Ioc (0:ℝ) 1) := by
    simp [intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
  rw [hu, ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_natCast]
  apply (measure_iUnion_fintype_le _ _).trans
  calc
    _ ≤ ∑ _i : ι, ENNReal.ofReal (2*δ) := Finset.sum_le_sum fun i _ =>
      (Measure.restrict_le_self _).trans (by rw [Real.volume_Icc]; apply le_of_eq; congr 1; ring)
    _ = _ := by simp [nsmul_eq_mul]

theorem gapStage_tail {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m b : ℕ) :
    intervalLaw 0 1 {w | gapStage q m b (prefixWord b w) = none} ≤
      ENNReal.ofReal (8 * (m+1:ℝ)^2 / 2^b) := by
  let δ : ℝ := (3*m+1) / 2^b
  have h := near_cuts_mass (fun i : Fin (m+1) => (q:ℝ)^i.val) δ
  apply (measure_mono (t := ⋃ i : Fin (m+1), Icc ((q:ℝ)^i.val-δ) ((q:ℝ)^i.val+δ)) ?_).trans
    (h.trans (ENNReal.ofReal_le_ofReal ?_))
  · intro w hw
    exact mem_iUnion.mpr (gapStage_near h₀ h₁ m b w hw)
  · simp only [Fintype.card_fin, Nat.cast_add, Nat.cast_one, δ]
    rw [← mul_div_assoc, ← mul_div_assoc, div_le_div_iff_of_pos_right (by positivity)]
    nlinarith [sq_nonneg (m:ℝ), show (0:ℝ) ≤ m by positivity]

/-- Reusing the prefix and starting at `2*addressBits(n)+5` removes every
length-dependent factor from the extra-bit tail. -/
theorem gap_extra_tail {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) {m n : ℕ} (hm : m ≤ n) (r : ℕ) :
    let b := 2*addressBits n + 5 + r
    intervalLaw 0 1 {w | gapStage q m b (prefixWord b w) = none} ≤
      ENNReal.ofReal (1 / (4 * (2:ℝ)^r)) := by
  apply (gapStage_tail h₀ h₁ _ _).trans
  apply ENNReal.ofReal_le_ofReal
  have hw : (m:ℝ)+1 ≤ (2:ℝ)^addressBits n := by
    exact_mod_cast Nat.le_trans (Nat.succ_le_succ hm) (lt_addressWidth n)
  have hsq := pow_le_pow_left₀ (by positivity) hw 2
  rw [pow_add, pow_add, Nat.mul_comm 2 _, pow_mul]
  rw [show (2:ℝ)^5 = 32 by norm_num]
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  nlinarith only [mul_le_mul_of_nonneg_right hsq (show (0:ℝ) ≤ 2^r by positivity)]

/-- Shared local marks use the same binary prefix at every fixed planned
threshold. This covers an arbitrary finite family of directed enclosures. -/
theorem mark_stage_tail {ι : Type*} [Fintype ι] (cut : ι → ℝ) (boxes : ι → Box) (b : ℕ)
    (contains : ∀ i, (boxes i).Contains (cut i))
    (width : ∀ i, (boxes i).width ≤ ulp b) :
    intervalLaw 0 1 {w | ∃ i, certify (cellBox b (prefixWord b w)) (boxes i) = none} ≤
      ENNReal.ofReal (4 * Fintype.card ι / (2:ℝ)^b) := by
  let δ : ℝ := 2 / 2^b
  apply (measure_mono (t := ⋃ i, Icc (cut i - δ) (cut i + δ)) ?_).trans
    ((near_cuts_mass cut δ).trans (le_of_eq ?_))
  · rintro w ⟨i, hi⟩
    have ha := certify_ambiguous (cell_contains b w) (contains i) hi
    rw [cell_width] at ha
    have hq : ulp b + (boxes i).width ≤ 2 * ulp b := by linarith [width i]
    have hr : ((ulp b + (boxes i).width : ℚ) : ℝ) ≤ δ := by
      simpa [δ, ulp, scale, div_eq_mul_inv] using (Rat.cast_le (K := ℝ)).mpr hq
    exact mem_iUnion.mpr ⟨i, (sub_le_sub_left hr _).trans ha.1,
      ha.2.trans (add_le_add_right hr _)⟩
  · congr 1
    dsimp [δ]
    ring

/-- The search states at every possible remaining length use the same
complete cut set. A single bound therefore pays even for choosing that
length from the previous proposals. -/
theorem gap_uniform_tail {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (n r : ℕ) :
    let b := 2*addressBits n + 5 + r
    intervalLaw 0 1 {w | ∃ m ≤ n, gapStage q m b (prefixWord b w) = none} ≤
      ENNReal.ofReal (1 / (4 * (2:ℝ)^r)) := by
  let b := 2*addressBits n + 5 + r
  let δ := (3*(n:ℝ)+1) / 2^b
  have h := near_cuts_mass (fun i : Fin (n+1) => (q:ℝ)^i.val) δ
  apply (measure_mono (t := ⋃ i : Fin (n+1), Icc ((q:ℝ)^i.val-δ) ((q:ℝ)^i.val+δ)) ?_).trans
    (h.trans (ENNReal.ofReal_le_ofReal ?_))
  · rintro w ⟨m,hm,hw⟩
    obtain ⟨i,hi⟩ := gapStage_near h₀ h₁ m b w hw
    have hmn : (m:ℝ) ≤ n := by exact_mod_cast hm
    have hδ : (3*(m:ℝ)+1) / 2^b ≤ δ := by unfold δ; gcongr
    exact mem_iUnion.mpr ⟨⟨i.val,by omega⟩, (sub_le_sub_left hδ _).trans hi.1,
      hi.2.trans (add_le_add_right hδ _)⟩
  · have hw : (n:ℝ)+1 ≤ (2:ℝ)^addressBits n := by exact_mod_cast lt_addressWidth n
    have hsq := pow_le_pow_left₀ (by positivity) hw 2
    simp only [Fintype.card_fin, Nat.cast_add, Nat.cast_one, δ, b, pow_add,
      show 2 * addressBits n = addressBits n * 2 by omega, pow_mul, show (2:ℝ)^5 = 32 by norm_num]
    rw [← mul_div_assoc, ← mul_div_assoc]
    apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
    have hk : (n+1:ℝ) * (2 * (3*n+1)) ≤ 8 * ((2:ℝ)^addressBits n)^2 := by
      nlinarith [sq_nonneg (n:ℝ), show (0:ℝ) ≤ n by positivity]
    nlinarith only [mul_le_mul_of_nonneg_right hk (show (0:ℝ) ≤ 2^r by positivity)]

end KVReads.SharedMarks.ChargedBits
