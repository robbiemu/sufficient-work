module

public import KVReads.SharedMarks.ChargedExpCost
public import KVReads.SharedMarks.ChargedWords

/-! Exact shifted BF16 dots and paid extrema endpoints. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedScores

open KVReads.Moments.Parity (FiniteBF16)
open KVReads.SharedMarks.ChargedExp

set_option exponentiation.threshold 512

/-- A signed BF16 coordinate in units of its least positive subnormal. -/
def units (x : FiniteBF16) : ℤ :=
  let e := x.biasedExponent.val
  let m := if e = 0 then x.fraction.val else (128+x.fraction.val)*2^(e-1)
  if x.negative then -(m:ℤ) else (m:ℤ)

theorem units_exact (x : FiniteBF16) : x.toRat = (units x : ℚ)/2^133 := by
  rcases x with ⟨s,e,f⟩
  by_cases he : e = 0
  · subst e
    cases s <;> simp [FiniteBF16.toRat, units, div_eq_mul_inv]
  · have hp : 1 ≤ e.val := Nat.one_le_iff_ne_zero.mpr (fun a => he (Fin.ext a))
    have he' : e.val ≠ 0 := Nat.ne_zero_of_lt hp
    have hs : ((e.val-1:ℕ):ℤ) = (e.val:ℤ)-1 := by rw [Nat.cast_sub hp]; norm_num
    have hw : (2:ℚ)^((e.val:ℤ)-134) = (2:ℚ)^(e.val-1) / 2^133 := by
      rw [show (e.val:ℤ)-134 = ((e.val-1:ℕ):ℤ)-133 by rw [hs]; ring, zpow_sub₀ (by norm_num)]
      norm_cast
    cases s <;> simp [FiniteBF16.toRat, units, he, he', hw] <;> ring

abbrev Key (d : ℕ) := Fin d → FiniteBF16

/-- All products share the 2^-266 lattice. Subtracting the reference before
multiplication gives exactly the same shifted dot. -/
def shiftedDot {d : ℕ} (q k ref : Key d) : ChargedExp.Dyadic :=
  ⟨∑ j, units (q j) * (units (k j) - units (ref j)), 266⟩

theorem shiftedDot_value {d : ℕ} (q k ref : Key d) :
    (shiftedDot q k ref).value = ∑ j, (q j).toRat * ((k j).toRat - (ref j).toRat) := by
  simp only [shiftedDot, ChargedExp.Dyadic.value, Int.cast_sum, Int.cast_mul, Int.cast_sub, units_exact,
    Finset.sum_div]
  exact Finset.sum_congr rfl fun i _ => by norm_num; ring

theorem shiftedDot_score {d : ℕ} (q k ref : Key d) :
    score (shiftedDot q k ref) d =
    (∑ j, ((q j).toRat : ℝ) * ((k j).toRat : ℝ)) / Real.sqrt d -
      (∑ j, ((q j).toRat : ℝ) * ((ref j).toRat : ℝ)) / Real.sqrt d := by
  rw [score, shiftedDot_value]
  push_cast
  simp only [mul_sub, Finset.sum_sub_distrib, sub_div]

@[simp] theorem shiftedDot_reference {d : ℕ} (q ref : Key d) :
    (shiftedDot q ref ref).numerator = 0 := by simp [shiftedDot]

def bfCap : ℕ := 255 * 2^120

def fixedCap (d : ℕ) : ℕ := 2*d*bfCap^2+1

private theorem bf_abs (x : FiniteBF16) : |(x.toRat : ℝ)| ≤ (bfCap : ℝ) := by
  have h := (ChargedWords.bf16_range x).1
  norm_num [bfCap, ChargedWords.bfMax] at h ⊢
  exact h

theorem shiftedDot_abs {d : ℕ} (q k ref : Key d) :
    |((shiftedDot q k ref).value:ℝ)| ≤ 2*d*(bfCap:ℝ)^2 := by
  rw [shiftedDot_value]
  push_cast
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  calc
    _ ≤ ∑ _j : Fin d, (bfCap:ℝ) * (bfCap+bfCap:ℝ) := by
      apply Finset.sum_le_sum
      intro j _
      rw [abs_mul]
      exact mul_le_mul (bf_abs _) ((abs_sub _ _).trans (add_le_add (bf_abs _) (bf_abs _)))
        (abs_nonneg _) (by positivity)
    _ = _ := by simp; ring

theorem fixedCap_spec {d : ℕ} (hd : 0 < d) (q k ref : Key d) :
    |score (shiftedDot q k ref) d|+1 ≤ fixedCap d := by
  have hd1 : (1:ℝ) ≤ d := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hd.ne'
  have hs : (1:ℝ) ≤ Real.sqrt d := by simpa using Real.sqrt_le_sqrt hd1
  unfold score
  rw [abs_div, abs_of_nonneg (Real.sqrt_nonneg _)]
  have h := (div_le_self (abs_nonneg _) hs).trans (shiftedDot_abs q k ref)
  unfold fixedCap
  push_cast
  linarith only [h]

/-- The exact numerator length is bounded solely by data format and key dimension. -/
theorem shiftedDot_input_width {d : ℕ} (q k ref : Key d) :
    inputWidth (shiftedDot q k ref) ≤ (2*d*bfCap^2*2^266).size := by
  apply Nat.size_le_size
  let A := (shiftedDot q k ref).numerator
  have h := shiftedDot_abs q k ref
  change |(((A:ℚ)/2^266 : ℚ):ℝ)| ≤ _ at h
  push_cast at h
  rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < 2^266)] at h
  have h1 := (div_le_iff₀ (by positivity)).mp h
  have hZ : |A| ≤ (2:ℤ)*d*(bfCap:ℤ)^2*2^266 := by exact_mod_cast h1
  rw [← Int.natCast_natAbs] at hZ
  exact_mod_cast hZ

def lowKey {d : ℕ} (q lo hi : Key d) (j : Fin d) : FiniteBF16 :=
  if (q j).toRat < 0 then hi j else lo j

def highKey {d : ℕ} (q lo hi : Key d) (j : Fin d) : FiniteBF16 :=
  if (q j).toRat < 0 then lo j else hi j

theorem extrema_scores {d : ℕ} (q k ref lo hi : Key d)
    (hl : ∀ j, (lo j).toRat ≤ (k j).toRat) (hh : ∀ j, (k j).toRat ≤ (hi j).toRat) :
    score (shiftedDot q (lowKey q lo hi) ref) d ≤ score (shiftedDot q k ref) d ∧
    score (shiftedDot q k ref) d ≤ score (shiftedDot q (highKey q lo hi) ref) d := by
  have hpair (j : Fin d) :
      (q j).toRat*((lowKey q lo hi j).toRat-(ref j).toRat) ≤ (q j).toRat*((k j).toRat-(ref j).toRat) ∧
      (q j).toRat*((k j).toRat-(ref j).toRat) ≤ (q j).toRat*((highKey q lo hi j).toRat-(ref j).toRat) := by
    by_cases hq : (q j).toRat < 0
    · simp only [lowKey, highKey, hq, ↓reduceIte]
      exact ⟨mul_le_mul_of_nonpos_left (sub_le_sub_right (hh j) _) hq.le,
        mul_le_mul_of_nonpos_left (sub_le_sub_right (hl j) _) hq.le⟩
    · simp only [lowKey, highKey, hq, ↓reduceIte]
      exact ⟨mul_le_mul_of_nonneg_left (sub_le_sub_right (hl j) _) (le_of_not_gt hq),
        mul_le_mul_of_nonneg_left (sub_le_sub_right (hh j) _) (le_of_not_gt hq)⟩
  simp only [score, shiftedDot_value]
  exact ⟨div_le_div_of_nonneg_right (Rat.cast_le.mpr (Finset.sum_le_sum fun j _ => (hpair j).1)) (Real.sqrt_nonneg _),
    div_le_div_of_nonneg_right (Rat.cast_le.mpr (Finset.sum_le_sum fun j _ => (hpair j).2)) (Real.sqrt_nonneg _)⟩

/-- Header bounds are computed from the query, reference, and the two published
coordinate-extrema vectors. The finite-format precision makes the lower bound positive. -/
def endpoints {d : ℕ} (q ref lo hi : Key d) : ℚ × ℚ :=
  let C := fixedCap d
  ((enclosure (shiftedDot q (lowKey q lo hi) ref) d C (2*C+1)).lower,
   (enclosure (shiftedDot q (highKey q lo hi) ref) d C (2*C+1)).upper)

theorem endpoints_sound {d : ℕ} (hd : 0 < d) (q k ref lo hi : Key d)
    (hl : ∀ j, (lo j).toRat ≤ (k j).toRat) (hh : ∀ j, (k j).toRat ≤ (hi j).toRat) :
    0 < (endpoints q ref lo hi).1 ∧
    ((endpoints q ref lo hi).1 : ℝ) ≤ Real.exp (score (shiftedDot q k ref) d) ∧
    Real.exp (score (shiftedDot q k ref) d) ≤ ((endpoints q ref lo hi).2 : ℝ) := by
  have h := extrema_scores q k ref lo hi hl hh
  have hlo := fixedCap_spec hd q (lowKey q lo hi) ref
  have hhi := fixedCap_spec hd q (highKey q lo hi) ref
  exact ⟨positive_initial_lower _ _ _ hd hlo,
    (enclosure_sound _ d _ _ hd hlo).1.trans (Real.exp_le_exp.mpr h.1),
    (Real.exp_le_exp.mpr h.2).trans (enclosure_sound _ d _ _ hd hhi).2.1⟩


/-- The two vectors retained by the writer for each visible prefix. -/
structure Extrema (d : ℕ) where
  lo : Key d
  hi : Key d

def Extrema.covers {d : ℕ} (e : Extrema d) (k : Key d) : Prop :=
  (∀ j, (e.lo j).toRat ≤ (k j).toRat) ∧ (∀ j, (k j).toRat ≤ (e.hi j).toRat)

def Extrema.append {d : ℕ} (e : Extrema d) (k : Key d) : Extrema d :=
  ⟨fun j => if (k j).toRat < (e.lo j).toRat then k j else e.lo j,
   fun j => if (e.hi j).toRat < (k j).toRat then k j else e.hi j⟩

theorem Extrema.append_new {d : ℕ} (e : Extrema d) (k : Key d) : (e.append k).covers k := by
  constructor <;> intro j <;> simp only [Extrema.append] <;> split <;> first | exact le_rfl | order

theorem Extrema.append_old {d : ℕ} (e : Extrema d) (k t : Key d) (h : e.covers t) :
    (e.append k).covers t := by
  obtain ⟨hlo,hhi⟩ := h
  constructor
  · intro j
    simp only [Extrema.append]
    split
    · rename_i h; exact h.le.trans (hlo j)
    · exact hlo j
  · intro j
    simp only [Extrema.append]
    split
    · rename_i h; exact (hhi j).trans h.le
    · exact hhi j

def header {d : ℕ} (ref : Key d) (pool : List (Key d)) : Extrema d :=
  pool.foldl Extrema.append ⟨ref,ref⟩

theorem header_append {d : ℕ} (ref : Key d) (pool : List (Key d)) (k : Key d) :
    header ref (pool++[k]) = (header ref pool).append k := by simp [header, List.foldl_append]

private theorem fold_covers {d : ℕ} (pool : List (Key d)) (start : Extrema d) :
    (∀ t, start.covers t → (pool.foldl Extrema.append start).covers t) ∧
    (∀ t ∈ pool, (pool.foldl Extrema.append start).covers t) := by
  induction pool generalizing start with
  | nil => simp
  | cons a xs ih =>
    obtain ⟨hOld, hIn⟩ := ih (start.append a)
    refine ⟨fun t ht => hOld t (start.append_old a t ht), ?_⟩
    intro t hmem
    rcases List.mem_cons.mp hmem with rfl | ht
    · exact hOld _ (start.append_new _)
    · exact hIn t ht

theorem header_covers {d : ℕ} (ref : Key d) (pool : List (Key d)) (k : Key d)
    (hmem : k ∈ ref :: pool) : (header ref pool).covers k := by
  obtain ⟨hOld, hIn⟩ := fold_covers pool (⟨ref,ref⟩ : Extrema d)
  rcases List.mem_cons.mp hmem with rfl | ht
  · exact hOld _ ⟨fun _ => le_rfl, fun _ => le_rfl⟩
  · exact hIn _ ht

theorem header_endpoints_sound {d : ℕ} (hd : 0 < d) (q ref : Key d) (pool : List (Key d))
    (k : Key d) (hmem : k ∈ ref :: pool) :
    let e := header ref pool
    let ab := endpoints q ref e.lo e.hi
    0 < ab.1 ∧ (ab.1:ℝ) ≤ Real.exp (score (shiftedDot q k ref) d) ∧
      Real.exp (score (shiftedDot q k ref) d) ≤ (ab.2:ℝ) := by
  obtain ⟨hl,hh⟩ := header_covers ref pool k hmem
  exact endpoints_sound hd q k ref _ _ hl hh


/-- This width depends only on the format and the fixed key dimension. -/
def formatSetup (d : ℕ) : ℕ := (2*d*bfCap^2*2^266).size + 266 + d.size + 6*fixedCap d + 20

theorem shiftedDot_work {d : ℕ} (q k ref : Key d) (r : ℕ) :
    (enclosureRun (shiftedDot q k ref) d (fixedCap d) r).2 ≤ 640*(formatSetup d+r)^5 := by
  apply (enclosureRun_work ..).trans
  have h := shiftedDot_input_width q k ref
  simp only [setupWidth, formatSetup, shiftedDot]
  gcongr
  exact h

/-- Positive approximate row weights on a common dyadic grid for dense completion. -/
def rowWeight {d : ℕ} (q k ref : Key d) (a : ℚ) : ℚ :=
  denseWeight (shiftedDot q k ref) d (fixedCap d) a

@[simp] theorem rowWeight_reference {d : ℕ} (q ref : Key d) (a : ℚ) : rowWeight q ref ref a = 1 :=
  denseWeight_zero _ _ _ _ (shiftedDot_reference ..)

theorem rowWeight_sound {d : ℕ} (hd : 0 < d) (q k ref : Key d) (a : ℚ) (ha : 0 < a) :
    0 < rowWeight q k ref a ∧
    |(rowWeight q k ref a : ℝ) - Real.exp (score (shiftedDot q k ref) d)| ≤ (a:ℝ)/1024 :=
  denseWeight_sound _ _ _ _ ha hd (fixedCap_spec hd q k ref)

/-- The fallback can take its mass floor from the paid header and produce actual
binary32 words for arbitrary BF16 values. -/
theorem dense_head_word {d : ℕ} (hd : 0 < d) {ι κ : Type*} [Fintype ι] [Nonempty ι] [Fintype κ]
    (q ref : Key d) (keys : ι → Key d) (pool : List (Key d)) (mem : ∀ i, keys i ∈ ref :: pool)
    (v : ι → κ → FiniteBF16) :
    let e := header ref pool
    let a := (endpoints q ref e.lo e.hi).1
    let w := fun i => Real.exp (score (shiftedDot q (keys i) ref) d)
    let weights := fun i => rowWeight q (keys i) ref a
    ‖ChargedWords.decoded (ChargedWords.denseWords weights v) -
        ChargedWords.mean w (ChargedWords.values v)‖ ≤ ChargedWords.rms w (ChargedWords.values v)/20 := by
  dsimp only
  have hh (i : ι) := header_endpoints_sound hd q ref pool (keys i) (mem i)
  apply ChargedWords.dense_word_of_absolute_error (fun _ => Real.exp_pos _) v _
    (fun i => (hh i).2.1)
  intro i
  exact (rowWeight_sound hd q (keys i) ref _ (hh i).1).2

end KVReads.SharedMarks.ChargedScores
