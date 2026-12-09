module

public import Mathlib.Algebra.Order.Field.Power
public import Mathlib.Algebra.Order.Ring.Abs
public import Mathlib.Data.Rat.Cast.Order
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic

/-! Finite binary32 words, ordered by unsigned magnitude. The same bounded binary
search and exact midpoint test work over rational or real inputs. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedWords

abbrev fractions : ℕ := 8388608
abbrev magnitudeCount : ℕ := 255 * fractions
abbrev Rank := Fin magnitudeCount

/-- Concatenated eight-bit finite exponent and 23-bit fraction. -/
structure Word where
  negative : Bool
  rank : Rank
  deriving DecidableEq, Repr

def Word.biasedExponent (w : Word) : Fin 255 :=
  ⟨w.rank.val / fractions, (Nat.div_lt_iff_lt_mul (by decide)).2 w.rank.isLt⟩

def Word.fraction (w : Word) : Fin fractions :=
  ⟨w.rank.val % fractions, Nat.mod_lt _ (by decide)⟩

def Word.ofFields (s : Bool) (e : Fin 255) (f : Fin fractions) : Word :=
  ⟨s, ⟨e.val * fractions + f.val, by have he := e.isLt; have hf := f.isLt; dsimp [magnitudeCount, fractions] at *; omega⟩⟩

theorem Word.ofFields_fields (w : Word) :
    ofFields w.negative w.biasedExponent w.fraction = w := by
  cases w with
  | mk s r =>
    simp only [ofFields, biasedExponent, fraction, Word.mk.injEq, true_and]
    apply Fin.ext
    exact Nat.div_add_mod' _ _


/-- Pack the sign, finite exponent, and fraction into their IEEE binary32 bit positions. -/
def Word.bits (w : Word) : BitVec 32 :=
  BitVec.ofNat 32 ((if w.negative then 2^31 else 0) + w.rank.val)

theorem Word.bits_toNat (w : Word) :
    w.bits.toNat = (if w.negative then 2^31 else 0) + w.rank.val := by
  rw [Word.bits, BitVec.toNat_ofNat]
  apply Nat.mod_eq_of_lt
  have hr := w.rank.isLt
  dsimp [magnitudeCount, fractions] at hr
  cases w.negative <;> norm_num <;> omega

theorem Word.bits_injective : Function.Injective Word.bits := by
  rintro ⟨s, r⟩ ⟨t, q⟩ h
  have hb := congrArg BitVec.toNat h
  rw [Word.bits_toNat, Word.bits_toNat] at hb
  have hr := r.isLt
  have hq := q.isLt
  dsimp [magnitudeCount, fractions] at hr hq
  cases s <;> cases t <;> simp only [Bool.false_eq_true, ↓reduceIte, zero_add, Nat.add_left_cancel_iff] at hb
  all_goals first | exact congrArg (Word.mk _) (Fin.ext hb) | norm_num at hb; omega

/-- Rank parity is the low bit of the significand, also across a binade boundary. -/
theorem Word.rank_parity (w : Word) : w.rank.val % 2 = w.fraction.val % 2 := by
  dsimp [Word.fraction, fractions]
  omega

/-- Exact nonnegative magnitude expressed in units of the least subnormal. -/
def ticks (k : ℕ) : ℕ :=
  (if k / fractions = 0 then k % fractions else fractions + k % fractions) *
    2 ^ (k / fractions - 1)

def magnitude {K : Type*} [DivisionRing K] (k : ℕ) : K := (ticks k : K) / 2^149

def Word.toRat (w : Word) : ℚ :=
  if w.negative then -(magnitude w.rank.val) else magnitude w.rank.val


/-- The integer lattice decoder agrees with the usual biased-exponent field formulas,
including exponent zero and every normal exponent from 1 to 254. -/
theorem Word.magnitude_fields (w : Word) :
    magnitude (K := ℚ) w.rank.val =
    if w.biasedExponent = 0 then (w.fraction.val : ℚ) * 2^(-149:ℤ)
    else (2^23 + (w.fraction.val : ℚ)) * 2^((w.biasedExponent.val : ℤ)-150) := by
  let e := w.rank.val / fractions
  let f := w.rank.val % fractions
  have hz : w.biasedExponent = 0 ↔ e = 0 := Fin.ext_iff
  change ((↑((if e = 0 then f else fractions+f) * 2^(e-1)) : ℚ) / 2^149) =
    if w.biasedExponent = 0 then (f : ℚ)*2^(-149:ℤ)
    else (2^23+(f : ℚ))*2^((e:ℤ)-150)
  simp only [hz]
  by_cases he : e = 0
  · simp [he, div_eq_mul_inv]
  · have hge : 1 ≤ e := Nat.one_le_iff_ne_zero.mpr he
    have hsub : ((e-1:ℕ):ℤ) = (e:ℤ)-1 := by rw [Nat.cast_sub hge]; norm_num
    have hp : (2:ℚ)^((e:ℤ)-150) = (2:ℚ)^(e-1) / 2^149 := by
      rw [show (e:ℤ)-150 = ((e-1:ℕ):ℤ)-149 by rw [hsub]; ring, zpow_sub₀ (by norm_num)]
      norm_cast
    simp only [he, ↓reduceIte, hp, Nat.cast_mul, Nat.cast_add, Nat.cast_pow, Nat.cast_ofNat]
    norm_num [fractions]
    ring

@[simp] theorem ticks_zero : ticks 0 = 0 := by norm_num [ticks]
@[simp] theorem magnitude_zero {K : Type*} [DivisionRing K] : magnitude (K := K) 0 = 0 := by
  simp [magnitude]

/-- The last fraction in a binade has the same step to the first word of the next
binade. The subnormal to smallest-normal transition also has unit step. -/
theorem ticks_succ (k : ℕ) : ticks (k+1) = ticks k + 2^(k / fractions - 1) := by
  let e := k / fractions
  let f := k % fractions
  have hf : f < fractions := Nat.mod_lt _ (by decide)
  change ticks (k+1) = ticks k + 2^(e-1)
  by_cases hb : f+1 = fractions
  · have he' : (k+1) / fractions = e+1 := by dsimp [e, f, fractions] at *; omega
    have hf' : (k+1) % fractions = 0 := by dsimp [e, f, fractions] at *; omega
    simp only [ticks, he', hf', Nat.add_one_ne_zero, ↓reduceIte, Nat.add_zero,
      Nat.add_sub_cancel, ← show e = k / fractions from rfl, ← show f = k % fractions from rfl]
    cases e with
    | zero => simp; omega
    | succ e =>
      simp only [Nat.add_one_ne_zero, ↓reduceIte, Nat.add_sub_cancel, pow_succ]
      rw [show f = fractions - 1 by omega]
      ring
  · have he' : (k+1) / fractions = e := by dsimp [e, f, fractions] at *; omega
    have hf' : (k+1) % fractions = f+1 := by dsimp [e, f, fractions] at *; omega
    simp only [ticks, he', hf', ← show e = k / fractions from rfl,
      ← show f = k % fractions from rfl]
    split <;> ring

theorem ticks_strictMono : StrictMono ticks := strictMono_nat_of_lt_succ fun k => by
  rw [ticks_succ]
  exact Nat.lt_add_of_pos_right (by positivity)

section Ordered
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

theorem magnitude_strictMono : StrictMono (magnitude (K := K)) := fun _ _ h =>
  div_lt_div_of_pos_right (Nat.cast_lt.mpr (ticks_strictMono h)) (by positivity)

theorem magnitude_nonneg (k : ℕ) : (0 : K) ≤ magnitude k := by unfold magnitude; positivity

omit [LinearOrder K] [IsStrictOrderedRing K] in
theorem magnitude_succ (k : ℕ) : magnitude (K := K) (k+1) =
    magnitude k + (2:K)^(k / fractions - 1) / 2^149 := by
  simp [magnitude, ticks_succ, add_div]

/-- A binary search in a half-open rank interval. Zero and the out-of-range
sentinel supply the first true and false endpoints. -/
def bisect (p : ℕ → Bool) : ℕ → ℕ → ℕ → ℕ
  | 0, lo, _ => lo
  | fuel+1, lo, hi =>
    if hi ≤ lo+1 then lo else
      let mid := (lo+hi)/2
      if p mid then bisect p fuel mid hi else bisect p fuel lo mid

private theorem bisect_boundary (p : ℕ → Bool) (n lo hi : ℕ)
    (hlo : p lo = true) (hhi : p hi = false) (hlt : lo < hi) (hw : hi ≤ lo + 2^n) :
    p (bisect p n lo hi) = true ∧ p (bisect p n lo hi + 1) = false := by
  induction n generalizing lo hi with
  | zero =>
    have he : hi = lo+1 := by simp only [pow_zero] at hw; omega
    simpa [bisect, he] using And.intro hlo hhi
  | succ n ih =>
    rw [bisect]
    split
    · have he : hi = lo+1 := by omega
      exact ⟨hlo, he ▸ hhi⟩
    · simp only
      rw [pow_succ] at hw
      split
      · rename_i hp
        exact ih _ _ hp hhi (by omega) (by omega)
      · rename_i hp
        exact ih _ _ hlo (by simpa using hp) (by omega) (by omega)

def admissible (t : K) (k : ℕ) : Bool := decide (k < magnitudeCount ∧ magnitude k ≤ t)

/-- There are strictly fewer than 2^31 finite nonnegative magnitude ranks. -/
def lower (t : K) : ℕ := bisect (admissible t) 31 0 magnitudeCount

omit [IsStrictOrderedRing K] in
theorem lower_boundary {t : K} (ht : 0 ≤ t) :
    lower t < magnitudeCount ∧ magnitude (lower t) ≤ t ∧
      (lower t + 1 < magnitudeCount → t < magnitude (lower t + 1)) := by
  have h := bisect_boundary (admissible t) 31 0 magnitudeCount
    (by simp [admissible, ht, magnitudeCount]) (by simp [admissible]) (by decide) (by decide)
  change admissible t (lower t) = true ∧ admissible t (lower t + 1) = false at h
  simpa [admissible, not_and, and_assoc] using h

/-- Compare twice the input magnitude with the sum of adjacent decoded words.
At a midpoint the low fraction bit of the chosen rank is zero. -/
def lowAt (t : K) (k : ℕ) : Bool :=
  decide (2*t < magnitude k + magnitude (k+1) ∨
    (2*t = magnitude k + magnitude (k+1) ∧ k % 2 = 0))

def chosen (t : K) : ℕ :=
  let k := lower t
  if k+1 < magnitudeCount ∧ lowAt t k = false then k+1 else k

omit [IsStrictOrderedRing K] in
theorem chosen_lt {t : K} (ht : 0 ≤ t) : chosen t < magnitudeCount := by
  dsimp only [chosen]
  split
  · rename_i h
    exact h.1
  · exact (lower_boundary ht).1

/-- Fixed 31-comparison search followed by the exact tie-to-even decision.
Every rounded zero has a clear sign bit, including tiny negative inputs. -/
def roundWord (x : K) : Word :=
  let k := chosen |x|
  ⟨decide (x < 0 ∧ k ≠ 0), ⟨k, chosen_lt (abs_nonneg _)⟩⟩

theorem roundWord_zero_sign (x : K) (hz : (roundWord x).rank.val = 0) :
    (roundWord x).negative = false := by
  change chosen |x| = 0 at hz
  simp [roundWord, hz]

omit [IsStrictOrderedRing K] in
theorem chosen_at_midpoint {t : K} (hvalid : lower t + 1 < magnitudeCount)
    (htie : 2*t = magnitude (lower t) + magnitude (lower t + 1)) :
    chosen t = if lower t % 2 = 0 then lower t else lower t + 1 := by
  by_cases h : lower t % 2 = 0 <;> simp [chosen, lowAt, hvalid, htie, h]

private theorem chosen_pair {t : K} (ht : 0 ≤ t) :
    |magnitude (chosen t) - t| ≤ |magnitude (lower t) - t| ∧
    (lower t + 1 < magnitudeCount →
      |magnitude (chosen t) - t| ≤ |magnitude (lower t + 1) - t|) := by
  have hb := lower_boundary ht
  by_cases hv : lower t + 1 < magnitudeCount
  · have hlo := hb.2.1
    have hhi := (hb.2.2 hv).le
    by_cases h : lowAt t (lower t) = false
    · have hc : chosen t = lower t+1 := by simp [chosen, h, hv]
      have hd : ¬ (2*t < magnitude (lower t) + magnitude (lower t+1) ∨
          (2*t = magnitude (lower t) + magnitude (lower t+1) ∧ lower t % 2 = 0)) := by
        simpa [lowAt] using h
      rw [hc, abs_of_nonpos (sub_nonpos.mpr hlo), abs_of_nonneg (sub_nonneg.mpr hhi)]
      exact ⟨by linarith [not_lt.mp (fun a => hd (Or.inl a))], fun _ => le_rfl⟩
    · have hc : chosen t = lower t := by simp [chosen, h]
      have hd : 2*t ≤ magnitude (lower t) + magnitude (lower t+1) := by
        simp only [lowAt, decide_eq_false_iff_not, not_not] at h
        exact h.elim le_of_lt (fun r => r.1.le)
      rw [hc, abs_of_nonpos (sub_nonpos.mpr hlo), abs_of_nonneg (sub_nonneg.mpr hhi)]
      exact ⟨le_rfl, fun _ => by linarith⟩
  · simp [chosen, hv]

/-- A nearest magnitude among all finite ranks, including ties and saturation. -/
theorem chosen_nearest {t : K} (ht : 0 ≤ t) (j : Rank) :
    |magnitude (chosen t) - t| ≤ |magnitude j.val - t| := by
  have hb := lower_boundary ht
  have hp := chosen_pair ht
  by_cases h : j.val ≤ lower t
  · have hj := (magnitude_strictMono (K := K)).monotone h
    refine hp.1.trans ?_
    rw [abs_of_nonpos (sub_nonpos.mpr hb.2.1), abs_of_nonpos (sub_nonpos.mpr (hj.trans hb.2.1))]
    linarith
  · have hj : lower t + 1 ≤ j.val := by omega
    have hv := hj.trans_lt j.isLt
    have hhi := (hb.2.2 hv).le
    have hm := (magnitude_strictMono (K := K)).monotone hj
    refine (hp.2 hv).trans ?_
    rw [abs_of_nonneg (sub_nonneg.mpr hhi), abs_of_nonneg (sub_nonneg.mpr (hhi.trans hm))]
    linarith


def Word.decode (w : Word) : K := if w.negative then -magnitude w.rank.val else magnitude w.rank.val

@[simp] theorem Word.abs_decode (w : Word) : |w.decode (K := K)| = magnitude w.rank.val := by
  unfold Word.decode
  split <;> simp [abs_of_nonneg (magnitude_nonneg (K := K) _)]

theorem roundWord_distance (x : K) :
    |(roundWord x).decode - x| = abs (magnitude (chosen |x|) - |x|) := by
  by_cases hx : x < 0
  · by_cases hz : chosen |x| = 0
    · have hs : (roundWord x).negative = false := roundWord_zero_sign x hz
      simp only [Word.decode, hs, Bool.false_eq_true, ↓reduceIte]
      change |magnitude (chosen |x|) - x| = _
      simp [hz]
    · have hs : (roundWord x).negative = true := decide_eq_true ⟨hx, hz⟩
      simp only [Word.decode, hs, ↓reduceIte]
      change |-(magnitude (chosen |x|) : K) - x| = _
      have he : -(magnitude (chosen |x|) : K) - x = -(magnitude (chosen |x|) - |x|) := by
        rw [abs_of_neg hx]; ring
      rw [he, abs_neg]
  · simp [roundWord, Word.decode, hx, abs_of_nonneg (le_of_not_gt hx)]

theorem roundWord_nearest (x : K) (w : Word) :
    |(roundWord x).decode - x| ≤ |w.decode - x| := by
  rw [roundWord_distance]
  calc
    _ ≤ abs (magnitude w.rank.val - |x|) := chosen_nearest (abs_nonneg x) w.rank
    _ = abs (|w.decode (K := K)| - |x|) := by rw [Word.abs_decode]
    _ ≤ _ := abs_abs_sub_abs_le_abs_sub _ _

private theorem half_step {t : K} (ht : 0 ≤ t) (hv : lower t + 1 < magnitudeCount) :
    |magnitude (chosen t) - t| ≤ (2:K)^(lower t / fractions - 1) / 2^150 := by
  have hp := chosen_pair ht
  have h1 := hp.1
  have h2 := hp.2 hv
  have hb := lower_boundary ht
  rw [abs_of_nonpos (sub_nonpos.mpr hb.2.1)] at h1
  rw [abs_of_nonneg (sub_nonneg.mpr (hb.2.2 hv).le), magnitude_succ] at h2
  rw [show (150:ℕ) = 149+1 from rfl, pow_succ]
  have hh : (2:K)^(lower t / fractions - 1) / (2^149 * 2) =
      ((2:K)^(lower t / fractions - 1) / 2^149) / 2 := by ring
  rw [hh]
  linarith

end Ordered

/-- Largest finite bfloat16 magnitude. -/
def bfMax : ℚ := 255 * 2^120

@[simp] theorem magnitude_rat_cast (k : ℕ) : ((magnitude k : ℚ) : ℝ) = magnitude k := by
  simp [magnitude]

@[simp] theorem Word.cast_toRat (w : Word) : (w.toRat : ℝ) = w.decode := by
  cases w with
  | mk s r => cases s <;> simp [Word.toRat, Word.decode]

def roundRat : ℚ → Word := roundWord
noncomputable def roundReal : ℝ → Word := roundWord


theorem roundRat_midpoint_even (x : ℚ) (hv : lower |x| + 1 < magnitudeCount)
    (ht : 2*|x| = magnitude (lower |x|) + magnitude (lower |x|+1)) :
    (roundRat x).fraction.val % 2 = 0 := by
  rw [← Word.rank_parity]
  change chosen |x| % 2 = 0
  rw [chosen_at_midpoint hv ht]
  split <;> omega

/-- Casting an exact rational input into the reals preserves every search comparison
and the midpoint parity test, hence also the actual output bit pattern. -/
theorem roundRat_cast (x : ℚ) : roundReal (x : ℝ) = roundRat x := by
  have hl (t : ℚ) : lower (t : ℝ) = lower t := by
    have hp : admissible (t : ℝ) = admissible t := by
      funext k
      simp only [admissible, ← magnitude_rat_cast, Rat.cast_le]
    rw [lower, lower, hp]
  have ha (t : ℚ) (k : ℕ) : lowAt (t : ℝ) k = lowAt t k := by
    have hl' : 2*(t : ℝ) < magnitude k + magnitude (k+1) ↔
        2*t < magnitude k + magnitude (k+1) := by
      rw [← magnitude_rat_cast, ← magnitude_rat_cast (k+1)]
      norm_cast
    have he' : 2*(t : ℝ) = magnitude k + magnitude (k+1) ↔
        2*t = magnitude k + magnitude (k+1) := by
      rw [← magnitude_rat_cast, ← magnitude_rat_cast (k+1)]
      norm_cast
    simp only [lowAt, hl', he']
  have hc (t : ℚ) : chosen (t : ℝ) = chosen t := by simp only [chosen, hl, ha]
  simp [roundReal, roundRat, roundWord, ← Rat.cast_abs, hc]

private theorem bfMax_lt_last : (bfMax : ℝ) < magnitude (magnitudeCount-1) := by
  norm_num [bfMax, magnitude, ticks, magnitudeCount, fractions]

private theorem valid_next {x : ℝ} (hc : |x| ≤ bfMax) : lower |x| + 1 < magnitudeCount := by
  have hb := lower_boundary (abs_nonneg x)
  by_contra! h
  have he : lower |x| = magnitudeCount-1 := by omega
  rw [he] at hb
  linarith [bfMax_lt_last]

theorem magnitude_first_normal : magnitude (K := ℝ) fractions = 1 / 2^126 := by
  norm_num [magnitude, ticks, fractions]

theorem round_subnormal {x : ℝ} (hx : |x| < 1 / 2^126) :
    |(roundReal x).decode - x| ≤ min |x| (1 / 2^150) := by
  have hc : |x| ≤ bfMax := hx.le.trans (by norm_num [bfMax])
  have hb := lower_boundary (abs_nonneg x)
  have hl : lower |x| < fractions := by
    by_contra! h
    have h' := (magnitude_strictMono (K := ℝ)).monotone h
    rw [magnitude_first_normal] at h'
    linarith
  have h := half_step (abs_nonneg x) (valid_next hc)
  rw [Nat.div_eq_of_lt hl] at h
  change |(roundWord x).decode - x| ≤ _
  rw [roundWord_distance]
  apply le_min
  · simpa using chosen_nearest (abs_nonneg x) (⟨0, by decide⟩ : Rank)
  · simpa using h

theorem round_normal {x : ℝ} (hx : 1/2^126 ≤ |x|) (hc : |x| ≤ bfMax) :
    |(roundReal x).decode - x| ≤ |x| / 2^24 := by
  let k := lower |x|
  have hb := lower_boundary (abs_nonneg x)
  have hk : fractions ≤ k := by
    by_contra! hl
    have hn : k+1 ≤ fractions := by omega
    have hu := hb.2.2 (hn.trans_lt (by decide : fractions < magnitudeCount))
    have hm := (magnitude_strictMono (K := ℝ)).monotone hn
    rw [magnitude_first_normal] at hm
    linarith
  have he : k / fractions ≠ 0 := Nat.ne_of_gt ((Nat.div_pos hk (by decide)))
  have hnat : fractions * 2^(k / fractions - 1) ≤ ticks k := by
    unfold ticks
    simp only [he, ↓reduceIte]
    exact Nat.mul_le_mul_right _ (Nat.le_add_right _ _)
  have ht : (fractions : ℝ) * (2:ℝ)^(k / fractions - 1) ≤ (ticks k : ℝ) := by
    exact_mod_cast hnat
  have ha := half_step (abs_nonneg x) (valid_next hc)
  change |(roundWord x).decode - x| ≤ _
  rw [roundWord_distance]
  refine ha.trans ?_
  have hm : (ticks k : ℝ) / 2^149 ≤ |x| := hb.2.1
  norm_num [fractions] at ht hm ⊢
  linarith

end KVReads.SharedMarks.ChargedWords
