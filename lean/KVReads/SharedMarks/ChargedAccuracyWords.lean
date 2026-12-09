module

public import KVReads.SharedMarks.ChargedAccuracy
public import KVReads.SharedMarks.ChargedWords

/-!
# The rational proposals and words of a funded read

The retained reference is the `none` row. A paid sparse proposal sums over its
specific hit addresses and reads only their values plus the reference. Its exact
rational coordinates represent the same marked mean used by the probability bound.
-/

@[expose] public section

open KVReads.Moments.Parity (FiniteBF16)

namespace KVReads.SharedMarks.ChargedAccuracy

variable {ι κ : Type*}

/-- Install the unit reference weight before extending either pool coefficient array. -/
def extendWeights {K : Type*} [One K] (w : ι → K) (i : Option ι) : K := i.elim 1 w

/-- Full-array representation of the HT coefficient at a paid hit; the reference stays exact. -/
def rationalHT [DecidableEq ι] (τ : ℚ) (hits : Finset ι) : Option ι → ℚ :=
  extendWeights fun i => if i ∈ hits then τ else 0

/-- Denominator accumulated from the count alone. -/
def sparseMass (τ : ℚ) (hits : Finset ι) : ℚ := 1 + hits.card * τ

/-- One exact coordinate reads just the reference and the addresses in `hits`. -/
def sparseMean (τ : ℚ) (hits : Finset ι) (v : Option ι → κ → FiniteBF16) (j : κ) : ℚ :=
  ((v none j).toRat + τ * ∑ i ∈ hits, (v (some i) j).toRat) / sparseMass τ hits

def sparseWords (τ : ℚ) (hits : Finset ι) (v : Option ι → κ → FiniteBF16) : κ → ChargedWords.Word :=
  ChargedWords.emitRat (sparseMean τ hits v)

/-- The executable early test on the observed cardinality, with ties accepted. -/
def earnedRat (α β τ B : ℚ) (n : ℕ) (hits : Finset ι) : Bool :=
  decide (τ * B * n ≤ α ^ 2 * β * sparseMass τ hits ^ 2)

noncomputable section

theorem rationalHT_cast [DecidableEq ι] (τ : ℚ) (hits : Finset ι) (w u : ι → ℝ)
    (hhits : ∀ i, i ∈ hits ↔ u i ≤ w i / (τ : ℝ)) :
    (fun i => (rationalHT τ hits i : ℝ)) = extendWeights (htWeights (τ : ℝ) w u) := by
  funext i
  cases i with
  | none => simp [rationalHT, extendWeights]
  | some i =>
    by_cases h : i ∈ hits
    · simp [rationalHT, extendWeights, htWeights, coeff, h, (hhits i).mp h]
    · simp [rationalHT, extendWeights, htWeights, coeff, h, (hhits i).not.mp h]

variable [Fintype ι]

theorem sum_rationalHT [DecidableEq ι] (τ : ℚ) (hits : Finset ι) :
    ∑ i, rationalHT τ hits i = sparseMass τ hits := by
  simp [rationalHT, extendWeights, sparseMass]

theorem sparseMass_cast [DecidableEq ι] (τ : ℚ) (hits : Finset ι) (w u : ι → ℝ)
    (hhits : ∀ i, i ∈ hits ↔ u i ≤ w i / (τ : ℝ)) :
    (sparseMass τ hits : ℝ) = mass (htWeights (τ : ℝ) w u) := by
  rw [← sum_rationalHT, Rat.cast_sum]
  have he := rationalHT_cast τ hits w u hhits
  calc
    (∑ i, (rationalHT τ hits i : ℝ)) = ∑ i, extendWeights (htWeights (τ : ℝ) w u) i :=
      Finset.sum_congr rfl fun i _ => congrFun he i
    _ = _ := by simp [extendWeights, mass]

theorem earnedRat_iff [DecidableEq ι] (α β τ B : ℚ) (hits : Finset ι) (w u : ι → ℝ)
    (hhits : ∀ i, i ∈ hits ↔ u i ≤ w i / (τ : ℝ)) :
    earnedRat α β τ B (Fintype.card ι + 1) hits = true ↔
      earned (α : ℝ) (β : ℝ) (τ : ℝ) (B : ℝ) w u := by
  simp only [earnedRat, decide_eq_true_eq, earned, ← sparseMass_cast τ hits w u hhits, rowCount]
  norm_cast

theorem sparseMean_eq_rationalMean [DecidableEq ι] (τ : ℚ) (hits : Finset ι)
    (v : Option ι → κ → FiniteBF16) :
    sparseMean τ hits v = ChargedWords.rationalMean (rationalHT τ hits) v := by
  funext j
  rw [sparseMean, ChargedWords.rationalMean, sum_rationalHT, Fintype.sum_option]
  congr 1
  simp only [rationalHT, extendWeights, Option.elim_none, Option.elim_some, one_mul, ite_mul,
    zero_mul, Finset.sum_ite_mem_eq, Finset.mul_sum]

variable [Fintype κ]

theorem weights_mean_eq (w : ι → ℝ) (v : Option ι → ChargedWords.Vector κ) :
    ChargedWords.mean (extendWeights w) v = mean w (v none) (fun i => v (some i)) := by
  rw [ChargedWords.mean_eq_ratio]
  simp [mean, numerator, mass, extendWeights]

theorem weights_rms_eq (w : ι → ℝ) (v : Option ι → ChargedWords.Vector κ) :
    ChargedWords.rms (extendWeights w) v = rms w (v none) (fun i => v (some i)) := by
  rw [ChargedWords.rms_eq_ratio]
  simp [rms, energy, mass, extendWeights]

/-- Exact agreement between the paid rational proposal and the full-tape statistical one. -/
theorem sparseMean_cast [DecidableEq ι] (τ : ℚ) (hits : Finset ι) (w : ι → ℝ)
    (v : Option ι → κ → FiniteBF16) (u : ι → ℝ)
    (hhits : ∀ i, i ∈ hits ↔ u i ≤ w i / (τ : ℝ)) :
    ChargedWords.ratVector (sparseMean τ hits v) =
      mean (htWeights (τ : ℝ) w u) (ChargedWords.values v none)
        (fun i => ChargedWords.values v (some i)) := by
  rw [sparseMean_eq_rationalMean, ChargedWords.rationalMean_cast, rationalHT_cast τ hits w u hhits,
    weights_mean_eq]

omit [Fintype ι] in
private theorem extendWeights_pos {w : ι → ℝ} (hw : ∀ i, 0 < w i) (i : Option ι) :
    0 < extendWeights w i := by
  cases i with
  | none => exact zero_lt_one
  | some i => exact hw i

/-- A sound sparse check certifies the actual rounded coordinates computed from the paid rows. -/
theorem sparse_word_of_good [DecidableEq ι] (τ : ℚ) (hits : Finset ι) (w : ι → ℝ)
    (v : Option ι → κ → FiniteBF16) (u : ι → ℝ) (hw : ∀ i, 0 < w i)
    (hhits : ∀ i, i ∈ hits ↔ u i ≤ w i / (τ : ℝ))
    (hgood : ¬ bad (1 / 50) (τ : ℝ) w (ChargedWords.values v none)
      (fun i => ChargedWords.values v (some i)) u) :
    ‖ChargedWords.decoded (sparseWords τ hits v) -
        mean w (ChargedWords.values v none) (fun i => ChargedWords.values v (some i))‖ ≤
      rms w (ChargedWords.values v none) (fun i => ChargedWords.values v (some i)) / 20 := by
  have hy : ‖ChargedWords.ratVector (sparseMean τ hits v) -
      ChargedWords.mean (extendWeights w) (ChargedWords.values v)‖ ≤
      ChargedWords.rms (extendWeights w) (ChargedWords.values v) / 50 := by
    rw [sparseMean_cast τ hits w v u hhits, weights_mean_eq, weights_rms_eq]
    simpa only [bad, not_lt, div_eq_inv_mul, mul_one] using hgood
  simpa only [sparseWords, weights_mean_eq, weights_rms_eq] using
    ChargedWords.sparse_word_bound (extendWeights_pos hw) v (sparseMean τ hits v) hy

/-- The fixed unit reference and the directed pool approximations give a deterministic
certificate for the dense words, including zero energy. -/
theorem dense_word_of_approx (a : ℝ) (q : ι → ℚ) (w : ι → ℝ)
    (v : Option ι → κ → FiniteBF16) (ha : 0 < a) (hlo : ∀ i, a ≤ w i)
    (happrox : ∀ i, |(q i : ℝ) - w i| ≤ a / 1024) :
    ‖ChargedWords.decoded (ChargedWords.denseWords (extendWeights q) v) -
        mean w (ChargedWords.values v none) (fun i => ChargedWords.values v (some i))‖ ≤
      rms w (ChargedWords.values v none) (fun i => ChargedWords.values v (some i)) / 20 := by
  have hrel (i : Option ι) : |((extendWeights q i : ℚ) : ℝ) - extendWeights w i| ≤
      extendWeights w i / 1024 := by
    cases i with
    | none => norm_num [extendWeights]
    | some i => exact (happrox i).trans (div_le_div_of_nonneg_right (hlo i) (by norm_num))
  simpa only [weights_mean_eq, weights_rms_eq] using
    ChargedWords.dense_word_bound (extendWeights_pos fun i => ha.trans_le (hlo i)) v
      (extendWeights q) hrel

end
end KVReads.SharedMarks.ChargedAccuracy
