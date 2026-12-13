module

public import KVReads.SharedMarks.ChargedWords

/-!
# The sparse FP32 output of one test

The computation takes two explicit address sets. It traverses each separately,
so it needs neither an enumeration of the cache nor a disjointness test.
The full coefficient vector below is only an identity used in the proof.
-/

@[expose] public section

namespace KVReads.Li.Accuracy

open KVReads.Moments.Parity (FiniteBF16)
open KVReads.SharedMarks.ChargedWords

variable {ι : Type*}

/-- A zero denominator gives zero, as for division on the rationals. -/
def sparseMean (R hit : Finset ι) (τ : ℚ) (a : ι → ℚ)
    (v : ι → Fin 128 → FiniteBF16) (j : Fin 128) : ℚ :=
  ((∑ i ∈ R, a i * (v i j).toRat) + ∑ i ∈ hit, max (a i) τ * (v i j).toRat) /
    ((∑ i ∈ R, a i) + ∑ i ∈ hit, max (a i) τ)

/-- Round the rational coordinates to nearest finite FP32 with ties to even. -/
def emit (R hit : Finset ι) (τ : ℚ) (a : ι → ℚ)
    (v : ι → Fin 128 → FiniteBF16) : Fin 128 → Word :=
  emitRat (sparseMean R hit τ a v)

variable [DecidableEq ι]

/-- Use this with the exact real weights or with their directed approximations.
The head's hit set is the same in both applications. -/
def coefficients {K : Type*} [LinearOrder K] [Add K] [Zero K]
    (R hit : Finset ι) (τ : K) (w : ι → K) (i : ι) : K :=
  (if i ∈ R then w i else 0) + (if i ∈ hit then max (w i) τ else 0)

variable [Fintype ι]

private theorem sum_if_mem (s : Finset ι) (f : ι → ℚ) :
    ∑ i, (if i ∈ s then f i else 0) = ∑ i ∈ s, f i := by
  rw [← Finset.sum_filter]
  simp

/-- The two sparse reductions implement the full rational coefficient formula. -/
theorem sparseMean_eq (R hit : Finset ι) (τ : ℚ) (a : ι → ℚ)
    (v : ι → Fin 128 → FiniteBF16) :
    sparseMean R hit τ a v = rationalMean (coefficients R hit τ a) v := by
  funext j
  simp only [sparseMean, rationalMean, coefficients, add_mul, ite_mul, zero_mul,
    Finset.sum_add_distrib, sum_if_mem]

/-- Real interpretation of the ratio whose words are emitted. -/
theorem sparseMean_cast (R hit : Finset ι) (τ : ℚ) (a : ι → ℚ)
    (v : ι → Fin 128 → FiniteBF16) :
    ratVector (sparseMean R hit τ a v) =
      mean (coefficients R hit (τ : ℝ) (fun i => (a i : ℝ))) (values v) := by
  rw [sparseMean_eq, rationalMean_cast]
  apply congrArg (fun q => mean q (values v))
  funext i
  simp only [coefficients, apply_ite Rat.cast, Rat.cast_zero, Rat.cast_add, Rat.cast_max]

end KVReads.Li.Accuracy
