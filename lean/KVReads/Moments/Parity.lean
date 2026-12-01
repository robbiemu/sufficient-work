module

public import KVReads.Moments.Parity.Operands
public import KVReads.Moments.Parity.Rational
import Mathlib.Tactic.Inclusion.Extension.IntervalDyadicReal.Tactic
meta import Mathlib.Tactic.Inclusion.Extension.IntervalDyadicReal.Exp

/-! Explicit 128-row witnesses for the ambiguity left by degree-`r` mixed moments. -/

@[expose] public section

namespace KVReads.Moments.Parity

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The observations and the full value multiset agree on a pair of unit-scale pages. -/
structure Witness128 {a b : ℝ} (r : ℕ) (radius : ℝ) (H : History a b E) : Prop where
  rows : Fintype.card H.Row = 128
  unit_rows : ∀ i, ‖H.value i‖ = 1
  unit_scale : H.scale = 1
  zero_moments : ∀ d ≤ r, H.moment d = 0 ∧ H.opposite.moment d = 0
  same_scores : H.opposite.scores = H.scores
  same_values : Finset.univ.val.map H.opposite.value = Finset.univ.val.map H.value
  same_observations : H.opposite.observe r = H.observe r
  half_separation : ‖H.output - H.opposite.output‖ / 2 = radius

/-- For every `0 ≤ r ≤ 6` and `h ≥ 0`, the binomial page and its opposite leave
an exact half-separation of `tanh(h)^(r+1)`. -/
theorem witness128 {r : ℕ} (hr : r ≤ 6) {h : ℝ} (hh : 0 ≤ h) (e : E) (he : ‖e‖ = 1) :
    Witness128 r (Real.tanh h ^ (r+1)) (history r h hh e) where
  rows := card_row hr
  unit_rows i := (history_row_norm hh e i).trans he
  unit_scale := (history_scale hh e).trans he
  zero_moments d hd := by
    refine ⟨history_moment hh e hd, ?_⟩
    change (∑ i : Row r, ((keyInteger i : ℝ) * h)^d • (-((valueInteger i : ℝ) • e))) = 0
    simp only [smul_neg, Finset.sum_neg_distrib, smul_smul, ← Finset.sum_smul,
      signed_moment_zero hd, zero_smul, neg_zero]
  same_scores := rfl
  same_values := history_value_multiset hh e
  same_observations := history_observe hh e
  half_separation := history_half_separation hh e he

/-- The width-128 BF16 operands realize the two Euclidean-valued histories under exact-real
scaled dot products. Each encoded coordinate is decoded by `FiniteBF16.toRat`. -/
theorem bf16_witness128 {r : ℕ} (hr : r ≤ 6) :
    Witness128 r (Real.tanh (Real.sqrt 2) ^ (r+1)) (bf16History r) ∧
    (∀ i : Row r, scaledDot queryBF16 (keyBF16 i) = ((bf16History r).score i : ℝ)) ∧
    (∀ (negative : Bool) (i : Row r), decodeVector (valueBF16 negative i) =
      (if negative then (bf16History r).opposite.value i else (bf16History r).value i)) :=
  ⟨witness128 hr (Real.sqrt_nonneg 2) firstDirection norm_firstDirection,
    bf16_score hr, bf16_value⟩

/-- A rational enclosure for the manuscript's degree-one ambiguity radius. -/
theorem bf16_degree_one_bounds :
    let H := bf16History 1
    0.7892 < ‖H.output - H.opposite.output‖ / 2 ∧ ‖H.output - H.opposite.output‖ / 2 < 0.7893 := by
  dsimp only
  rw [(bf16_witness128 (r := 1) (by decide)).1.half_separation]
  have bounds (x : ℝ) (hx : x ∈ Set.Ioo 1.414213 1.414214) :
      0.7892 < Real.tanh x ^ 2 ∧ Real.tanh x ^ 2 < 0.7893 := by
    rw [Real.tanh_eq, div_pow]
    constructor
    · rw [lt_div_iff₀ (by positivity)]
      dyadic_interval +kernel [prec := 25]
    · rw [div_lt_iff₀ (by positivity)]
      dyadic_interval +kernel [prec := 25]
  exact bounds (Real.sqrt 2) ⟨(Real.lt_sqrt (by norm_num)).2 (by norm_num),
    (Real.sqrt_lt' (by norm_num)).2 (by norm_num)⟩

end
end KVReads.Moments.Parity
