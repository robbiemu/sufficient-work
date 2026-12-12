module

public import KVReads.Halfspace.Reader.Receipt

/-! # From paid replies to softmax on the original data -/

@[expose] public section

namespace KVReads.Halfspace

open SharedMarks.ChargedWords (prob rms mean decoded)

variable {n d b : ℕ}

noncomputable def original (s : Fin n → ℤ) (i : Fin n) := Real.exp (s i / scale)
noncomputable def shifted (s : Fin n → ℤ) (a : ℤ) (i : Fin n) := weight (deficit a (s i))

variable {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} {a : ℤ} {ask : ℤ → Reply d}

theorem shifted_mass (hm : IsPeak s a) : 1 ≤ ∑ i, shifted s a i := by
  obtain ⟨i, hi⟩ := hm.attained
  have unit : shifted s a i = 1 := by simp [shifted, deficit, hi, weight]
  exact unit.symm.trans_le (Finset.single_le_sum (f := shifted s a)
    (fun j _ => (weight_pos _).le) (Finset.mem_univ i))

theorem shifted_prob (hm : IsPeak s a) : prob (shifted s a) = prob (original s) := by
  have he (i) : shifted s a i = original s i / Real.exp (a / scale) := by
    unfold shifted deficit weight original
    rw [← Int.cast_natCast, Int.toNat_of_nonneg (sub_nonneg.mpr (hm.upper i)),
      Int.cast_sub, ← Real.exp_sub]
    congr 1
    ring
  funext i
  simp only [prob, he, ← Finset.sum_div]
  exact div_div_div_cancel_right₀ (Real.exp_pos _).ne' _ _

/-- The numerical conclusion is on the returned words, for the unshifted
real attention weights. It includes zero RMS as a statement about bits. -/
structure Output (w : Fin n → ℝ) (v : Fin n → EuclideanSpace ℝ (Fin d))
    (r : Receipt d) : Prop where
  positive : 0 < r.total
  error : ‖decoded r.words - mean w v‖ ≤ 1439 / 100000 * rms w v
  strict : 0 < rms w v → ‖decoded r.words - mean w v‖ < 144 / 10000 * rms w v
  zero : rms w v = 0 → ∀ j, (r.words j).bits = 0

theorem issue_output (ha : Answers s V ask) (hn : 0 < n) (hr : InRange s b)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    Output (original s) (unitValues V) (issue ask n b) := by
  let r := issue ask n b
  have ht := issue_exact ha hn hr
  have hm : IsPeak s r.search.peak := ht.peak
  have hw (i) : 0 ≤ shifted s r.search.peak i := (weight_pos _).le
  have hc (i) := coefficient_bounds (deficit r.search.peak (s i)) (precision n)
  have h := emitSums_accuracy (c := rowCoeff s r.search.peak) hv hw
    (shifted_mass hm) (precision_bound n) hc
  have he : 0 < r.total ∧
      ‖decoded (emitSums r.total r.numerator) - mean (original s) (unitValues V)‖ ≤
        1439 / 100000 * rms (original s) (unitValues V) := by
    unfold mean rms
    rw [← shifted_prob hm, ht.total, ht.numerator]
    exact h
  have hwords : r.words = emitSums r.total r.numerator := issue_words ask n b
  refine ⟨he.1, hwords.symm ▸ he.2, ?_, ?_⟩
  · change 0 < _ → ‖decoded r.words - _‖ < _
    rw [hwords]
    exact emitSums_strict he.2
  · intro hM j
    rw [show (issue ask n b).words = _ from hwords]
    exact emitSums_zero (fun i => (Real.exp_pos _).le) he.1 he.2 hM j

/-- The receipt records both the actual integer aggregates and the cost of
the conversion applied to them. -/
structure Issued (s : Fin n → ℤ) (V : Fin n → Fin d → ℤ) (b : ℕ)
    (visitLimit : ℝ) (r : Receipt d) : Prop where
  exact : ExactTotals s V r
  payment : ProbesPaid n b visitLimit r
  output : Output (original s) (unitValues V) r
  roundWork : r.roundWork ≤ d * (404 * (n.size + precision n + 564)^2)

/-- Composition lemma. The public theorems supply both premises about the
range reader from a published index. -/
theorem paid_reduction {v : ℝ} (ha : Answers s V ask) (hp : Paid v ask)
    (hn : 0 < n) (hr : InRange s b) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    Issued s V b v (issue ask n b) :=
  ⟨issue_exact ha hn hr, issue_paid hp _ _, issue_output ha hn hr hv,
    issue_roundWork_le ha hn hr hv⟩

end KVReads.Halfspace
