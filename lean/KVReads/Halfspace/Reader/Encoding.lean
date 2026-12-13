module

public import KVReads.Halfspace.Reader.Guarantee

/-!
# What was rounded

The computed numerator and denominator determine the exact rational
input to the converter, even after cancellation. Its full-rank search
is charged. The winning word is also within the manuscript's smaller
search interval, whose last magnitude is the largest finite BF16 value.
-/

@[expose] public section

namespace KVReads.Halfspace

open SharedMarks.ChargedWords

variable {n d b : ℕ} {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d}

noncomputable def gridMean (s : Fin n → ℤ) (V : Fin n → Fin d → ℤ) (a : ℤ) :=
  mean (fun i => (rowCoeff s a i : ℝ) / 2^precision n) (unitValues V)

def Receipt.ratio (r : Receipt d) (j : Fin d) : ℚ :=
  (r.numerator j : ℚ) / (r.total * 2^133 : ℕ)

structure Rounded (s : Fin n → ℤ) (V : Fin n → Fin d → ℤ) (r : Receipt d) : Prop where
  rational : ∀ j, r.words j = roundRat (r.ratio j)
  real : ∀ j, r.words j = roundReal (gridMean s V r.search.peak j)
  nearest : ∀ j, (r.words j).rank.val ≤ 0x7f7f0000 ∧ ∀ z : Word,
    |(r.words j).decode - gridMean s V r.search.peak j| ≤
      |z.decode - gridMean s V r.search.peak j|
  even : ∀ j, let y := |r.ratio j|
    lower y + 1 < magnitudeCount →
    2*y = magnitude (lower y) + magnitude (lower y+1) →
    (r.words j).fraction.val % 2 = 0

theorem issue_rounded (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (hx : ExactTotals s V (issue ask n b)) (ht : 0 < (issue ask n b).total) :
    Rounded s V (issue ask n b) := by
  have h := (issue_words ask n b)
  dsimp only at h
  have hd := ht.trans_eq hx.total
  constructor
  · intro j
    rw [h]
    exact emitSums_eq_roundRat ht _ _
  · intro j
    rw [h, hx.total, hx.numerator]
    exact emitSums_eq_roundReal hd V (precision n) j
  · intro j
    rw [h, hx.total, hx.numerator]
    exact emitSums_capped_nearest hv hd (precision n) j
  · intro j
    rw [h]
    exact emitSums_midpoint_even ht _ _

end KVReads.Halfspace
