module

public import KVReads.Halfspace.Reader.Inputs

/-! # The declared rational input alphabet and the score of a source row -/

@[expose] public section

namespace KVReads.Li.Index

/-- The declared bound is inclusive, including for a denominator of one. -/
def Fits (b : ℕ) (x : Fin 128 → ℚ) : Prop :=
  ∀ j, (x j).num.natAbs ≤ 2^b ∧ (x j).den ≤ 2^b

/-- The score that must be maximized, before the common square-root scaling. -/
def dot (q k : Fin 128 → ℚ) : ℚ := ∑ j, q j * k j

end KVReads.Li.Index
