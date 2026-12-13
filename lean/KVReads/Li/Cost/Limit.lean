module

public import KVReads.Li.Reader.Call

/-! # Finite query bounds

Expose the whole-grid dependence on the sum of the purchased block caps.
Only the paid policy eliminates this input-dependent term. -/

@[expose] public section

namespace KVReads.Li.Cost

open SharedMarks.ChargedBits (geometricMoment)

/-- One allowance for each block, explicit window row and charged sampling
unit. It covers plan arithmetic, local list handling and output reductions. -/
def overhead (H w : ℕ) := 1048576 * (H+1)^2 * w^degree

noncomputable def sampleLimit (B m H w : ℕ) (C : ℝ) : ℝ :=
  2048 * (H+1:ℝ) * (Marks.base m H w:ℝ)^degree *
    (B * (1 + 2*(H+1:ℝ)*geometricMoment degree) + (m:ℝ)^2*C)

noncomputable def limit (B m H b e W : ℕ) (C : ℝ) : ℝ :=
  let w := tariffBits B m H b e
  B * Index.queryLimit H m b + (overhead H w:ℝ) *
    ((B:ℝ) + W + 1 + sampleLimit B m H w C)

noncomputable def paidLimit (B m H b W : ℕ) : ℝ :=
  limit B m H b 0 W (1 + H * (sampleBudget H:ℝ))

end KVReads.Li.Cost
