module

public import KVReads.RefineKV.State
public import KVReads.RefineKV.Feedback.Layout
import Mathlib.Tactic

/-! Per-head coefficients and exact page masses in the four-cache example. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

/-- Margins on A and the head's B block, followed by their distortions. -/
structure Coefficients where
  m : ℝ
  n : ℝ
  a : ℝ
  b : ℝ

namespace Coefficients

/-- Mixed mass with A open on a light head. -/
noncomputable def L (c : Coefficients) : ℝ := 16385 + 16 * c.m

/-- Mixed mass with A open on a heavy head. -/
noncomputable def U (c : Coefficients) : ℝ := 16385 + 256 * c.m

end Coefficients

/-- Section 4's four ratio bounds with the positive denominator cleared, and
the comparison of distortions used in the first ranking. -/
structure CoefficientBounds (c : Coefficients) : Prop where
  n_pos : 0 < c.n
  m_lower : 10 * c.n < c.m
  L_lower : 243 * c.n < c.L
  L_upper : c.L < 251 * c.n
  U_lower : 3000 * c.n < c.U
  b_pos : 0 < c.b
  b_upper : c.b < (92 / 1000) * c.n
  distortion_lt : c.b < c.a

/-- Each head sees A and just one of the four B blocks. -/
def blockValue (j : Fin 4) (a b : ℝ) : PageId → ℝ
  | .inl _ => a
  | .inr (k, _) => if k = j then b else 0

noncomputable def table (c : Coefficients) (w : Fin 4) (h : Fin 6) : PageTable PageId where
  suffixMass := 1
  approxMass := fun _ => 32
  exactMass := fun p =>
    32 + blockValue (blockOf h) (if blockOf h = w then c.m / 16 else c.m) c.n p
  margin := blockValue (blockOf h) c.m c.n
  distortion := blockValue (blockOf h) c.a c.b

@[simp] theorem table_gain (c : Coefficients) (w : Fin 4) (h : Fin 6) (p : PageId) :
    (table c w h).gain p =
      blockValue (blockOf h) (if blockOf h = w then c.m / 16 else c.m) c.n p := by
  simp [PageTable.gain, table]

@[simp] theorem table_initialMass (c : Coefficients) (w : Fin 4) (h : Fin 6) :
    (table c w h).initialMass = 16385 := by
  norm_num [PageTable.initialMass, table, PageId, Fintype.card_sum, Fintype.card_prod]

theorem table_valid {c : Coefficients} (hc : CoefficientBounds c) (w : Fin 4) (h : Fin 6) :
    (table c w h).Valid := by
  have hm : 0 ≤ c.m := by linarith only [hc.n_pos, hc.m_lower]
  refine ⟨by simp, ?_, ?_, ?_⟩
  · intro p
    rw [table_gain]
    rcases p with i | ⟨k, i⟩ <;> dsimp [blockValue]
    · split <;> positivity
    · split <;> linarith only [hc.n_pos]
  · intro p
    rw [table_gain]
    rcases p with i | ⟨k, i⟩ <;> dsimp [table, blockValue]
    · split <;> linarith only [hm]
    · exact le_rfl
  · rintro (i | ⟨k, i⟩) <;> dsimp [table, blockValue]
    · exact (hc.b_pos.trans hc.distortion_lt).le
    · split <;> linarith only [hc.b_pos]

end KVReads.RefineKV.Feedback
