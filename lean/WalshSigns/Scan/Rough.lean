module

public import WalshSigns.Research.Direction
public import WalshSigns.Scan.Rough.Endpoint
public import WalshSigns.Scan.Rough.Trace
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Rough signing from subset sums. The map construction only needs to establish
the pairwise count in Scattered. The run uses the exact subset sums here, and
run_congr allows their replacement by any implementation correct on the trace. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (Cap IsSign Signer Slots energy)

variable {q L : ℕ} {R ι : Type} [Fintype R] [Fintype ι]

/-- The full row bounds from the rough-signing lemma, including zero columns. -/
theorem solve_spec {η : ℝ} (h : Maps q ι) (c : R → ι → ℝ)
    (hL : 0 < L) (hη : η = 1 / (10 ^ 4 * (L : ℝ) ^ 4))
    (hq : 1 < q) (hq' : (q : ℝ) < Real.exp (11 * L))
    (hsize : 2 * (Fintype.card R : ℝ) + Fintype.card ι ≤ Real.exp L)
    (hh : Scattered η h)
    (hc : ∀ r, (∑ i, |c r i|) ≤ 2 ∧ energy (c r) ≤ 8 * η) :
    (∀ i, IsSign (solve L h (direct c) i)) ∧
    (∀ r, |∑ i, c r i * solve L h (direct c) i| ≤ 1 / (2 * (L : ℝ))) := by
  obtain ⟨hs, hv⟩ := run_spec L hq h c
  have hq₀ : 0 < q := by omega
  refine ⟨hs.frozen hq₀ hq' hsize, fun r => hs.discrepancy hL hsize r ?_⟩
  rw [← hη]
  exact (hv r).trans (allowance_le L hq₀ hh (by rw [hη]; positivity) (hc r))

/-- Apply the same construction at every smaller height of the merge tree. -/
def signer (R : Type) [Fintype R] (L : ℕ) (h : ∀ n, Maps q (Slots n)) : Signer R :=
  fun n c => solve L (h n) (direct c)

theorem signer_spec (R : Type) [Fintype R] (p : Cap) (levels : ℕ)
    (h : ∀ n, Maps q (Slots n))
    (hL : 0 < L) (hη : p.η = 1 / (10 ^ 4 * (L : ℝ) ^ 4))
    (hq : 1 < q) (hq' : (q : ℝ) < Real.exp (11 * L))
    (hsize : ∀ n, n < levels →
      2 * (Fintype.card R : ℝ) + Fintype.card (Slots n) ≤ Real.exp L)
    (hh : ∀ n, n < levels → Scattered p.η (h n)) :
    CappedEnergy.Rough (signer R L h) p (1 / (2 * (L : ℝ))) levels := by
  intro n hn c hc
  refine solve_spec (h n) c hL hη hq hq' (hsize n hn) (hh n hn) (fun r => ?_)
  exact ⟨(hc r).1, (hc r).2.trans (by linarith only [p.pos])⟩

end WalshSigns.Scan.Rough
