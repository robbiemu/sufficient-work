module

public import WalshSigns.Scan.Blocks.Correct
public import WalshSigns.Scan.Blocks.Trace
public import WalshSigns.Scan.Blocks.Work
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Common directions using block sums only. The map collision condition supplies
the rough signer used at every smaller height. No rough-signing hypothesis or
choice of a successful vector is required from the caller. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Cap Slots Guarantees select_spec energy total)

variable {X : Type} [Fintype X] {n q : ℕ} {D : ℝ}

theorem run_spec (L : ℕ) (h : Maps q) (p : Cap) (a : X → Slots n → ℝ)
    (w : X → ℝ) (query : Query X n)
    (he : ∀ u ∈ (run L h query w).calls, query u = direct p a u)
    (hL : 0 < L) (hη : p.η = 1 / (10 ^ 4 * (L : ℝ) ^ 4))
    (hq : 1 < q) (hq' : (q : ℝ) < Real.exp (11 * L))
    (hsize : ∀ i, i < n → 2 * (Fintype.card X : ℝ) + Fintype.card (Slots i) ≤ Real.exp L)
    (hh : ∀ i, i < n → Rough.Scattered p.η (h i))
    (hD : D ^ 2 ≤ p.limit) (hdepth : 1 + n * (4 / p.η) ≤ D)
    (hslack : n * (1 / (2 * (L : ℝ))) ≤ 1) (ha : ∀ x, energy (a x) ≤ 1) :
    let out := run L h query w
    Guarantees w D a out.signs ∧
      (∀ x, out.z x = total (a x) out.signs) ∧ (∀ x, out.v x = energy (a x)) := by
  rw [run_congr L h query w (direct p a) he]
  obtain ⟨hsel, hz, hv⟩ := run_direct L h p a w hq hq' hsize
  have hsmall : p.η ≤ 1 / 4 := by
    rw [hη]
    have h₁ : (1 : ℝ) ≤ L := by exact_mod_cast hL
    have h₄ : 1 ≤ (L : ℝ) ^ 4 := one_le_pow₀ h₁
    exact one_div_le_one_div_of_le (by norm_num) (by linarith only [h₄])
  have good := Rough.signer_spec X p n h hL hη hq hq' hsize hh
  refine ⟨?_, hz, hv⟩
  rw [hsel]
  exact select_spec p w _ hsmall hD (by positivity) hdepth hslack good a ha

end WalshSigns.Scan.Blocks
