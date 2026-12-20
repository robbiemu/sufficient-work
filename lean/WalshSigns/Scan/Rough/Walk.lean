module

public import WalshSigns.Scan.Rough.Run
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The row cache starts at zero and records the signed sums exactly. Each
variance increment is charged against the current map, regardless of the past. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (energy)

variable {q t : ℕ} {R ι : Type} [Fintype R] [Fintype ι] {θ : ℝ}
  {c : R → ι → ℝ} {s : State R ι}

structure Invariant (q : ℕ) (θ : ℝ) (c : R → ι → ℝ) (t : ℕ) (s : State R ι) : Prop where
  grid : ∀ i, Grid.On q (s.y i)
  exactSum : ∀ r, s.x r = ∑ i, c r i * s.y i
  weight : Real.exp (t * (1 / (q : ℝ)) ^ 2) ≤ s.w
  bound : potential θ s ≤ 2 * (Fintype.card R : ℝ) + Fintype.card ι

theorem initial_invariant (q : ℕ) (θ : ℝ) (c : R → ι → ℝ) :
    Invariant q θ c 0 (initial R ι) := by
  refine ⟨fun _ => Grid.on_zero q, ?_, ?_, (initial_potential θ).le⟩
  · intro r
    simp [initial]
  · simp [initial]

theorem transition_spec (hq : 1 < q) (g : ι → Fin q) (hs : Invariant q θ c t s) :
    Invariant q θ c (t + 1) (transition θ (direct c) g s).next ∧
    ∀ r, (transition θ (direct c) g s).next.V r ≤
      s.V r + mass g (c r) / (q : ℝ) ^ 2 := by
  let z := answers (direct c) (request g s.y)
  let δ := (choose (score θ g s z)).signs
  have hd := choose_sign (score θ g s z)
  change Invariant q θ c (t + 1) (advance g s z δ) ∧
    ∀ r, s.V r + variance (z r) ≤ _
  refine ⟨⟨?_, ?_, weight_step hq hs.weight, ?_⟩, ?_⟩
  · exact fun i => (hs.grid i).move (by omega) (hd (g i))
  · intro r
    change s.x r + jump (z r) δ = _
    rw [hs.exactSum]
    exact jump_eq g s.y c r δ
  · have hw := (Real.exp_pos _).le.trans hs.weight
    exact (advance_le θ g s z hq hw).trans hs.bound
  · exact fun r => add_le_add le_rfl (variance_le g s.y c r)

theorem walk_spec (hq : 1 < q) (h : Maps q ι) (ts : List (Fin q))
    (hs : Invariant q θ c t s) :
    Invariant q θ c (t + ts.length) (walk θ h (direct c) ts s).state ∧
    ∀ r, (walk θ h (direct c) ts s).state.V r ≤ s.V r + allowance h (c r) ts := by
  induction ts generalizing t s with
  | nil =>
    refine ⟨hs, ?_⟩
    simp [walk, allowance]
  | cons k ks ih =>
    obtain ⟨hs', hinc⟩ := transition_spec hq (h k) hs
    obtain ⟨hs'', hv⟩ := ih hs'
    refine ⟨?_, fun r => ?_⟩
    · rw [List.length_cons, show t + (ks.length + 1) = t + 1 + ks.length by ring]
      exact hs''
    · rw [allowance_cons, ← add_assoc]
      exact (hv r).trans (add_le_add (hinc r) le_rfl)

theorem run_spec (L : ℕ) (hq : 1 < q) (h : Maps q ι) (c : R → ι → ℝ) :
    Invariant q (temperature L) c (12 * L * q ^ 2) (run L h (direct c)).state ∧
    ∀ r, (run L h (direct c)).state.V r ≤ allowance h (c r) (schedule L q) := by
  obtain ⟨hs, hv⟩ := walk_spec hq h (schedule L q) (initial_invariant q (temperature L) c)
  rw [zero_add, schedule_length] at hs
  refine ⟨hs, fun r => ?_⟩
  simpa only [run, initial, Pi.zero_apply, zero_add] using hv r

end WalshSigns.Scan.Rough
