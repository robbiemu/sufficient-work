module

public import CalibrationInformation.Normal.Lower.Source
import Mathlib.Tactic.Linarith

/-! Integer levels with a bounded residual. Consecutive translates of an
interval cover all intermediate requests whenever the next stride fits. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

private theorem right_grid (n : ℕ) (s r x : ℚ) (hs : s ≤ 2*r)
    (lo : -r ≤ x) (hi : x ≤ n*s+r) :
    ∃ k : ℕ, k ≤ n ∧ |x-k*s| ≤ r := by
  induction n with
  | zero =>
    refine ⟨0, by omega, ?_⟩
    simpa using abs_le.mpr ⟨lo, by simpa using hi⟩
  | succ n ih =>
    by_cases h : x ≤ n*s+r
    · obtain ⟨k,hk,hx⟩ := ih h
      exact ⟨k, by omega, hx⟩
    · refine ⟨n+1, by omega, abs_le.mpr ⟨?_, ?_⟩⟩ <;> push_cast at hi ⊢ <;> linarith

theorem centered_grid (n : ℕ) (s r x : ℚ) (hgap : s ≤ 2*r)
    (h : |x| ≤ n*s+r) : ∃ k : ℤ, |k| ≤ n ∧ |x-k*s| ≤ r := by
  rw [abs_le] at h
  obtain ⟨v, hv, hx⟩ := right_grid (2*n) s r (x+n*s) hgap
    (by linarith [h.1]) (by push_cast; linarith [h.2])
  refine ⟨(v : ℤ)-n, abs_le.mpr ⟨by omega, by omega⟩, ?_⟩
  convert hx using 2
  push_cast
  ring

theorem split_level (n b : ℕ) (z : ℤ) (hz : |z| ≤ n*b) :
    ∃ f : Fin n → ℤ, (∑ k, f k) = z ∧ ∀ k, |f k| ≤ b := by
  induction n generalizing z with
  | zero =>
    have he : z = 0 := by simp at hz; exact hz
    subst z
    exact ⟨fun _ ↦ 0, by simp, by simp⟩
  | succ n ih =>
    let k := max (-(b : ℤ)) (min b z)
    have hk : |k| ≤ b := by rw [abs_le]; dsimp [k]; omega
    have hr : |z-k| ≤ n*b := by
      rw [abs_le] at hz ⊢
      dsimp [k]
      push_cast at hz
      rw [add_mul, one_mul] at hz
      have hn : (0:ℤ) ≤ n*b := by positivity
      omega
    obtain ⟨f,hs,hf⟩ := ih (z-k) hr
    refine ⟨Fin.cons k f, ?_, ?_⟩
    · rw [Fin.sum_univ_succ]
      simpa using congrArg (k+·) hs
    · intro i
      refine Fin.cases ?_ (fun j ↦ ?_) i
      · simpa using hk
      · simpa using hf j

end CalibrationInformation.Normal.Lower
