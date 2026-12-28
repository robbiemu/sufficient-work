module

public import ProbeLimits.Rank.Bound.Units
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A finite, sufficient test of the position-free graph recursion. Checking the two
endpoint inequalities avoids trusting any rounding used to prepare the candidate. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

namespace Grid

/-- For fixed s and d, compare a proposed column with the preceding degree cap
and with both branches of the graph recursion. -/
def checkF (s d p q prev here lower : ℕ) : Bool :=
  (List.range 506).all fun m ↦
    let z := digit here m
    decide (digit prev m ≤ z) &&
    (if s == 0 || m == 0 then decide (unit ≤ z)
     else if d == 0 || m < d || 64*d < 2*m then true
     else
       let x := q * digit lower (m-d^2)
       decide (x ≤ z*unit) &&
         decide ((unit-p) * digit here (m-d) * unit + p*x ≤ z*unit*unit))

def checkFSlice (light : ℕ → ℕ) (avoid : ℕ → ℕ → ℕ) (A : Data) (s d : ℕ) :=
  checkF s d (light s) (avoid s d) (column A s (d-1)) (column A s d) (column A (s-1) d)

variable {light : ℕ → ℕ} {avoid : ℕ → ℕ → ℕ} {A : Data}

/-- Checking the 8 by 64 columns covers all local states, including ties and
the cases where one residual size vanishes. -/
theorem local_of_check
    (ht : ∀ s d, s ≤ 7 → d ≤ 63 → checkFSlice light avoid A s d = true) :
    LocalCheck light avoid (f A) where
  initial s m D hs hm hd idle := by
    have h := ht s D hs hd
    simp only [checkFSlice,checkF,List.all_eq_true,List.mem_range] at h
    have h' := (Bool.and_eq_true _ _).mp (h m (by omega))
    rw [← rate_unit]
    apply rate_mono
    rcases idle with rfl|rfl <;> simpa [f] using h'.2
  mono s m d D hs hm le hd := by
    apply rate_mono
    induction D,le using Nat.le_induction with
    | base => exact le_rfl
    | succ D _ ih =>
      have h := ht s (D+1) hs hd
      simp only [checkFSlice,checkF,List.all_eq_true,List.mem_range] at h
      apply (ih (by omega)).trans
      exact of_decide_eq_true (((Bool.and_eq_true _ _).mp (h m (by omega))).1)
  step s m d ps hs hm pd dm hd density := by
    have h := ht s d hs hd
    simp only [checkFSlice,checkF,List.all_eq_true,List.mem_range] at h
    have h' := ((Bool.and_eq_true _ _).mp (h m (by omega))).2
    have sm : s ≠ 0 := by omega
    have mm : m ≠ 0 := by omega
    have dd : d ≠ 0 := by omega
    simp only [beq_iff_eq, Bool.or_eq_true, decide_eq_true_eq, sm, mm, dd, not_lt.mpr dm,
      not_lt.mpr density, or_self, ↓reduceIte, Bool.and_eq_true] at h'
    exact ⟨rate_product h'.1, rate_convex h'.2⟩

end Grid

end ProbeLimits.Rank.Bound
