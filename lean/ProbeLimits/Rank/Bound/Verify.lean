module

public import ProbeLimits.Rank.Bound.PositionCheck
public import ProbeLimits.Rank.Bound.GraphCheck
public import ProbeLimits.Rank.Bound.Position
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Slice the integer check into independent reductions. Every feasible split and every
degree cap are recovered from their block and low three bits. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

namespace Grid

def graphBlock (light : ℕ → ℕ) (avoid : ℕ → ℕ → ℕ) (A : Data) (s k : Fin 8) :=
  (List.range 8).all fun l ↦ checkFSlice light avoid A s.val (8*k.val+l)

def positionBlock (hit M : Three) (A B : Data) (h : Fin 17) (i : Fin 9) (k : Fin 8) :=
  if h.val < 2*i.val then true else
    (List.range 8).all fun l ↦ checkRSlice hit M A B i.val (h.val-i.val) (8*k.val+l)

variable {light : ℕ → ℕ} {avoid : ℕ → ℕ → ℕ} {hit M : Three} {A B : Data}

theorem checked_local (test : ∀ s k, graphBlock light avoid A s k = true) :
    LocalCheck light avoid (f A) := by
  apply local_of_check
  intro s d hs hd
  have h := test ⟨s, by omega⟩ ⟨d/8, by omega⟩
  rw [graphBlock, List.all_eq_true] at h
  simpa only [Nat.div_add_mod] using h (d%8) (List.mem_range.mpr (by omega))

theorem checked_global (sym : ∀ i j m, M j i m = M i j m)
    (test : ∀ h i k, positionBlock hit M A B h i k = true)
    (root : r B 0 0 505 63 * 10000000000 ≤ 496927925 * unit) :
    GlobalCheck hit M (f A) (r B) := by
  apply global_of_check sym _ root
  intro i j d sorted small hd
  have h := test ⟨i+j, by omega⟩ ⟨i, by omega⟩ ⟨d/8, by omega⟩
  have hl : ¬ i+j < 2*i := by omega
  simp only [positionBlock,hl,↓reduceIte,List.all_eq_true,Nat.add_sub_cancel_left] at h
  simpa only [Nat.div_add_mod] using h (d%8) (List.mem_range.mpr (by omega))

end Grid

end ProbeLimits.Rank.Bound
