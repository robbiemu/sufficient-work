module

public import ProbeLimits.Rank.Bound.Mass
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Interfaces of the graph and position estimates. Each table is instantiated below by proofs
for the actual seven-subset law. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

/-- Common fixed-point denominator for the integer majorants. -/
def unit : ℕ := 2^48

def rate (a : ℕ) := (a : ℚ) / (unit : ℚ)

theorem rate_nonneg (a : ℕ) : 0 ≤ rate a := by unfold rate; positivity

@[simp] theorem rate_unit : rate unit = 1 := by
  rw [rate,div_self]
  exact_mod_cast (show unit ≠ 0 by decide)

/-- The three conditional inequalities used after choosing a pivot. In the first two
the number drawn from the pivot's side is k+1 and the other side draws l. In the
third, both sides still draw seven, with i and j exclusions respectively. -/
structure Odds (light : ℕ → ℕ) (avoid : ℕ → ℕ → ℕ) (hit : ℕ → ℕ → ℕ → ℕ) : Prop where
  lower : ∀ {a : Pool} {v : Row} {s k : ℕ}, Inside a → v ∈ a →
    1 ≤ s → s ≤ 7 → s ≤ k+1 →
    rate (light s) * size a (k+1) ≤ wt v * size (a.erase v) k
  localAvoid : ∀ {a b N : Pool} {v : Row} {s k l : ℕ}, Inside a → Inside b →
    Disjoint a b → v ∈ a → N ⊆ a.erase v ∪ b →
    1 ≤ s → s ≤ 7 → s ≤ k+1 → s ≤ l →
    volume (a.erase v \ N) (b \ N) k l ≤ rate (avoid s N.card) * volume (a.erase v) b k l
  markedHit : ∀ {a b N : Pool} {v : Row} {i j : ℕ}, Inside a → Inside b →
    Disjoint a b → v ∈ a → N ⊆ a.erase v ∪ b →
    i + a.card = 32 → j + b.card = 32 → i+j ≤ 15 →
    wt v * volume (a.erase v \ N) (b \ N) 6 7 ≤ rate (hit i j N.card) * volume a b 7 7

/-- Either placement of the smaller of the two deletion counts is allowed. -/
def Sides (a b : Pool) := (a ⊆ left ∧ b ⊆ right) ∨ (a ⊆ right ∧ b ⊆ left)

/-- Only permutations with exactly 505 inversions are needed after the deletion lemma. -/
def MarkBound (M : ℕ → ℕ → ℕ → ℕ) : Prop :=
  ∀ (σ : Equiv.Perm Row) (a b : Pool) (i j : ℕ),
    (inversions σ).card = 505 → Sides a b → i + a.card = 32 → j + b.card = 32 →
    i+j ≤ 16 → volume a b 7 7 ≤
      rate (M i j (restrict (inversions σ) (a ∪ b)).card) * volume left right 7 7

theorem Sides.symm {a b : Pool} : Sides a b → Sides b a
  | .inl h => .inr h.symm
  | .inr h => .inl h.symm

theorem Sides.inside {a b : Pool} : Sides a b → Inside a
  | .inl h => .inl h.1
  | .inr h => .inr h.1

theorem Sides.disjoint {a b : Pool} : Sides a b → Disjoint a b
  | .inl h => left_right.mono h.1 h.2
  | .inr h => left_right.symm.mono h.1 h.2

theorem Sides.erase {a b : Pool} (h : Sides a b) (v : Row) : Sides (a.erase v) b :=
  h.imp (fun k ↦ ⟨(erase_subset _ _).trans k.1,k.2⟩)
    (fun k ↦ ⟨(erase_subset _ _).trans k.1,k.2⟩)

end ProbeLimits.Rank.Bound
