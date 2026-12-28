module

public import ProbeLimits.Pilot.Shift.Counts
import Mathlib.Algebra.BigOperators.Group.Finset.Powerset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Pair samples with exactly one distinguished vertex. Summing the comparison
over the powerset of the common remainder also covers empty and infeasible
sample sizes. -/

@[expose] public section

namespace ProbeLimits.Pilot.Shift

open Finset Rank Rank.Bound

variable {e : Edges} {s t : Pool} {a b : Row}

private def score (e : Edges) (j r : ℕ) (u : Pool) : ℕ :=
  if u.card = j then r - (restrict e u).card else 0

private def four (f : Pool → ℕ) (a b : Row) (u : Pool) : ℕ :=
  f u + f (insert a (insert b u)) + (f (insert a u) + f (insert b u))

private theorem hinge_blocks (e : Edges) (j r : ℕ) (hab : a ≠ b)
    (hta : a ∉ t) (htb : b ∉ t) (restore : insert a (insert b t) = s) :
    hinge e s j r = ∑ u ∈ t.powerset, four (score e j r) a b u := by
  rw [hinge, powersetCard_eq_filter, sum_filter]
  change (∑ u ∈ s.powerset, score e j r u) = _
  have ha : a ∉ insert b t := by simp [hab, hta]
  rw [← restore, sum_powerset_insert ha, sum_powerset_insert htb (score e j r),
    sum_powerset_insert htb (fun u ↦ score e j r (insert a u))]
  simp only [four, sum_add_distrib]
  omega

private theorem four_le (h : On e s) (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b)
    (ht : t ⊆ s) (hta : a ∉ t) (htb : b ∉ t) (j r : ℕ) :
    four (score e j r) a b t ≤ four (score (toward e s a b) j r) a b t := by
  unfold four
  apply Nat.add_le_add
  · simp only [score, restrict_outside h hta htb, both_count h ha hb hab ht hta htb,
      le_refl]
  · simp only [score, card_insert_of_notMem hta, card_insert_of_notMem htb]
    by_cases size : t.card + 1 = j
    · simp only [ite_eq_left size]
      exact single_pair h ha hb hab ht hta htb r
    · simp [size]

/-- Every graph shift weakly increases the sum of the sampled hinges. -/
theorem hinge_le_toward (h : On e s) (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b)
    (j r : ℕ) : hinge e s j r ≤ hinge (toward e s a b) s j r := by
  obtain ⟨t, ht, hta, htb, restore⟩ := exists_remainder ha hb hab
  rw [hinge_blocks e j r hab hta htb restore, hinge_blocks (toward e s a b) j r hab hta htb restore]
  apply sum_le_sum
  intro u hu
  have sub := mem_powerset.mp hu
  exact four_le h ha hb hab (sub.trans ht) (fun hm ↦ hta (sub hm)) (fun hm ↦ htb (sub hm)) j r

end ProbeLimits.Pilot.Shift
