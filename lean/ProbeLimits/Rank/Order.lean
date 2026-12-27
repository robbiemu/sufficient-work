module

public import ProbeLimits.Sampling
public import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Data.Fintype.Prod
public import Mathlib.Order.Interval.Finset.Fin
import Mathlib.Tactic.Linarith

/-! The marked reversals in the thirteen-probe converse. IDs increase in proxy order.
Smaller numerical keys come first in the reference order. -/

@[expose] public section

namespace ProbeLimits.Rank

open Finset

abbrev Row := Fin 64

/-- The inversion graph has one oriented representative for every discordant pair. -/
def inversions {K : Type*} [LinearOrder K] (key : Row → K) : Finset (Row × Row) :=
  univ.filter (fun p ↦ p.1 < p.2 ∧ key p.2 < key p.1)

def kendall {K : Type*} [LinearOrder K] (key : Row → K) : ℚ :=
  1 - 2 * ((inversions key).card : ℚ) / 2016

theorem kendall_lt_half {K : Type*} [LinearOrder K] (key : Row → K) :
    kendall key < 1 / 2 ↔ 505 ≤ (inversions key).card := by
  unfold kendall
  constructor
  · intro h
    have hn : (504 : ℚ) < (inversions key).card := by linarith
    exact_mod_cast hn
  · intro h
    have hn : (505 : ℚ) ≤ (inversions key).card := by exact_mod_cast h
    linarith

def baseKey (i : Row) : ℕ := 64 + i.val

/-- Marks from the last half move to the front and marks from the first half move to the
back. Both moved blocks run in reverse order. The middle keys keep their original values. -/
def movedKey (marks : Finset Row) (i : Row) : ℕ :=
  if i ∈ marks then
    if i.val < 32 then 128 + (63 - i.val) else 63 - i.val
  else baseKey i

theorem unmarked_key {marks : Finset Row} {i : Row} (hi : i ∉ marks) :
    movedKey marks i = baseKey i := by simp [movedKey, hi]

theorem baseKey_strict : StrictMono baseKey := by
  intro i j hij
  exact Nat.add_lt_add_left hij 64

theorem movedKey_injective (marks : Finset Row) : Function.Injective (movedKey marks) := by
  intro i j h
  have hi := i.isLt
  have hj := j.isLt
  apply Fin.ext
  unfold movedKey baseKey at h
  repeat' split at h
  all_goals omega

def firstMarks (marks : Finset Row) := marks.filter fun i ↦ i.val < 32

def lastMarks (marks : Finset Row) := marks.filter fun i ↦ ¬ i.val < 32

theorem marks_split (marks : Finset Row) :
    (firstMarks marks).card + (lastMarks marks).card = marks.card :=
  card_filter_add_card_filter_not ..

theorem moved_inverts_iff {marks : Finset Row} {i j : Row} (hij : i < j) :
    movedKey marks j < movedKey marks i ↔ i ∈ firstMarks marks ∨ j ∈ lastMarks marks := by
  have hi := i.isLt
  have hj := j.isLt
  change i.val < j.val at hij
  simp only [movedKey, baseKey, firstMarks, lastMarks, mem_filter]
  by_cases hmi : i ∈ marks <;> by_cases hmj : j ∈ marks <;>
    by_cases hli : i.val < 32 <;> by_cases hlj : j.val < 32 <;>
    simp [hmi, hmj, hli, hlj] <;> omega

def distance (i : Row) : ℕ := max (63 - i.val) i.val

private def laterEdges (marks : Finset Row) :=
  ((firstMarks marks) ×ˢ (univ : Finset Row)).filter (fun p ↦ p.1 < p.2)

private def earlierEdges (marks : Finset Row) :=
  ((univ : Finset Row) ×ˢ (lastMarks marks)).filter (fun p ↦ p.1 < p.2)

private theorem edges_union (marks : Finset Row) :
    laterEdges marks ∪ earlierEdges marks = inversions (movedKey marks) := by
  ext ⟨i, j⟩
  simp only [inversions, laterEdges, earlierEdges, mem_union, mem_filter,
    mem_product, mem_univ, and_true, true_and]
  by_cases h : i < j <;> simp [h, moved_inverts_iff]

private theorem edges_inter (marks : Finset Row) :
    laterEdges marks ∩ earlierEdges marks = (firstMarks marks) ×ˢ (lastMarks marks) := by
  ext ⟨i, j⟩
  simp only [laterEdges, earlierEdges, firstMarks, lastMarks, mem_inter, mem_filter,
    mem_product, mem_univ, and_true, true_and]
  constructor
  · rintro ⟨⟨hi, _⟩, hj, _⟩
    exact ⟨hi, hj⟩
  · rintro ⟨⟨hi, h1⟩, hj, h2⟩
    have hij : i < j := by change i.val < j.val; omega
    exact ⟨⟨⟨hi, h1⟩, hij⟩, ⟨hj, h2⟩, hij⟩

private theorem later_card (marks : Finset Row) :
    (laterEdges marks).card = ∑ i ∈ firstMarks marks, distance i := by
  unfold laterEdges
  rw [card_eq_sum_ones, sum_filter, sum_product]
  apply sum_congr rfl
  intro i hi
  have hl := (mem_filter.mp hi).2
  simp only [sum_boole, Nat.cast_id, filter_lt_eq_Ioi, Fin.card_Ioi]
  exact (max_eq_left (show i.val ≤ 63 - i.val by omega)).symm

private theorem earlier_card (marks : Finset Row) :
    (earlierEdges marks).card = ∑ j ∈ lastMarks marks, distance j := by
  unfold earlierEdges
  rw [card_eq_sum_ones, sum_filter, sum_product, sum_comm]
  apply sum_congr rfl
  intro j hj
  have hl := (mem_filter.mp hj).2
  have heq : (univ.filter (fun i : Row ↦ i < j)) = Iio j := by ext; simp
  simp only [sum_boole, Nat.cast_id, heq, Fin.card_Iio]
  exact (max_eq_right (show 63 - j.val ≤ j.val by omega)).symm

/-- In each half every marked row contributes its distance from the farther end.
Precisely the cross-half marked pairs are counted in both sums. -/
theorem moved_inversions (marks : Finset Row) :
    (inversions (movedKey marks)).card + (firstMarks marks).card * (lastMarks marks).card =
      ∑ i ∈ marks, distance i := by
  rw [← edges_union, ← card_product, ← edges_inter, card_union_add_card_inter,
    later_card, earlier_card]
  exact sum_filter_add_sum_filter_not ..

end ProbeLimits.Rank
