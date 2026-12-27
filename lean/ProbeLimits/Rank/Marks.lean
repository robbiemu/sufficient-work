module

public import ProbeLimits.Rank.Order
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

/-! The five classes of marked subsets. Every subset of positive weight gives
a reference order below the Kendall target. -/

@[expose] public section

namespace ProbeLimits.Rank

open Finset

def bin (i : Row) : Fin 8 :=
  ⟨(distance i - 32) / 4, by
    have hi := i.isLt
    unfold distance
    omega⟩

def binSum (marks : Finset Row) : ℕ := ∑ i ∈ marks, (bin i).val

structure MarkClass where
  size : ℕ
  score : ℕ
  weight : ℕ
  count : ℕ
deriving DecidableEq

/-- The last field records the eligible-subset count in the archived table. -/
def markClass : Fin 5 → MarkClass
  | 0 => ⟨10, 53, 300, 229303488⟩
  | 1 => ⟨11, 46, 50, 24149773448⟩
  | 2 => ⟨12, 40, 14, 172868284744⟩
  | 3 => ⟨13, 33, 5, 175816756504⟩
  | 4 => ⟨14, 27, 1, 35852375168⟩

abbrev Eligible (marks : Finset Row) (c : MarkClass) : Prop :=
  marks.card = c.size ∧ binSum marks = c.score

def markWeight (marks : Finset Row) : ℕ :=
  ∑ l : Fin 5, if Eligible marks (markClass l) then (markClass l).weight else 0

def mass (allowed : Finset Row) : ℕ := ∑ marks ∈ allowed.powerset, markWeight marks

theorem markClass_arithmetic :
    (∀ l, 505 + (markClass l).size ^ 2 / 4 ≤ 32 * (markClass l).size + 4 * (markClass l).score) ∧
    ∑ l, (markClass l).weight * (markClass l).count = 4611371862904 := by decide +kernel

private theorem distance_bound (i : Row) : 32 + 4 * (bin i).val ≤ distance i := by
  have hi := i.isLt
  unfold bin distance
  dsimp
  omega

private theorem cross_bound (a b : ℕ) : a * b ≤ (a + b) ^ 2 / 4 := by
  have hz : 4 * ((a : ℤ) * b) ≤ ((a : ℤ) + b) ^ 2 := by
    nlinarith only [sq_nonneg ((a : ℤ) - b)]
  have hn : 4 * (a * b) ≤ (a + b) ^ 2 := by exact_mod_cast hz
  omega

theorem eligible_bad {marks : Finset Row} {l : Fin 5} (h : Eligible marks (markClass l)) :
    505 ≤ (inversions (movedKey marks)).card := by
  have hd := sum_le_sum (s := marks) fun i _ ↦ distance_bound i
  simp only [sum_add_distrib, sum_const, Nat.nsmul_eq_mul, ← mul_sum] at hd
  have hcross := cross_bound (firstMarks marks).card (lastMarks marks).card
  rw [marks_split] at hcross
  have hclass := markClass_arithmetic.1 l
  obtain ⟨ht, hs⟩ := h
  simp only [← ht, ← hs] at hclass
  have hinv := moved_inversions marks
  unfold binSum at hclass
  omega

theorem positive_mark_bad {marks : Finset Row} (h : 0 < markWeight marks) :
    kendall (movedKey marks) < 1 / 2 := by
  apply (kendall_lt_half _).2
  by_contra hbad
  have hall (l : Fin 5) : ¬ Eligible marks (markClass l) :=
    fun hel ↦ hbad (eligible_bad hel)
  simp [markWeight, hall] at h

def histogram (probes : Finset Row) (j : Fin 8) : ℕ :=
  (probes.filter (fun i ↦ bin i = j)).card

theorem histogram_full : ∀ j, histogram univ j = 8 := by decide +kernel

theorem histogram_sum (probes : Finset Row) : ∑ j, histogram probes j = probes.card :=
  (card_eq_sum_card_fiberwise (f := bin) (s := probes) (t := univ)
    (fun _ _ ↦ mem_univ _)).symm

theorem histogram_le (probes : Finset Row) (j : Fin 8) : histogram probes j ≤ 8 := by
  rw [← histogram_full j]
  exact card_le_card (filter_subset_filter _ (subset_univ probes))

theorem histogram_compl (probes : Finset Row) (j : Fin 8) :
    histogram probesᶜ j = 8 - histogram probes j := by
  have heq : probesᶜ.filter (fun i ↦ bin i = j) =
      (univ.filter (fun i ↦ bin i = j)) \ (probes.filter (fun i ↦ bin i = j)) := by
    ext i
    simp only [mem_filter, mem_compl, mem_sdiff, mem_univ, true_and]
    tauto
  rw [← histogram_full j]
  unfold histogram
  rw [heq, card_sdiff_of_subset (filter_subset_filter _ (subset_univ probes))]

end ProbeLimits.Rank
