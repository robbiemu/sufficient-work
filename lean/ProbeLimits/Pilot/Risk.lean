module

public import ProbeLimits.Pilot.Shift
import ProbeLimits.Rank.Bound.Position
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

/-! Uniform sampling of 32 rows. Compression permits deletion of an isolated
or universal vertex. Each accepted sample then accounts for at least thirteen
units of the resulting hinge bound. -/

@[expose] public section

namespace ProbeLimits.Pilot

open Finset Rank Rank.Bound

/-- The recurrence bounds the hinge sum for every ordered simple graph on a row pool. -/
theorem hinge_le_B {e : Edges} {s : Pool} (h : On e s) (j r : ℕ) :
    hinge e s j r ≤ B s.card e.card j r := by
  generalize hn : s.card = n
  induction n generalizing e s j r with
  | zero =>
    have hs := card_eq_zero.mp hn
    subst s
    have he : e = ∅ := (restrict_id h).symm.trans (by simp [Bound.restrict])
    cases j with
    | zero => simp [hinge, B, he, Bound.restrict]
    | succ k =>
      have no_draw : (∅ : Pool).powersetCard (k+1) = ∅ := powersetCard_eq_empty.mpr (by simp)
      simp [hinge, no_draw]
  | succ n ih =>
    have nonempty : s.Nonempty := card_pos.mp (by omega)
    obtain ⟨f, hf, edges, spread, v, hv, pivot⟩ := compressed h nonempty j r
    apply spread.trans
    rw [← edges]
    have size : (s.erase v).card = n := by rw [card_erase_of_mem hv, hn]; rfl
    have recur (a b : ℕ) : hinge (restrict f (s.erase v)) (s.erase v) a b ≤
        B n (f.card - deg f v) a b := by
      rw [← hf.delete_card v]
      exact ih (hf.induced _) a b size
    have branch (cost : ℕ → ℕ)
        (fixed : ∀ k u, u ∈ (s.erase v).powersetCard k → (adjacent f v ∩ u).card = cost k) :
        hinge f s j r ≤ B n (f.card - deg f v) j r +
        if j = 0 then 0 else B n (f.card - deg f v) (j-1) (r-cost (j-1)) := by
      rw [hinge_delete hf hv j r cost fixed]
      apply Nat.add_le_add (recur j r)
      by_cases h0 : j = 0
      · simp [h0]
      · simpa [h0] using recur (j-1) (r-cost (j-1))
    rw [B, step]
    rcases pivot with isolated | universal
    · have degree : deg f v = 0 := by rw [← hf.adj_card, isolated]; rfl
      apply le_trans _ (le_max_left ..)
      simpa [degree] using branch (fun _ ↦ 0) (fun _ _ _ ↦ by simp [isolated])
    · have degree : deg f v = n := by rw [← hf.adj_card, universal, size]
      have feasible : n ≤ f.card := by
        rw [← degree]
        exact card_le_card (show star f v ⊆ f from filter_subset ..)
      apply le_trans _ (le_max_right ..)
      simp only [feasible, ↓reduceIte]
      simpa [degree] using branch id (fun k u hu ↦ by
        rw [universal, inter_eq_right.mpr (mem_powersetCard.mp hu).1]
        exact (mem_powersetCard.mp hu).2)

/-- Draw 32 distinct rows uniformly and approve when they induce at most 48 inversions. -/
def approved (rank : Equiv.Perm Row) : Finset Pool :=
  (samples 64 32).filter fun u ↦ (restrict (inversions rank) u).card ≤ 48

def approvalProbability (rank : Equiv.Perm Row) : ℚ :=
  ((approved rank).card : ℚ) / (samples 64 32).card

private theorem passing_charge {e f : Edges} (sub : e ⊆ f) (s : Pool) (j r t : ℕ) :
    (r - t) * ((s.powersetCard j).filter fun u ↦ (restrict f u).card ≤ t).card ≤
      hinge e s j r := by
  let pass := (s.powersetCard j).filter fun u ↦ (restrict f u).card ≤ t
  calc
    (r - t) * pass.card = ∑ _u ∈ pass, (r - t) := by simp [Nat.mul_comm]
    _ ≤ ∑ u ∈ pass, (r - (restrict e u).card) := by
      apply sum_le_sum
      intro u hu
      have accepted : (restrict f u).card ≤ t := (mem_filter.mp hu).2
      have fewer : (restrict e u).card ≤ (restrict f u).card :=
        card_le_card (filter_subset_filter _ sub)
      omega
    _ ≤ hinge e s j r := sum_le_sum_of_subset (filter_subset ..)

attribute [local irreducible] inversions B samples approved hinge

/-- Drop inversion edges to 505, then charge every accepted draw to the hinge at 61. -/
theorem risk_le (rank : Equiv.Perm Row) (bad : kendall rank < 1/2) :
    13 * (approved rank).card ≤ B 64 505 32 61 := by
  obtain ⟨smaller, count, sub⟩ := trim_to_count rank 505 ((kendall_lt_half _).mp bad)
  calc
    13 * (approved rank).card ≤ hinge (inversions smaller) univ 32 61 := by
      unfold approved samples
      exact passing_charge sub univ 32 61 48
    _ ≤ B (univ : Pool).card (inversions smaller).card 32 61 :=
      hinge_le_B (ordered smaller) 32 61
    _ = B 64 505 32 61 := by rw [count, card_univ, Fintype.card_fin]

/-- On a perfect order every sample is accepted. -/
theorem approved_of_perfect (rank : Equiv.Perm Row) (perfect : kendall rank = 1) :
    approved rank = samples 64 32 := by
  have empty : inversions rank = ∅ := by
    apply card_eq_zero.mp
    have zero : ((inversions rank).card : ℚ) = 0 := by
      unfold kendall at perfect
      linarith
    exact_mod_cast zero
  simp [approved, empty, Bound.restrict]

theorem perfect_probability (rank : Equiv.Perm Row) (perfect : kendall rank = 1) :
    approvalProbability rank = 1 := by
  rw [approvalProbability, approved_of_perfect rank perfect, samples_card, div_self]
  exact_mod_cast (Nat.choose_pos (by decide : 32 ≤ 64)).ne'

end ProbeLimits.Pilot
