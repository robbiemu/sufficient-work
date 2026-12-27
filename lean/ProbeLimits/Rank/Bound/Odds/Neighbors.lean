module

public import ProbeLimits.Rank.Bound.Odds.Avoidance
import Mathlib.Tactic.Ring

/-! After including a pivot, its neighbors divide into two disjoint forbidden
sets. The maximum ranges over every such split, including the empty split. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

open Finset

private theorem le_maxBefore (f : ℕ → ℕ) {t n : ℕ} (ht : t < n) : f t ≤ maxBefore f n := by
  induction n with
  | zero => omega
  | succ n ih =>
    by_cases h : t < n
    · exact (ih h).trans (le_max_left ..)
    · obtain rfl : t = n := by omega
      exact le_max_right ..

private theorem split_upper {i j d s t u : ℕ} (hd : t + u = d)
    (ht : i + 1 + t ≤ 32) (hu : j + u ≤ 32) :
    rate (avoidHalf (i+1) t (s-1)) * rate (avoidHalf j u s) ≤ rate (neighbors i j d s) := by
  refine (round_product ..).trans (rate_order ?_)
  let f (r : ℕ) := if d-r ≤ 32-j then
    ceiling (avoidHalf (i+1) r (s-1) * avoidHalf j (d-r) s) unit else 0
  have chosen := le_maxBefore f (t := t) (n := min d (31-i)+1) (by omega)
  simpa only [f,show d-t = u by omega, ite_eq_left (show u ≤ 32-j by omega),neighbors] using chosen

theorem avoid_neighbors {p q N : Pool} {s k l i j : ℕ} (hp : Inside p) (hq : Inside q)
    (hd : Disjoint p q) (hN : N ⊆ p ∪ q)
    (hcap : i+1+p.card ≤ 32) (hcap' : j+q.card ≤ 32) (hk : s-1 ≤ k) (hl : s ≤ l) :
    volume (p \ N) (q \ N) k l ≤ rate (neighbors i j N.card s) * volume p q k l := by
  let t := (p ∩ N).card
  let u := (q ∩ N).card
  have partition : (p ∩ N) ∪ (q ∩ N) = N := by
    ext x
    simp only [mem_union,mem_inter]
    constructor
    · exact fun h ↦ h.elim And.right And.right
    · intro h
      exact (mem_union.mp (hN h)).imp (fun hx ↦ ⟨hx,h⟩) (fun hx ↦ ⟨hx,h⟩)
  have count : t+u = N.card := by
    dsimp [t,u]
    rw [← card_union_of_disjoint (hd.mono inter_subset_left inter_subset_left),partition]
  have ht : t ≤ p.card := card_le_card inter_subset_left
  have hu : u ≤ q.card := card_le_card inter_subset_left
  let a := avoidHalf (i+1) t (s-1)
  let b := avoidHalf j u s
  have h₁ : size (p \ N) k ≤ rate a * size p k := half_avoid hp N hcap hk
  have h₂ : size (q \ N) l ≤ rate b * size q l := half_avoid hq N hcap' hl
  have hprod : rate a * rate b ≤ rate (neighbors i j N.card s) :=
    split_upper count (by omega) (by omega)
  calc
    volume (p \ N) (q \ N) k l ≤ (rate a * size p k) * (rate b * size q l) :=
      mul_le_mul h₁ h₂ (size_nn ..) (mul_nonneg (rate_nonneg _) (size_nn ..))
    _ = (rate a * rate b) * volume p q k l := by unfold volume; ring
    _ ≤ _ := mul_le_mul_of_nonneg_right hprod (vol_nn ..)

end ProbeLimits.Rank.Bound.Odds
