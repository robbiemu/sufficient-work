module

public import ProbeLimits.Rank.Bound.Contract
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

/-! Residual inversions limit the degree of a deleted position. Inversions on its
two opposite sides force an entire Cartesian product of residual inversions. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Marks

open Finset

set_option maxRecDepth 4096
attribute [local irreducible] inversions

def before (s : Pool) (v : Row) := s.filter (· < v)
def after (s : Pool) (v : Row) := s.filter (v < ·)

def sideMax (s : Pool) (v : Row) := max (before s v).card (after s v).card

private def lowerInv (σ : Equiv.Perm Row) (s : Pool) (v : Row) :=
  s.filter fun x ↦ x < v ∧ σ v < σ x

private def upperInv (σ : Equiv.Perm Row) (s : Pool) (v : Row) :=
  s.filter fun y ↦ v < y ∧ σ y < σ v

private theorem product_bound (σ : Equiv.Perm Row) (s : Pool) (v : Row) :
    (lowerInv σ s v).card * (upperInv σ s v).card ≤ (restrict (inversions σ) s).card := by
  have h : lowerInv σ s v ×ˢ upperInv σ s v ⊆ restrict (inversions σ) s := by
    rintro ⟨x,y⟩ hp
    simp only [mem_product,lowerInv,upperInv,mem_filter] at hp
    obtain ⟨⟨hxs,hxv,hxσ⟩,hys,hvy,hyσ⟩ := hp
    simp only [restrict,inversions,mem_filter,mem_univ,true_and]
    exact ⟨⟨hxv.trans hvy, hyσ.trans hxσ⟩, hxs, hys⟩
  simpa only [card_product] using card_le_card h

theorem before_add_after (s : Pool) {v : Row} (hv : v ∉ s) :
    (before s v).card + (after s v).card = s.card := by
  have h : after s v = s.filter (fun x ↦ ¬ x < v) := by
    ext x
    simp only [after,mem_filter]
    exact and_congr_right fun hx ↦ ⟨fun h ↦ h.asymm, fun h ↦ lt_of_le_of_ne
      (le_of_not_gt h) (fun e ↦ hv (e ▸ hx))⟩
  rw [h]
  exact card_filter_add_card_filter_not ..

private theorem add_bound {x y M H m : ℕ} (hx : x ≤ M) (hy : y ≤ M) (hp : x*y ≤ m)
    (hM : H ≤ M) (hH : 0 < H) : x+y ≤ M + m/H := by
  by_cases h : x+y ≤ M
  · exact h.trans (Nat.le_add_right ..)
  have he : (x+y-M)+M = x+y := Nat.sub_add_cancel (by omega)
  have hq : (x+y-M)*H ≤ m := calc
    _ ≤ (x+y-M)*M := Nat.mul_le_mul_left _ hM
    _ ≤ x*y := by
      have he' := congrArg (· * M) he
      have hx' := Nat.sub_add_cancel hx
      have hy' := Nat.sub_add_cancel hy
      nlinarith only [he',hx',hy',Nat.zero_le ((M-x)*(M-y)),
        congrArg (· * (M-y)) hx', congrArg (· * M) hy', congrArg (· * x) hy']
    _ ≤ m := hp
  have := (Nat.le_div_iff_mul_le hH).2 hq
  omega

private def crossing (σ : Equiv.Perm Row) (s : Pool) (v : Row) : Edges :=
  (lowerInv σ s v ×ˢ {v}) ∪ ({v} ×ˢ upperInv σ s v)

private theorem crossing_bound (σ : Equiv.Perm Row) (s : Pool) {v : Row}
    (hv : v ∉ s) (hs : 0 < s.card) :
    (crossing σ s v).card ≤ sideMax s v + (restrict (inversions σ) s).card / ((s.card+1)/2) := by
  have hl : lowerInv σ s v ⊆ before s v :=
    fun _ h ↦ mem_filter.mpr ⟨(mem_filter.mp h).1,(mem_filter.mp h).2.1⟩
  have hr : upperInv σ s v ⊆ after s v :=
    fun _ h ↦ mem_filter.mpr ⟨(mem_filter.mp h).1,(mem_filter.mp h).2.1⟩
  have ht := before_add_after s hv
  apply (card_union_le _ _).trans
  simp only [card_product,card_singleton,mul_one,one_mul]
  apply add_bound ((card_le_card hl).trans (le_max_left ..))
    ((card_le_card hr).trans (le_max_right ..)) (product_bound σ s v) _ (by omega)
  omega

/-- The disjoint types of endpoints are kept-kept, deleted-deleted, and a crossing
at a specified deleted row. The middle term permits every deleted pair to invert. -/
theorem position_deletion (σ : Equiv.Perm Row) (s : Pool) (hs : 0 < s.card) :
    (inversions σ).card ≤ (restrict (inversions σ) s).card + sᶜ.card.choose 2 +
      (∑ v ∈ sᶜ, sideMax s v) + sᶜ.card * ((restrict (inversions σ) s).card / ((s.card+1)/2)) := by
  let E := inversions σ
  let pairs := (sᶜ ×ˢ sᶜ).filter fun p ↦ p.1 < p.2
  have cover : E ⊆ (restrict E s ∪ pairs) ∪ sᶜ.biUnion (crossing σ s) := by
    rintro ⟨x,y⟩ hp
    have hinv := hp
    simp only [E,inversions,mem_filter,mem_univ,true_and] at hinv
    obtain ⟨hxy,hyx⟩ := hinv
    by_cases hx : x ∈ s <;> by_cases hy : y ∈ s
    · exact mem_union_left _ (mem_union_left _ (mem_filter.mpr ⟨hp,hx,hy⟩))
    · apply mem_union_right _ (mem_biUnion.mpr ⟨y,mem_compl.mpr hy,?_⟩)
      exact mem_union_left _ (mem_product.mpr ⟨mem_filter.mpr ⟨hx,hxy,hyx⟩,mem_singleton_self _⟩)
    · apply mem_union_right _ (mem_biUnion.mpr ⟨x,mem_compl.mpr hx,?_⟩)
      exact mem_union_right _ (mem_product.mpr ⟨mem_singleton_self _,mem_filter.mpr ⟨hy,hxy,hyx⟩⟩)
    · exact mem_union_left _ (mem_union_right _ (mem_filter.mpr
        ⟨mem_product.mpr ⟨mem_compl.mpr hx,mem_compl.mpr hy⟩,hxy⟩))
  have hc := (card_le_card cover).trans (card_union_le _ _)
  have hp := card_union_le (restrict E s) pairs
  have hb := (card_biUnion_le (s := sᶜ) (t := crossing σ s)).trans
    (sum_le_sum fun _ hv ↦ crossing_bound σ s (mem_compl.mp hv) hs)
  rw [sum_add_distrib,sum_const,Nat.nsmul_eq_mul] at hb
  have he : pairs.card = sᶜ.card.choose 2 := card_product_filter_lt
  dsimp only [E] at hc hp
  omega

end ProbeLimits.Rank.Bound.Marks
