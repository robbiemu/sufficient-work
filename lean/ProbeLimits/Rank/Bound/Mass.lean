module

public import ProbeLimits.Rank.Bound.Graph
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Unnormalized mass of independent samples. Conditioning on a hit erases the pivot and all
of its neighbors, with exactly one factor of its weight. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

def ticket (x : Pool) := ∏ i ∈ x, wt i

theorem ticket_nn (x : Pool) : 0 ≤ ticket x := prod_nonneg fun i _ ↦ wt_nn i

def passed (e : Edges) (x y : Pool) :=
  if independent e (x ∪ y) then ticket x * ticket y else 0

def mass (e : Edges) (a b : Pool) (k l : ℕ) : ℚ :=
  ∑ x ∈ a.powersetCard k, ∑ y ∈ b.powersetCard l, passed e x y

def volume (a b : Pool) (k l : ℕ) := size a k * size b l

theorem vol_nn (a b : Pool) (k l : ℕ) : 0 ≤ volume a b k l :=
  mul_nonneg (size_nn ..) (size_nn ..)

variable {a b x y s : Pool} {e f : Edges} {v : Row} {k l : ℕ}

theorem mass_le_volume (e : Edges) (a b : Pool) (k l : ℕ) :
    mass e a b k l ≤ volume a b k l := by
  unfold mass volume size elem
  rw [sum_mul_sum]
  apply sum_le_sum
  intro x _
  apply sum_le_sum
  intro y _
  change passed e x y ≤ ticket x * ticket y
  unfold passed
  split
  · exact le_rfl
  · exact mul_nonneg (ticket_nn _) (ticket_nn _)

theorem volume_symm (a b : Pool) (k l : ℕ) : volume a b k l = volume b a l k :=
  mul_comm ..

theorem mass_symm (e : Edges) (a b : Pool) (k l : ℕ) :
    mass e a b k l = mass e b a l k := by
  rw [mass,mass,sum_comm]
  exact sum_congr rfl fun _ _ ↦ sum_congr rfl fun x _ ↦ by
    simp only [passed, union_comm, mul_comm]

theorem mass_antitone (he : f ⊆ e) (a b : Pool) (k l : ℕ) :
    mass e a b k l ≤ mass f a b k l := by
  apply sum_le_sum
  intro x _
  apply sum_le_sum
  intro y _
  have h : independent e (x ∪ y) → independent f (x ∪ y) := fun u ↦ u.mono_right he
  have hnn := mul_nonneg (ticket_nn x) (ticket_nn y)
  unfold passed
  split <;> split <;> first | assumption | exact le_rfl | tauto

theorem independent_restrict (h : x ⊆ s) :
    independent (restrict e s) x ↔ independent e x := by
  constructor
  · intro hd
    apply disjoint_left.mpr
    intro p hp he
    obtain ⟨hx,hy⟩ := mem_product.mp hp
    exact disjoint_left.mp hd hp (mem_filter.mpr ⟨he,h hx,h hy⟩)
  · exact fun hd ↦ hd.mono_right (restrict_subset ..)

theorem mass_restrict (ha : a ⊆ s) (hb : b ⊆ s) :
    mass (restrict e s) a b k l = mass e a b k l := by
  refine sum_congr rfl fun x hx ↦ sum_congr rfl fun y hy ↦ ?_
  have hs := union_subset ((mem_powersetCard.mp hx).1.trans ha)
    ((mem_powersetCard.mp hy).1.trans hb)
  simp only [passed,independent_restrict hs]

theorem free_of_insert (h : independent e (insert v x)) :
    independent e x ∧ Disjoint x (adjacent e v) := by
  constructor
  · exact h.mono_left (product_subset_product (subset_insert ..) (subset_insert ..))
  · apply disjoint_left.mpr
    intro p hp hn
    have hi : p ∈ insert v x := mem_insert_of_mem hp
    rcases mem_adj.mp hn with hn|hn
    · exact disjoint_left.mp h (mem_product.mpr ⟨mem_insert_self ..,hi⟩) hn
    · exact disjoint_left.mp h (mem_product.mpr ⟨hi,mem_insert_self ..⟩) hn

private theorem kept {x a : Pool} {k : ℕ} (hx : x ∈ a.powersetCard k)
    (hd : Disjoint x s) : x ∈ (a \ s).powersetCard k := by
  obtain ⟨h₁,h₂⟩ := mem_powersetCard.mp hx
  exact mem_powersetCard.mpr ⟨fun _ h ↦ mem_sdiff.mpr ⟨h₁ h, disjoint_left.mp hd h⟩,h₂⟩

private theorem hit_mass (e : Edges) {v : Row} (hv : v ∉ a) (b : Pool) (k l : ℕ) :
    (∑ x ∈ a.powersetCard k, ∑ y ∈ b.powersetCard l, passed e (insert v x) y) ≤
      wt v * mass e (a \ adjacent e v) (b \ adjacent e v) k l := by
  let N := adjacent e v
  have hs : ((a \ N).powersetCard k ×ˢ (b \ N).powersetCard l) ⊆
      a.powersetCard k ×ˢ b.powersetCard l := by
    exact product_subset_product (powersetCard_mono sdiff_subset)
      (powersetCard_mono sdiff_subset)
  let P (p : Pool × Pool) := passed e (insert v p.1) p.2
  have eq : (∑ p ∈ (a \ N).powersetCard k ×ˢ (b \ N).powersetCard l, P p) =
      ∑ p ∈ a.powersetCard k ×ˢ b.powersetCard l, P p := by
    apply sum_subset hs
    rintro ⟨x,y⟩ hxy hout
    obtain ⟨hx,hy⟩ := mem_product.mp hxy
    simp only [P,passed,insert_union]
    rw [ite_eq_right_iff]
    intro hi
    obtain ⟨_,hd⟩ := free_of_insert hi
    exact (hout (mem_product.mpr
      ⟨kept hx (hd.mono_left subset_union_left),kept hy (hd.mono_left subset_union_right)⟩)).elim
  rw [sum_product,sum_product] at eq
  dsimp only [P] at eq
  rw [← eq,mass,mul_sum]
  apply sum_le_sum
  intro x hx
  rw [mul_sum]
  apply sum_le_sum
  intro y _
  have ht : ticket (insert v x) = wt v * ticket x :=
    prod_insert (fun h ↦ hv (mem_sdiff.mp ((mem_powersetCard.mp hx).1 h)).1)
  simp only [passed,insert_union,ht]
  by_cases hi : independent e (insert v (x ∪ y))
  · rw [ite_eq_left hi, ite_eq_left (free_of_insert hi).1, mul_assoc]
  · rw [ite_eq_right hi]
    apply mul_nonneg (wt_nn _)
    split
    · exact mul_nonneg (ticket_nn _) (ticket_nn _)
    · exact le_rfl

theorem mass_split (e : Edges) (hv : v ∈ a) (b : Pool) (k l : ℕ) :
    mass e a b (k+1) l ≤ mass e (a.erase v) b (k+1) l +
      wt v * mass e (a.erase v \ adjacent e v) (b \ adjacent e v) k l := by
  have hs := sum_choices (notMem_erase v a) k (fun x ↦ ∑ y ∈ b.powersetCard l, passed e x y)
  rw [insert_erase hv] at hs
  unfold mass
  rw [hs]
  exact add_le_add le_rfl (hit_mass e (notMem_erase v a) b k l)

theorem volume_split (hv : v ∈ a) (b : Pool) (k l : ℕ) :
    volume a b (k+1) l =
      volume (a.erase v) b (k+1) l + wt v * volume (a.erase v) b k l := by
  simp only [volume,size_add hv,add_mul,mul_assoc]

end ProbeLimits.Rank.Bound
