module

public import ProbeLimits.Rank.Bound.Weights
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! One maximum-degree deletion in a graph with one ordered pair per edge. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

def On (e : Edges) (s : Pool) : Prop :=
  ∀ p ∈ e, p.1 < p.2 ∧ p.1 ∈ s ∧ p.2 ∈ s

def restrict (e : Edges) (s : Pool) := e.filter fun p ↦ p.1 ∈ s ∧ p.2 ∈ s

def star (e : Edges) (v : Row) := e.filter fun p ↦ p.1 = v ∨ p.2 = v

def deg (e : Edges) (v : Row) := (star e v).card

def adjacent (e : Edges) (v : Row) : Pool :=
  (star e v).image fun p ↦ if p.1 = v then p.2 else p.1

def Cap (e : Edges) (d : ℕ) : Prop := ∀ v, deg e v ≤ d

variable {a b s t : Pool} {e f : Edges} {v x : Row} {d : ℕ}

theorem On.sub (h : On e s) (hs : f ⊆ e) : On f s :=
  fun p hp ↦ h p (hs hp)

theorem Cap.sub (h : Cap e d) (hs : f ⊆ e) : Cap f d :=
  fun v ↦ le_trans (card_le_card (filter_subset_filter _ hs)) (h v)

theorem On.induced (h : On e s) (t : Pool) : On (restrict e t) t := by
  intro p hp
  obtain ⟨he,ha,hb⟩ := mem_filter.mp hp
  exact ⟨(h p he).1,ha,hb⟩

@[simp] theorem restrict_subset (e : Edges) (s : Pool) : restrict e s ⊆ e := filter_subset ..

theorem restrict_id (h : On e s) : restrict e s = e :=
  filter_eq_self.mpr fun p hp ↦ (h p hp).2

theorem restrict_nested (h : t ⊆ s) : restrict (restrict e s) t = restrict e t := by
  ext p
  simp only [restrict, mem_filter]
  exact ⟨fun k ↦ ⟨k.1.1,k.2⟩, fun k ↦ ⟨⟨k.1,h k.2.1,h k.2.2⟩,k.2⟩⟩

@[simp] theorem mem_adj : x ∈ adjacent e v ↔ (v,x) ∈ e ∨ (x,v) ∈ e := by
  simp only [adjacent, star, mem_image, mem_filter]
  constructor
  · rintro ⟨⟨y,z⟩,⟨h,hv⟩,hx⟩
    dsimp at hv hx
    split at hx
    · left; subst_vars; exact h
    · right
      have hz : z = v := hv.resolve_left (by assumption)
      subst_vars
      exact h
  · rintro (h|h)
    · exact ⟨(v,x),⟨h,Or.inl rfl⟩,by simp⟩
    · exact ⟨(x,v),⟨h,Or.inr rfl⟩,by simp; exact Eq.symm⟩

theorem On.adj_subset (h : On e s) (v : Row) : adjacent e v ⊆ s.erase v := by
  intro x hx
  rcases mem_adj.mp hx with h'|h'
  · obtain ⟨hle,_,ht⟩ := h _ h'
    exact mem_erase.mpr ⟨hle.ne',ht⟩
  · obtain ⟨hle,ht,_⟩ := h _ h'
    exact mem_erase.mpr ⟨hle.ne,ht⟩

theorem On.adj_card (h : On e s) (v : Row) : (adjacent e v).card = deg e v := by
  apply card_image_iff.mpr
  rintro ⟨a,b⟩ hp ⟨c,d⟩ hq he
  obtain ⟨hp,hv⟩ := mem_filter.mp hp
  obtain ⟨hq,hw⟩ := mem_filter.mp hq
  have hab := (h _ hp).1
  have hcd := (h _ hq).1
  dsimp at hv hw hab hcd he
  simp only [Prod.mk.injEq]
  rcases hv with rfl|rfl <;> rcases hw with e1|e1 <;> subst_vars <;>
    simp [hab.ne, hcd.ne] at he <;> subst_vars <;> first | exact ⟨rfl,rfl⟩ | exact (hab.asymm hcd).elim

theorem On.cap_rows (h : On e s) : Cap e 63 := by
  intro v
  rw [← h.adj_card]
  have hsub : adjacent e v ⊆ (univ : Pool).erase v :=
    (h.adj_subset v).trans (erase_subset_erase _ (subset_univ _))
  simpa using card_le_card hsub

theorem On.edge_count (h : On e s) : ∑ v ∈ s, deg e v = 2 * e.card := by
  have hd (v : Row) : deg e v =
      ∑ p ∈ e, ((if p.1 = v then 1 else 0) + (if p.2 = v then 1 else 0) : ℕ) := by
    rw [deg,star,card_eq_sum_ones,sum_filter]
    apply sum_congr rfl
    intro p hp
    have hlt := (h p hp).1
    by_cases h₁ : p.1 = v <;> by_cases h₂ : p.2 = v <;> simp [h₁,h₂]
    exact (hlt.ne (h₁.trans h₂.symm)).elim
  simp_rw [hd]
  rw [sum_comm]
  have ht (p) (hp : p ∈ e) :
      (∑ v ∈ s, ((if p.1 = v then 1 else 0) + (if p.2 = v then 1 else 0) : ℕ)) = 2 := by
    obtain ⟨_,ha,hb⟩ := h _ hp
    simp [sum_add_distrib,ha,hb]
  rw [sum_congr rfl ht, sum_const, Nat.mul_comm]
  simp

theorem On.pivot (h : On e s) (hm : 0 < e.card) :
    ∃ v ∈ s, Cap e (deg e v) ∧ 0 < deg e v ∧ deg e v ≤ e.card ∧
      deg e v < s.card ∧ 2 * e.card ≤ s.card * deg e v := by
  obtain ⟨p,hp⟩ := card_pos.mp hm
  obtain ⟨v,hv,best⟩ := exists_max_image s (deg e) ⟨p.1,(h p hp).2.1⟩
  have ht : 2 * e.card ≤ s.card * deg e v := by
    rw [← h.edge_count]
    simpa using sum_le_sum best
  have cap : Cap e (deg e v) := by
    intro w
    by_cases hw : w ∈ s
    · exact best w hw
    · have he : star e w = ∅ := by
        apply eq_empty_of_forall_notMem
        intro p hp
        obtain ⟨hp,hw'⟩ := mem_filter.mp hp
        obtain ⟨_,ha,hb⟩ := h _ hp
        rcases hw' with rfl|rfl <;> contradiction
      simp [deg,he]
  have hpos : 0 < deg e v := by
    by_contra! h0
    rw [Nat.eq_zero_of_le_zero h0, Nat.mul_zero] at ht
    omega
  have hs := card_le_card (h.adj_subset v)
  rw [h.adj_card, card_erase_of_mem hv] at hs
  exact ⟨v,hv,cap,hpos,card_le_card (filter_subset ..),by omega,ht⟩

theorem On.delete_card (h : On e s) (v : Row) :
    (restrict e (s.erase v)).card = e.card - deg e v := by
  have hsd : restrict e (s.erase v) = e \ star e v := by
    ext p
    simp only [restrict,star,mem_sdiff,mem_erase,mem_filter]
    by_cases hp : p ∈ e
    · obtain ⟨_,ha,hb⟩ := h p hp
      simp [hp,ha,hb]
    · simp [hp]
  rw [hsd, deg,card_sdiff_of_subset (show star e v ⊆ e from filter_subset ..)]

theorem On.delete_closed (h : On e s) (v : Row) (cap : Cap e (deg e v)) :
    e.card - deg e v ^ 2 ≤ (restrict e (s.erase v \ adjacent e v)).card := by
  let N := adjacent e v
  let g := restrict e (s.erase v \ N)
  have hsub : e ⊆ g ∪ N.biUnion (star e) := by
    intro p hp
    obtain ⟨_,ha,hb⟩ := h p hp
    by_cases h₁ : p.1 ∈ N
    · exact mem_union_right _ (mem_biUnion.mpr ⟨p.1,h₁,mem_filter.mpr ⟨hp,Or.inl rfl⟩⟩)
    by_cases h₂ : p.2 ∈ N
    · exact mem_union_right _ (mem_biUnion.mpr ⟨p.2,h₂,mem_filter.mpr ⟨hp,Or.inr rfl⟩⟩)
    have ne₁ : p.1 ≠ v := by
      rintro rfl
      exact h₂ (mem_adj.mpr (Or.inl hp))
    have ne₂ : p.2 ≠ v := by
      rintro rfl
      exact h₁ (mem_adj.mpr (Or.inr hp))
    exact mem_union_left _ (mem_filter.mpr ⟨hp,mem_sdiff.mpr ⟨mem_erase.mpr ⟨ne₁,ha⟩,h₁⟩,
      mem_sdiff.mpr ⟨mem_erase.mpr ⟨ne₂,hb⟩,h₂⟩⟩)
  have hb : (N.biUnion (star e)).card ≤ deg e v ^ 2 := by
    calc
      _ ≤ ∑ x ∈ N, (star e x).card := card_biUnion_le
      _ ≤ ∑ _x ∈ N, deg e v := sum_le_sum fun x _ ↦ cap x
      _ = _ := by simp [N,h.adj_card,pow_two]
  exact Nat.sub_le_iff_le_add.mpr ((card_le_card hsub).trans
    ((card_union_le _ _).trans (Nat.add_le_add_left hb _)))

end ProbeLimits.Rank.Bound
