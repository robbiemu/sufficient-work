module

public import ProbeLimits.Rank.Bound.Local
public import ProbeLimits.Rank.Bound.Root
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Keep the original order on the miss branch. At each pivot use the better of the
local graph estimate and the unconditional position estimate. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

variable {light : ℕ → ℕ} {avoid : ℕ → ℕ → ℕ} {hit M F : Three} {R : Four}
  {σ : Equiv.Perm Row} {m D i j : ℕ} {a b : Pool}

private def Good (σ : Equiv.Perm Row) (R : Four) (m : ℕ) : Prop :=
  ∀ {a b : Pool} {i j D : ℕ}, Sides a b → i+a.card = 32 → j+b.card = 32 → i+j ≤ 16 →
    D ≤ 63 → m+(i+j)*D ≤ 505 → Cap (restrict (inversions σ) (a ∪ b)) D →
    (restrict (inversions σ) (a ∪ b)).card = m →
    mass (inversions σ) a b 7 7 ≤ rate (R i j m D) * volume left right 7 7

set_option maxRecDepth 4096 in
theorem ordered (σ : Equiv.Perm Row) : On (inversions σ) univ := by
  intro p hp
  rw [inversions, mem_filter] at hp
  exact ⟨hp.2.1,mem_univ _,mem_univ _⟩

attribute [local irreducible] inversions

private theorem marked_left (prob : Odds light avoid hit) (mc : MarkBound M)
    (tbl : LocalCheck light avoid F) (rt : GlobalCheck hit M F R)
    (five : (inversions σ).card = 505) (ind : ∀ u < m, Good σ R u)
    (pools : Sides a b) (ia : i+a.card = 32) (jb : j+b.card = 32) (small : i+j ≤ 16)
    (dc : D ≤ 63) (spent : m+(i+j)*D ≤ 505) (cap : Cap (restrict (inversions σ) (a ∪ b)) D)
    (hm : (restrict (inversions σ) (a ∪ b)).card = m)
    (v : Row) (hv : v ∈ a)
    (top : Cap (restrict (inversions σ) (a ∪ b)) (deg (restrict (inversions σ) (a ∪ b)) v))
    (hd : 0 < deg (restrict (inversions σ) (a ∪ b)) v)
    (dm : deg (restrict (inversions σ) (a ∪ b)) v ≤ m)
    (room : deg (restrict (inversions σ) (a ∪ b)) v < (a ∪ b).card)
    (dens : 2*m ≤ (a ∪ b).card * deg (restrict (inversions σ) (a ∪ b)) v) :
    mass (inversions σ) a b 7 7 ≤ rate (R i j m D) * volume left right 7 7 := by
  let e := restrict (inversions σ) (a ∪ b)
  let d := deg e v
  have onE : On e (a ∪ b) := (ordered σ).induced _
  have n : (a ∪ b).card = 64-i-j := by rw [card_union_of_disjoint pools.disjoint]; omega
  rw [n] at dens room
  have bound : m ≤ 505 := hm ▸ five ▸ card_le_card (restrict_subset (inversions σ) (a ∪ b))
  have missAll := mc σ a b i j five pools ia jb small
  rw [hm] at missAll
  have hd' : m + (i+j)*d ≤ 505 :=
    le_trans (Nat.add_le_add_left (Nat.mul_le_mul_left _ (cap v)) _) spent
  have mono := mul_le_mul_of_nonneg_right (rt.mono i j m d D small spent (cap v) dc dens)
    (vol_nn left right 7 7)
  apply le_trans _ mono
  rw [← mass_restrict (s := a ∪ b) subset_union_left subset_union_right]
  rcases rt.step i j m d small hd' hd dm (by unfold d e; omega) dens with localOK|⟨limit,addOK⟩
  · have localRisk := graph_bound prob tbl bound (s := 7) (k := 7) (l := 7) (by decide)
      ((cap v).trans dc) le_rfl le_rfl pools.inside pools.symm.inside pools.disjoint onE top hm.ge
    apply (localRisk.trans (mul_le_mul_of_nonneg_left missAll (rate_nonneg _))).trans
    rw [mul_left_comm,← mul_assoc]
    exact mul_le_mul_of_nonneg_right localOK (vol_nn ..)
  · let N := adjacent e v
    have hc := onE.delete_card v
    have hu : a.erase v ∪ b ⊆ a ∪ b := union_subset_union (erase_subset ..) (Subset.refl _)
    have red : restrict e (a.erase v ∪ b) = restrict (inversions σ) (a.erase v ∪ b) :=
      restrict_nested hu
    rw [erase_pivot hv pools.disjoint,red] at hc
    have hcm : e.card = m := hm
    rw [hcm] at hc
    have next : m - d + (i + 1 + j) * d ≤ 505 := by
      rw [show i+1+j = i+j+1 by omega, Nat.succ_mul]
      have hd₁ : d ≤ m := dm
      omega
    have skipBranch := ind (m-d) (Nat.sub_lt (by omega) hd)
      (i := i+1) (j := j) (D := d) (pools.erase v)
      (by rw [card_erase_of_mem hv]; omega) jb (by omega) ((cap v).trans dc) next
      (top.sub (red ▸ restrict_subset _ _)) hc
    have skipBranch' : mass e (a.erase v) b 7 7 ≤ rate (R (i+1) j (m-d) d) * volume left right 7 7 := by
      rw [mass_restrict ((erase_subset _ _).trans subset_union_left) subset_union_right]
      exact skipBranch
    have ns := onE.adj_subset v
    rw [erase_pivot hv pools.disjoint] at ns
    have inc := prob.markedHit pools.inside pools.symm.inside pools.disjoint hv ns ia jb limit
    rw [onE.adj_card] at inc
    have take : wt v * mass e (a.erase v \ N) (b \ N) 6 7 ≤
        (rate (M i j m) * rate (hit i j d)) * volume left right 7 7 := by
      apply (mul_le_mul_of_nonneg_left (mass_le_volume ..) (wt_nn _)).trans
      apply (inc.trans (mul_le_mul_of_nonneg_left missAll (rate_nonneg _))).trans
      rw [mul_left_comm,← mul_assoc]
    apply (mass_split e hv b 6 7).trans
    apply (add_le_add skipBranch' take).trans
    rw [← add_mul]
    exact mul_le_mul_of_nonneg_right addOK (vol_nn ..)

private theorem position (prob : Odds light avoid hit) (mc : MarkBound M)
    (tbl : LocalCheck light avoid F) (rt : GlobalCheck hit M F R)
    (five : (inversions σ).card = 505) (m : ℕ) : Good σ R m := by
  induction m using Nat.strong_induction_on with
  | ind m ih =>
    intro a b i j D pools ia jb small dc spent cap hm
    by_cases hz : m = 0
    · rw [hz] at hm spent ⊢
      rw [zero_add] at spent
      have miss := mc σ a b i j five pools ia jb small
      rw [hm] at miss
      exact (mass_le_volume ..).trans <| miss.trans <|
        mul_le_mul_of_nonneg_right (rt.initial i j D small dc spent) (vol_nn ..)
    obtain ⟨v,hv,top,hd,dm,room,dens⟩ :=
      ((ordered σ).induced (a ∪ b)).pivot (by omega)
    rw [hm] at dm dens
    rcases mem_union.mp hv with hv|hv
    · exact marked_left prob mc tbl rt five ih pools ia jb small dc spent cap hm v hv top hd dm room dens
    · rw [mass_symm, rt.symm i j]
      rw [union_comm] at cap hm top hd dm room dens
      exact marked_left prob mc tbl rt five ih pools.symm jb ia (by omega) dc
        (by rw [add_comm j]; exact spent) cap hm
        v hv top hd dm room dens

/-- Applying the two certified recurrences to the unconditioned sampler. -/
theorem from_tables (prob : Odds light avoid hit) (mc : MarkBound M)
    (tbl : LocalCheck light avoid F) (rt : GlobalCheck hit M F R) :
    UpperCertificate (rate (R 0 0 505 63)) where
  covers σ five := by
    have root : restrict (inversions σ) (left ∪ right) = inversions σ := by
      rw [halves,restrict_id (ordered σ)]
    apply risk_of_mass
    apply position prob mc tbl rt five 505 (Or.inl ⟨Subset.refl _,Subset.refl _⟩) (by simp)
      (by simp) (by decide) le_rfl (by decide)
    · rw [root]
      exact (ordered σ).cap_rows
    · rw [root,five]
  ceiling := rt.root

end ProbeLimits.Rank.Bound
