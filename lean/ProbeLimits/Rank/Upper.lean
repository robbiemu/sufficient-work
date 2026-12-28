module

public import ProbeLimits.Rank.Trim
public import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-! Draw two independent product-weighted seven-subsets. The saved graph recurrence
supplies its bound on orders with exactly 505 inversions. Edge deletion extends that
bound to every failing order. -/

@[expose] public section

namespace ProbeLimits.Rank

open Finset

attribute [local irreducible] inversions samples

abbrev Half := Fin 32

def leftRow : Half ↪ Row := Fin.castAddEmb 32

def rightRow : Half ↪ Row where
  toFun i := ⟨63 - i.val, by omega⟩
  inj' := by intro i j h; apply Fin.ext; have := congrArg Fin.val h; dsimp at this; omega

/-- In each half index zero is the outermost row. -/
def rowWeight (i : Half) : ℕ := 513 ^ (31 - i.val) * 500 ^ i.val

theorem row_exponents (i : Half) :
    distance (leftRow i) - 32 = 31 - i.val ∧ distance (rightRow i) - 32 = 31 - i.val := by
  have hi := i.isLt
  change max (63 - i.val) i.val - 32 = 31 - i.val ∧
    max (63 - (63 - i.val)) (63 - i.val) - 32 = 31 - i.val
  omega

abbrev Draw := Finset Half × Finset Half

def draws : Finset Draw := samples 32 7 ×ˢ samples 32 7

def positions (draw : Draw) : Finset Row := draw.1.map leftRow ∪ draw.2.map rightRow

theorem sample_card {draw : Draw} (h : draw ∈ draws) :
    (positions draw).card = 14 ∧ (positions draw)ᶜ.card = 50 := by
  simp only [draws, mem_product, samples] at h
  obtain ⟨h₁, h₂⟩ := h
  have hs₁ := (mem_powersetCard.mp h₁).2
  have hs₂ := (mem_powersetCard.mp h₂).2
  have hd : Disjoint (draw.1.map leftRow) (draw.2.map rightRow) := by
    apply disjoint_left.mpr
    intro i hl hr
    obtain ⟨l, _, rfl⟩ := mem_map.mp hl
    obtain ⟨r, _, heq⟩ := mem_map.mp hr
    have hv := congrArg Fin.val heq
    change 63 - r.val = l.val at hv
    omega
  have h14 : (positions draw).card = 14 := by
    rw [positions, card_union_of_disjoint hd, card_map, card_map, hs₁, hs₂]
  exact ⟨h14, by rw [card_compl, Fintype.card_fin, h14]⟩

def subsetWeight (s : Finset Half) : ℕ := ∏ i ∈ s, rowWeight i

def halfMass : ℕ := ∑ s ∈ samples 32 7, subsetWeight s

def drawWeight (d : Draw) : ℕ := subsetWeight d.1 * subsetWeight d.2

theorem halfMass_pos : 0 < halfMass := by
  apply sum_pos
  · intro s _
    apply prod_pos
    intro i _
    unfold rowWeight
    positivity
  · rw [← card_pos, samples_card]
    exact Nat.choose_pos (by decide)

private theorem product_mass {α : Type*} (s : Finset α) (w : α → ℕ) :
    ∑ z ∈ s ×ˢ s, w z.1 * w z.2 = (∑ a ∈ s, w a) ^ 2 := by
  rw [sum_product, pow_two, sum_mul_sum]

attribute [local irreducible] draws halfMass rowWeight subsetWeight drawWeight

theorem draw_mass : ∑ d ∈ draws, drawWeight d = halfMass ^ 2 := by
  simp only [draws, halfMass, drawWeight]
  exact product_mass (samples 32 7) subsetWeight

def independent (edges : Finset (Row × Row)) (sample : Finset Row) : Prop :=
  Disjoint (sample ×ˢ sample) edges

instance (edges : Finset (Row × Row)) (sample : Finset Row) : Decidable (independent edges sample) :=
  inferInstanceAs (Decidable (Disjoint (sample ×ˢ sample) edges))

/-- All pair comparisons, including the comparisons across halves, agree exactly
when the induced sample contains no inversion. -/
theorem independent_iff_agree (rank : Equiv.Perm Row) (sample : Finset Row) :
    independent (inversions rank) sample ↔
      ∀ i ∈ sample, ∀ j ∈ sample, i < j → rank i < rank j := by
  rw [independent, disjoint_left]
  constructor
  · intro h i hi j hj hij
    apply lt_of_le_of_ne _ (rank.injective.ne hij.ne)
    apply le_of_not_gt
    intro hji
    exact h (a := (i, j)) (mem_product.mpr ⟨hi, hj⟩) (by simp [inversions, hij, hji])
  · intro h ⟨i, j⟩ hp hedge
    obtain ⟨hi, hj⟩ := mem_product.mp hp
    simp only [inversions, mem_filter, mem_univ, true_and] at hedge
    exact (h i hi j hj hedge.1).asymm hedge.2

/-- Integer numerator for the Cartesian product of the two half-laws. -/
def passMass (edges : Finset (Row × Row)) : ℕ :=
  ∑ draw ∈ draws.filter (fun d ↦ independent edges (positions d)), drawWeight draw

def rankRisk (edges : Finset (Row × Row)) : ℚ := (passMass edges : ℚ) / (halfMass ^ 2 : ℕ)

attribute [local irreducible] passMass

theorem perfect_rank_risk : rankRisk (inversions (Equiv.refl Row)) = 1 := by
  have hnone : inversions (Equiv.refl Row) = ∅ := by
    ext ⟨i, j⟩
    simpa [inversions] using (fun h : i < j ↦ h.le)
  have hpass : passMass ∅ = halfMass ^ 2 := by simpa [passMass, independent] using draw_mass
  rw [hnone, rankRisk, hpass, div_self]
  exact_mod_cast (pow_pos halfMass_pos 2).ne'

theorem rankRisk_antitone {small large : Finset (Row × Row)} (subset : small ⊆ large) :
    rankRisk large ≤ rankRisk small := by
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
  apply Nat.cast_le.mpr
  unfold passMass
  apply sum_le_sum_of_subset_of_nonneg _ (fun _ _ _ ↦ Nat.zero_le _)
  intro d hd
  obtain ⟨hd, hs⟩ := mem_filter.mp hd
  exact mem_filter.mpr ⟨hd, Disjoint.mono_right subset hs⟩

/-- The graph estimate and its numerical ceiling. `Bound.upperCertificate`
constructs both fields by replaying the recurrences in Lean. -/
structure UpperCertificate (root : ℚ) : Prop where
  covers : ∀ rank : Equiv.Perm Row, (inversions rank).card = 505 → rankRisk (inversions rank) ≤ root
  ceiling : root ≤ 496927925 / 10000000000

theorem fourteen_upper {root : ℚ} (certificate : UpperCertificate root) (rank : Equiv.Perm Row)
    (bad : kendall rank < 1 / 2) : rankRisk (inversions rank) ≤ 496927925 / 10000000000 := by
  obtain ⟨smaller, hcount, hsub⟩ := trim_to_count rank 505 ((kendall_lt_half _).mp bad)
  exact (rankRisk_antitone hsub).trans ((certificate.covers smaller hcount).trans certificate.ceiling)

end ProbeLimits.Rank
