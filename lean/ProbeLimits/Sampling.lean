module

public import Mathlib.Data.Finset.Powerset
public import Mathlib.Data.Finset.Prod
public import Mathlib.Data.Fintype.Card
public import Mathlib.Data.Nat.Choose.Basic
public import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

/-! Uniform probes without replacement and the clean-sample upper rule. -/

@[expose] public section

namespace ProbeLimits

open Finset

/-- Probability that a uniform set of `marks` misses a fixed set of `probes` distinct IDs. -/
def miss (size probes marks : ℕ) : ℚ :=
  ((size - probes).choose marks : ℚ) / size.choose marks

theorem miss_nonneg (size probes marks : ℕ) : 0 ≤ miss size probes marks :=
  div_nonneg (Nat.cast_nonneg _) (Nat.cast_nonneg _)

/-- Any split may instead fix the marks and sample the probes. -/
theorem miss_swap {n s r : ℕ} (hs : s ≤ n) (hr : r ≤ n) : miss n s r = miss n r s := by
  have h₁ := Nat.choose_mul (n := n) (k := s + r) (s := s) (by omega)
  have h₂ := Nat.choose_mul (n := n) (k := s + r) (s := r) (by omega)
  rw [Nat.choose_symm_add (a := s) (b := r)] at h₁
  have h : (n - s).choose r * n.choose s = (n - r).choose s * n.choose r := by
    simp only [Nat.add_sub_cancel_left, Nat.add_sub_cancel_right] at h₁ h₂
    simpa only [Nat.mul_comm] using h₁.symm.trans h₂
  unfold miss
  apply (div_eq_div_iff (by exact_mod_cast (Nat.choose_pos hr).ne')
    (by exact_mod_cast (Nat.choose_pos hs).ne')).mpr
  exact_mod_cast h

def samples (n count : ℕ) : Finset (Finset (Fin n)) :=
  (univ : Finset (Fin n)).powersetCard count

theorem samples_card (n count : ℕ) : (samples n count).card = n.choose count := by
  simp [samples, card_powersetCard]

/-- Exactly the subsets of the complement miss a fixed set. This also covers exhausted strata. -/
theorem avoiding_card {n : ℕ} (fixed : Finset (Fin n)) (count : ℕ) :
    ((samples n count).filter (Disjoint fixed)).card = (n - fixed.card).choose count := by
  have heq : (samples n count).filter (Disjoint fixed) = fixedᶜ.powersetCard count := by
    ext chosen
    simp [samples, Finset.subset_compl_iff_disjoint_left, and_comm]
  rw [heq, card_powersetCard, card_compl, Fintype.card_fin]

theorem sample_miss {n s : ℕ} (marks : Finset (Fin n)) (hs : s ≤ n) :
    (((samples n s).filter (Disjoint marks)).card : ℚ) / (samples n s).card =
      miss n s marks.card := by
  rw [avoiding_card, samples_card, miss_swap hs (by simpa using marks.card_le_univ)]
  rfl

/-- Numerator for the union of two miss events on the Cartesian product of sample spaces. -/
private theorem product_union_count {α β : Type*} (a : Finset α) (b : Finset β)
    (p : α → Prop) (q : β → Prop) [DecidablePred p] [DecidablePred q] :
    ((a ×ˢ b).filter (fun z ↦ p z.1 ∨ q z.2)).card + (a.filter p).card * (b.filter q).card =
      (a.filter p).card * b.card + a.card * (b.filter q).card := by
  classical
  let L := (a ×ˢ b).filter (fun z ↦ p z.1)
  let R := (a ×ˢ b).filter (fun z ↦ q z.2)
  have hu : L ∪ R = (a ×ˢ b).filter (fun z ↦ p z.1 ∨ q z.2) := by
    ext z
    simp [L, R]
    tauto
  have hi : L ∩ R = (a ×ˢ b).filter (fun z ↦ p z.1 ∧ q z.2) := by
    ext z
    simp [L, R]
    tauto
  have h := card_union_add_card_inter L R
  rw [hu, hi] at h
  simpa only [L, R, filter_product_left, filter_product_right, filter_product, card_product] using h

/-- For two independently uniform samples, the exact probability of missing at least one side. -/
theorem sample_miss_union {k n s t : ℕ} (I : Finset (Fin k)) (O : Finset (Fin n))
    (hs : s ≤ k) (ht : t ≤ n) :
    (((samples k s ×ˢ samples n t).filter
      (fun z ↦ Disjoint I z.1 ∨ Disjoint O z.2)).card : ℚ) /
        (samples k s ×ˢ samples n t).card =
      miss k s I.card + miss n t O.card - miss k s I.card * miss n t O.card := by
  rw [← sample_miss I hs, ← sample_miss O ht, card_product, Nat.cast_mul]
  have hI : (0 : ℚ) < (samples k s).card := by rw [samples_card]; exact_mod_cast Nat.choose_pos hs
  have hO : (0 : ℚ) < (samples n t).card := by rw [samples_card]; exact_mod_cast Nat.choose_pos ht
  have h := product_union_count (samples k s) (samples n t) (Disjoint I) (Disjoint O)
  have hQ : (((samples k s ×ˢ samples n t).filter
      (fun z ↦ Disjoint I z.1 ∨ Disjoint O z.2)).card : ℚ) +
      ((samples k s).filter (Disjoint I)).card * ((samples n t).filter (Disjoint O)).card =
      ((samples k s).filter (Disjoint I)).card * (samples n t).card +
      (samples k s).card * ((samples n t).filter (Disjoint O)).card := by exact_mod_cast h
  field_simp [hI.ne', hO.ne']
  linarith only [hQ]

def cleanRisk {k n : ℕ} (s t : ℕ) (crosses : Fin k → Fin n → Prop) [DecidableRel crosses] : ℚ :=
  (((samples k s ×ˢ samples n t).filter
    (fun z ↦ ∀ i ∈ z.1, ∀ o ∈ z.2, ¬ crosses i o)).card : ℚ) /
    (samples k s ×ˢ samples n t).card

theorem perfect_accepts {k n s t : ℕ} (crosses : Fin k → Fin n → Prop) [DecidableRel crosses]
    (perfect : ∀ i o, ¬crosses i o) (hs : s ≤ k) (ht : t ≤ n) : cleanRisk s t crosses = 1 := by
  unfold cleanRisk
  rw [filter_eq_self.mpr (fun z _ i _ o _ ↦ perfect i o), div_self]
  rw [card_product, samples_card, samples_card]
  exact_mod_cast (Nat.mul_pos (Nat.choose_pos hs) (Nat.choose_pos ht)).ne'

/-- A clean sample cannot contain both ends of any displaced-insider / winning-outsider pair. -/
theorem clean_sample_risk {k n s t : ℕ} (I : Finset (Fin k)) (O : Finset (Fin n))
    (crosses : Fin k → Fin n → Prop) [DecidableRel crosses]
    (edges : ∀ i ∈ I, ∀ o ∈ O, crosses i o) (hs : s ≤ k) (ht : t ≤ n) :
    cleanRisk s t crosses ≤
      miss k s I.card + miss n t O.card - miss k s I.card * miss n t O.card := by
  classical
  unfold cleanRisk
  rw [← sample_miss_union I O hs ht]
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
  apply Nat.cast_le.mpr
  apply card_le_card
  intro z hz
  obtain ⟨hm, clean⟩ := mem_filter.mp hz
  refine mem_filter.mpr ⟨hm, ?_⟩
  by_contra! h
  obtain ⟨i, hi, hprobeI⟩ := not_disjoint_iff.mp h.1
  obtain ⟨o, ho, hprobeO⟩ := not_disjoint_iff.mp h.2
  exact clean i hprobeI o hprobeO (edges i hi o ho)

end ProbeLimits
