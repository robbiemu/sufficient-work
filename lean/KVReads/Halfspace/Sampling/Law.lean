module

public import KVReads.SharedMarks.FiniteView
public import Mathlib.Algebra.Order.BigOperators.Expect
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Positivity

/-! Uniform finite counting. Product factorizations below are over whole
tapes, including entries the executable can leave unused. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

open scoped BigOperators

variable {α β ι : Type}

/-- A uniform probability on a finite tape, by literal counting. -/
noncomputable def chance (P : α → Prop) : ℝ :=
  (Nat.card {x // P x} : ℝ) / Nat.card α

theorem chance_eq_expect [Fintype α] (P : α → Prop) [DecidablePred P] :
    chance P = 𝔼 x, if P x then (1:ℝ) else 0 := by
  rw [chance, Fintype.expect_eq_sum_div_card, Finset.sum_boole,
    Nat.card_eq_fintype_card, Nat.card_eq_fintype_card, Fintype.card_subtype]

theorem chance_nonneg (P : α → Prop) : 0 ≤ chance P := by unfold chance; positivity

theorem chance_mono [Finite α] {P Q : α → Prop} (h : ∀ x, P x → Q x) :
    chance P ≤ chance Q := by
  let e : {x // P x} → {x // Q x} := fun x => ⟨x.1, h _ x.2⟩
  have hi : Function.Injective e := fun _ _ he => Subtype.ext (congrArg (fun t : {x // Q x} => t.val) he)
  exact div_le_div_of_nonneg_right (Nat.cast_le.mpr (Nat.card_le_card_of_injective e hi))
    (Nat.cast_nonneg _)

theorem chance_congr {P Q : α → Prop} (h : ∀ x, P x ↔ Q x) : chance P = chance Q :=
  congrArg chance (funext fun x => propext (h x))

theorem chance_equiv (e : α ≃ β) (P : α → Prop) :
    chance P = chance (fun y => P (e.symm y)) := by
  have he : {x // P x} ≃ {y // P (e.symm y)} := e.subtypeEquiv fun x => by simp
  rw [chance, chance, Nat.card_congr he, Nat.card_congr e]

theorem chance_true [Finite α] [Nonempty α] : chance (fun _ : α => True) = 1 := by
  let := Fintype.ofFinite α
  rw [chance_eq_expect]
  simp

theorem chance_false : chance (fun _ : α => False) = 0 := by
  simp [chance]

theorem chance_not [Finite α] [Nonempty α] (P : α → Prop) :
    chance (fun x => ¬ P x) = 1 - chance P := by
  classical
  let := Fintype.ofFinite α
  have h (x : α) : (if ¬ P x then (1:ℝ) else 0) = 1 - (if P x then 1 else 0) := by
    by_cases hp : P x <;> simp [hp]
  rw [chance_eq_expect, chance_eq_expect P]
  simp_rw [h, Finset.expect_sub_distrib, Fintype.expect_one]

theorem chance_rect [Fintype ι] (P : ι → α → Prop) :
    chance (fun f : ι → α => ∀ i, P i (f i)) = ∏ i, chance (P i) := by
  simp only [chance, SharedMarks.rectangle_card P, Nat.card_fun,
    Nat.card_eq_fintype_card (α := ι), Finset.prod_div_distrib, Finset.prod_const,
    Finset.card_univ, Nat.cast_prod, Nat.cast_pow]

theorem chance_all [Fintype ι] (P : α → Prop) :
    chance (fun f : ι → α => ∀ i, P (f i)) = chance P ^ Fintype.card ι := by
  simpa only [Finset.prod_const, Finset.card_univ] using
    chance_rect (ι := ι) fun _ => P

theorem chance_prod [Fintype α] [Fintype β] (P : α × β → Prop) :
    chance P = 𝔼 x, chance (fun y => P (x, y)) := by
  classical
  rw [chance_eq_expect, ← Finset.univ_product_univ, Finset.expect_product]
  simp_rw [chance_eq_expect]

/-- Finite union bound without any disjointness assumption. -/
theorem chance_union_le [Fintype α] [Fintype ι] (P : α → Prop) (E : ι → α → Prop)
    (h : ∀ x, P x → ∃ i, E i x) {q : ℝ} (hE : ∀ i, chance (E i) ≤ q) :
    chance P ≤ Fintype.card ι * q := by
  classical
  rw [chance_eq_expect]
  calc
    _ ≤ 𝔼 x, ∑ i, if E i x then (1:ℝ) else 0 := by
      refine Finset.expect_le_expect fun x _ => ?_
      by_cases hp : P x
      · obtain ⟨i, hi⟩ := h x hp
        rw [ite_eq_left hp]
        exact (le_of_eq (ite_eq_left hi).symm).trans (Finset.single_le_sum
          (f := fun j => if E j x then (1:ℝ) else 0)
          (fun j _ => by split <;> simp) (Finset.mem_univ i))
      · rw [ite_eq_right hp]
        exact Finset.sum_nonneg fun j _ => by split <;> simp
    _ ≤ _ := by
      rw [Finset.expect_sum_comm]
      calc
        _ ≤ ∑ _i : ι, q := Finset.sum_le_sum fun i _ => by
          rw [← chance_eq_expect]
          exact hE i
        _ = _ := by simp

/-- Equal mass for each disjoint outcome determines the total probability. -/
theorem chance_partition [Fintype α] [Fintype ι] (P : α → Prop) (E : ι → α → Prop)
    (h : ∀ x, P x ↔ ∃ i, E i x)
    (hd : ∀ x i j, E i x → E j x → i = j) {q : ℝ} (hE : ∀ i, chance (E i) = q) :
    chance P = Fintype.card ι * q := by
  classical
  have hh (x : α) : (if P x then (1:ℝ) else 0) = ∑ i, if E i x then 1 else 0 := by
    by_cases hp : P x
    · obtain ⟨i, hi⟩ := (h x).mp hp
      rw [ite_eq_left hp, Finset.sum_eq_single_of_mem i (Finset.mem_univ _), ite_eq_left hi]
      intro j _ hj
      exact ite_eq_right fun he => hj (hd x j i he hi)
    · rw [ite_eq_right hp]
      exact (Finset.sum_eq_zero fun i _ => ite_eq_right fun he => hp ((h x).mpr ⟨i, he⟩)).symm
  rw [chance_eq_expect]
  simp_rw [hh, Finset.expect_sum_comm, ← chance_eq_expect, hE]
  simp

end KVReads.Halfspace.Sampling
