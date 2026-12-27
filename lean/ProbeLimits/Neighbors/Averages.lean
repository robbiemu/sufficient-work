module

public import ProbeLimits.Sampling
public import ProbeLimits.SplitLaw
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Basic.Real.Basic
public import Mathlib.Logic.Equiv.Prod
import Mathlib.Tactic.Ring

/-! Finite averages for the independent draws in the moving-cutoff construction. -/

@[expose] public section

namespace ProbeLimits.Neighbors

open Finset

noncomputable section

variable {A B : Type*}

/-- Expectation over a uniform finite sample space. -/
def mean [Fintype A] (f : A → ℝ) : ℝ := (∑ a, f a) / Fintype.card A

theorem mean_congr [Fintype A] {f g : A → ℝ} (h : ∀ a, f a = g a) : mean f = mean g :=
  congrArg mean (funext h)

theorem mean_nonneg [Fintype A] {f : A → ℝ} (h : ∀ a, 0 ≤ f a) : 0 ≤ mean f :=
  div_nonneg (sum_nonneg fun a _ ↦ h a) (Nat.cast_nonneg _)

theorem mean_mono [Fintype A] {f g : A → ℝ} (h : ∀ a, f a ≤ g a) : mean f ≤ mean g :=
  div_le_div_of_nonneg_right (sum_le_sum fun a _ ↦ h a) (Nat.cast_nonneg _)

theorem mean_const [Fintype A] [Nonempty A] (c : ℝ) : mean (fun _ : A ↦ c) = c := by
  have h : (Fintype.card A : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  simp [mean, nsmul_eq_mul, mul_div_cancel_left₀ _ h]

theorem mean_add [Fintype A] (f g : A → ℝ) :
    mean (fun a ↦ f a + g a) = mean f + mean g := by
  simp [mean, sum_add_distrib, add_div]

theorem mean_mul [Fintype A] (c : ℝ) (f : A → ℝ) :
    mean (fun a ↦ c * f a) = c * mean f := by
  rw [mean, ← mul_sum, mean, mul_div_assoc]

theorem mean_sum [Fintype A] [Fintype B] (f : A → B → ℝ) :
    mean (fun a ↦ ∑ b, f a b) = ∑ b, mean (fun a ↦ f a b) := by
  simp only [mean, ← sum_div]
  rw [sum_comm]

theorem mean_equiv [Fintype A] [Fintype B] (e : A ≃ B) (f : A → ℝ) :
    mean f = mean (fun b ↦ f (e.symm b)) := by
  unfold mean
  rw [Fintype.card_congr e, ← e.symm.sum_comp f]

theorem mean_pair [Fintype A] [Fintype B] (f : A × B → ℝ) :
    mean f = mean (fun a ↦ mean (fun b ↦ f (a, b))) := by
  simp only [mean, Fintype.sum_prod_type, ← sum_div, Fintype.card_prod, Nat.cast_mul]
  ring

theorem mean_swap [Fintype A] [Fintype B] (f : A → B → ℝ) :
    mean (fun a ↦ mean (f a)) = mean (fun b ↦ mean (fun a ↦ f a b)) := by
  simp only [mean, ← sum_div]
  rw [sum_comm (f := f)]
  ring

/-- Indicator of an event in a finite run. -/
def ind (p : Prop) : ℝ := by classical exact if p then 1 else 0

theorem ind_nonneg (p : Prop) : 0 ≤ ind p := by classical simp [ind]; split <;> norm_num

theorem ind_and (p q : Prop) : ind (p ∧ q) = ind p * ind q := by
  classical
  by_cases hp : p <;> by_cases hq : q <;> simp [ind, hp, hq]

/-- The current marked IDs, before a separate ordering assigns their values. -/
abbrev Marks (n r : ℕ) := ↥(samples n r)

theorem marks_nonempty {n r : ℕ} (hr : r ≤ n) : Nonempty (Marks n r) := by
  have h : 0 < (samples n r).card := by rw [samples_card]; exact Nat.choose_pos hr
  obtain ⟨a, ha⟩ := card_pos.mp h
  exact ⟨⟨a, ha⟩⟩

/-- This average draws the marks after fixing a complete adaptive path. -/
theorem mean_avoid {n r : ℕ} (seen : Finset (Fin n)) :
    mean (fun a : Marks n r ↦ ind (Disjoint seen a.val)) = (miss n seen.card r : ℝ) := by
  classical
  unfold mean
  rw [univ_eq_attach, Finset.sum_attach (samples n r) (fun a ↦ ind (Disjoint seen a))]
  have step (a : Finset (Fin n)) : ind (Disjoint seen a) =
      if Disjoint seen a then (1 : ℝ) else 0 := by by_cases h : Disjoint seen a <;> simp [ind, h]
  simp_rw [step]
  rw [sum_boole (Disjoint seen), avoiding_card]
  simp [Fintype.card_coe, samples_card, miss]

/-- A finite private-coin distribution with arbitrary real weights. -/
structure Coins (Seed : Type*) [Fintype Seed] where
  weight : Seed → ℝ
  nonneg : ∀ a, 0 ≤ weight a
  normalized : ∑ a, weight a = 1

namespace Coins

variable {Seed : Type*} [Fintype Seed] (coins : Coins Seed)

def avg (f : Seed → ℝ) : ℝ := ∑ a, coins.weight a * f a

theorem avg_nonneg {f : Seed → ℝ} (h : ∀ a, 0 ≤ f a) : 0 ≤ coins.avg f :=
  sum_nonneg fun a _ ↦ mul_nonneg (coins.nonneg a) (h a)

theorem avg_mono {f g : Seed → ℝ} (h : ∀ a, f a ≤ g a) : coins.avg f ≤ coins.avg g :=
  sum_le_sum fun a _ ↦ mul_le_mul_of_nonneg_left (h a) (coins.nonneg a)

theorem avg_const (c : ℝ) : coins.avg (fun _ ↦ c) = c := by
  rw [avg, ← sum_mul, coins.normalized, one_mul]

theorem avg_mul (c : ℝ) (f : Seed → ℝ) : coins.avg (fun a ↦ c * f a) = c * coins.avg f := by
  unfold avg
  rw [mul_sum]
  apply sum_congr rfl
  intro a _
  ring

theorem avg_add (f g : Seed → ℝ) : coins.avg (fun a ↦ f a + g a) = coins.avg f + coins.avg g := by
  simp [avg, mul_add, sum_add_distrib]

theorem avg_sum [Fintype A] (f : Seed → A → ℝ) :
    coins.avg (fun a ↦ ∑ v, f a v) = ∑ v, coins.avg (fun a ↦ f a v) := by
  simp only [avg, mul_sum]
  rw [sum_comm]

end Coins

end

end ProbeLimits.Neighbors
