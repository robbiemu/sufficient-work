module

public import WalshSigns.Research.Level
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The dyadic direction, conditional on the row discrepancy guarantee of the rough
signing subroutine. A single comparison across all rows orients each level. -/

@[expose] public section
noncomputable section

namespace WalshSigns.CappedEnergy

/-- Sibling pairs are adjacent in the first bit. -/
def Slots : ℕ → Type
  | 0 => Unit
  | n + 1 => Bool × Slots n

instance slotsFintype : (n : ℕ) → Fintype (Slots n)
  | 0 => inferInstanceAs (Fintype Unit)
  | n + 1 =>
    letI := slotsFintype n
    inferInstanceAs (Fintype (Bool × Slots n))

variable {R ι : Type}

/-- A common sign vector for the rows of a coefficient matrix at height `n`. -/
abbrev Signer (R : Type) := (n : ℕ) → (R → Slots n → ℝ) → Slots n → ℝ

/-- Only rows with these two bounds are passed to the rough signer. -/
def Rough (choose : Signer R) (p : Cap) (δ : ℝ) (levels : ℕ) : Prop :=
  ∀ n, n < levels → ∀ c : R → Slots n → ℝ,
    (∀ r, (∑ j, |c r j|) ≤ 2 ∧ energy (c r) ≤ p.η) →
    (∀ j, IsSign (choose n c j)) ∧ (∀ r, |∑ j, c r j * choose n c j| ≤ δ)

def combine (x : R → Bool × ι → ℝ) (t : ι → ℝ) (r : R) : ι → ℝ := merge (x r) t

def weighted [Fintype R] [Fintype ι] (w : R → ℝ) (x : R → ι → ℝ) : ℝ :=
  ∑ r, w r * energy (x r)

section Orient

variable [Fintype R] [Fintype ι] (w : R → ℝ) (x : R → Bool × ι → ℝ) (t : ι → ℝ)

def orient : ι → ℝ :=
  if weighted w (combine x t) ≤ weighted w (combine x (-t)) then t else -t

theorem weighted_pair (ht : ∀ j, IsSign (t j)) :
    weighted w (combine x t) + weighted w (combine x (-t)) = 2 * weighted w x := by
  unfold weighted combine
  rw [← Finset.sum_add_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro r _
  rw [← mul_add, merge_energy (x r) t ht]
  ring

theorem orient_spec (ht : ∀ j, IsSign (t j)) {c : R → ι → ℝ} {δ : ℝ}
    (hc : ∀ r, |∑ j, c r j * t j| ≤ δ) :
    (∀ j, IsSign (orient w x t j)) ∧ (∀ r, |∑ j, c r j * orient w x t j| ≤ δ) ∧
    weighted w (combine x (orient w x t)) ≤ weighted w x := by
  have he := weighted_pair w x t ht
  unfold orient
  split
  · exact ⟨ht, hc, by linarith⟩
  · refine ⟨fun j => (ht j).neg, ?_, by linarith⟩
    intro r
    simpa only [Pi.neg_apply, mul_neg, Finset.sum_neg_distrib, abs_neg] using hc r

end Orient

/-- Reserve the possible increase in both charges for all remaining merges. -/
def Ready (p : Cap) (D δ : ℝ) (n : ℕ) (x : R → Slots n → ℝ) : Prop :=
  ∀ r, p.charge (x r) + n * δ ≤ 2 ∧ 1 + budget (x r) + n * (4 / p.η) ≤ D

variable [Fintype R] (p : Cap) (w : R → ℝ) (choose : Signer R)
  {D δ : ℝ} {n levels : ℕ}

def step (n : ℕ) (x : R → Slots (n + 1) → ℝ) : Slots n → ℝ :=
  orient w x (choose n (fun r => p.column (x r)))

theorem step_spec (hη : p.η ≤ 1 / 4) (hD : D ^ 2 ≤ p.limit) (hδ : 0 ≤ δ)
    (good : Rough choose p δ levels) (hn : n < levels)
    (x : R → Slots (n + 1) → ℝ) (hx : Ready p D δ (n + 1) x) :
    (∀ j, IsSign (step p w choose n x j)) ∧
    Ready p D δ n (combine x (step p w choose n x)) ∧
    weighted w (combine x (step p w choose n x)) ≤ weighted w x := by
  have hunit : (1 + (D - 1)) ^ 2 ≤ p.limit := by simpa using hD
  have hn' : 0 ≤ (n : ℝ) := Nat.cast_nonneg _
  have hcost : 0 ≤ 4 / p.η := div_nonneg (by linarith) p.pos.le
  have hc (r : R) : p.charge (x r) ≤ 2 := by
    have h := (hx r).1
    push_cast at h
    linarith [mul_nonneg hn' hδ]
  have hb (r : R) : budget (x r) + 4 / p.η ≤ D - 1 := by
    have h := (hx r).2
    push_cast at h
    linarith [mul_nonneg hn' hcost]
  have harg (r : R) : ∀ i, x r i ^ 2 ≤ p.limit :=
    p.range_of_budget (by linarith [hb r] : budget (x r) ≤ D - 1) hunit
  have hr (r : R) := p.inRange_of_budget (x r) hη (harg r) (hc r) (hb r) hunit
  let c := fun r => p.column (x r)
  obtain ⟨ht, hdot⟩ := good n hn c (fun r => p.column_bounds (x r) (hr r) (hc r))
  obtain ⟨hs, hdisc, henergy⟩ := orient_spec w x (choose n c) ht (c := c) hdot
  refine ⟨hs, ?_, henergy⟩
  intro r
  have h := hx r
  push_cast at h
  constructor
  · have hnext := p.merge_charge (x r) (step p w choose n x) (hr r) hs (δ := δ) (hdisc r)
    refine le_trans (add_le_add hnext le_rfl) ?_
    have h₀ := h.1
    rw [add_mul, one_mul, add_comm ((n : ℝ) * δ), ← add_assoc] at h₀
    exact h₀
  · have hnext := p.merge_budget (x r) (step p w choose n x) hη hs (harg r) (hc r)
    refine le_trans (add_le_add (add_le_add le_rfl hnext) le_rfl) ?_
    have h₀ := h.2
    rw [add_mul, one_mul, add_comm ((n : ℝ) * (4 / p.η)), ← add_assoc,
      add_assoc 1] at h₀
    exact h₀

end WalshSigns.CappedEnergy
