module

public import WalshSigns.Scan.Grid
public import WalshSigns.Scan.Rough.Maps
public import WalshSigns.Scan.Rough.Rows
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The only access to the auxiliary matrix is a batch of q subset requests. One
answer is a vector over all rows. The same table supplies all the greedy scores,
the signed row update, and the increment in the variance account. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

abbrev Query (R ι : Type) := Finset ι → R → ℝ
abbrev Batch (q : ℕ) (ι : Type) := Fin q → Finset ι

variable {q : ℕ} {R ι : Type}

def direct (c : R → ι → ℝ) : Query R ι := fun I r => ∑ i ∈ I, c r i

def fetch (query : Query R ι) (b : Batch q ι) : Vector (R → ℝ) q :=
  Vector.ofFn fun k => query (b k)

def answers (query : Query R ι) (b : Batch q ι) (r : R) (k : Fin q) : ℝ :=
  (fetch query b)[k] r

theorem answers_apply (query : Query R ι) (b : Batch q ι) (r : R) (k : Fin q) :
    answers query b r k = query (b k) r := by
  simp [answers, fetch]

variable [Fintype ι] (g : ι → Fin q) (y : ι → ℝ)

def request : Batch q ι :=
  fun k => Finset.univ.filter fun i => Grid.live (y i) ∧ k = g i

private theorem distribute (x : ι → ℝ) (u : Fin q → ℝ) :
    (∑ k, (∑ i ∈ request g y k, x i) * u k) =
      ∑ i, if Grid.live (y i) then x i * u (g i) else 0 := by
  simp only [request, Finset.sum_mul, Finset.sum_filter]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  by_cases hl : Grid.live (y i) <;> simp [hl]

theorem jump_eq (c : R → ι → ℝ) (r : R) (δ : Fin q → ℝ) :
    (∑ i, c r i * y i) + jump (answers (direct c) (request g y) r) δ =
      ∑ i, c r i * Grid.move q (y i) (δ (g i)) := by
  have he (x b : ℝ) : x / q * b = x * (b / q) := by ring
  simp only [jump, answers_apply, direct, he]
  rw [distribute g y (c r) (fun k => δ k / q), ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  by_cases hl : Grid.live (y i) <;> simp [Grid.move, hl, mul_add]

/-- Dropping the two live indicators is safe after taking absolute values. -/
theorem variance_le (c : R → ι → ℝ) (r : R) :
    variance (answers (direct c) (request g y) r) ≤ mass g (c r) / (q : ℝ) ^ 2 := by
  simp only [variance, answers_apply, direct, div_pow, ← Finset.sum_div]
  refine div_le_div_of_nonneg_right ?_ (sq_nonneg _)
  simp only [sq]
  rw [distribute g y (c r) (fun k => ∑ i ∈ request g y k, c r i)]
  apply Finset.sum_le_sum
  intro i _
  by_cases hi : Grid.live (y i)
  · rw [ite_eq_left hi, Finset.mul_sum]
    simp only [request, Finset.sum_filter]
    apply Finset.sum_le_sum
    intro j _
    by_cases hk : g i = g j
    · rw [ite_eq_left hk]
      split
      · simpa only [abs_mul] using le_abs_self (c r i * c r j)
      · positivity
    · simp [hk]
  · rw [ite_eq_right hi]
    exact Finset.sum_nonneg fun j _ => by split <;> positivity

end WalshSigns.Scan.Rough
