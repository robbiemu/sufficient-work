module

public import WalshSigns.Research.Pair
public import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Bounds for a row on one level. The first component of an index specifies the left
(`true`) or right (`false`) sibling. The same signs will be used in every row. -/

@[expose] public section
noncomputable section

namespace WalshSigns.CappedEnergy

variable {ι : Type} (x : Bool × ι → ℝ) (t : ι → ℝ)

def merge (j : ι) : ℝ := x (true, j) + t j * x (false, j)

def Cap.column (p : Cap) (x : Bool × ι → ℝ) (j : ι) : ℝ :=
  p.coeff (x (true, j)) (x (false, j))

variable [Fintype ι]

def energy (v : ι → ℝ) : ℝ := ∑ j, v j ^ 2

def budget (v : ι → ℝ) : ℝ := ∑ j, excess (v j)

def Cap.charge (p : Cap) (v : ι → ℝ) : ℝ := ∑ j, p.f (v j)

theorem sum_siblings (g : Bool × ι → ℝ) :
    ∑ i, g i = ∑ j, (g (true, j) + g (false, j)) := by
  rw [Fintype.sum_prod_type, Fintype.sum_bool, Finset.sum_add_distrib]

theorem merge_energy (ht : ∀ j, IsSign (t j)) :
    energy (merge x t) + energy (merge x (-t)) = 2 * energy x := by
  unfold energy
  rw [sum_siblings (fun i => x i ^ 2), ← Finset.sum_add_distrib, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => (ht j).pair_square _ _

theorem abs_le_budget (v : ι → ℝ) (j : ι) : |v j| ≤ 1 + budget v := by
  refine (abs_le_excess _).trans (add_le_add le_rfl ?_)
  exact Finset.single_le_sum (f := fun i => excess (v i))
    (fun i _ => excess_nonneg _) (Finset.mem_univ j)

namespace Cap

variable (p : Cap)

theorem range_of_budget {v : ι → ℝ} {b : ℝ} (hv : budget v ≤ b)
    (hb : (1 + b) ^ 2 ≤ p.limit) (j : ι) : v j ^ 2 ≤ p.limit := by
  have h : |v j| ≤ 1 + b := (abs_le_budget v j).trans (add_le_add le_rfl hv)
  rw [← sq_abs]
  exact (pow_le_pow_left₀ (abs_nonneg _) h 2).trans hb

theorem merge_budget (hη : p.η ≤ 1 / 4) (ht : ∀ j, IsSign (t j))
    (hx : ∀ i, x i ^ 2 ≤ p.limit) (hc : p.charge x ≤ 2) :
    budget (merge x t) ≤ budget x + 4 / p.η := by
  have h : budget (merge x t) ≤ budget x + 2 / p.η * p.charge x := by
    unfold budget charge
    rw [sum_siblings (fun i => excess (x i)), sum_siblings (fun i => p.f (x i)),
      Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_le_sum fun j _ => p.excess_merge hη (ht j) (hx _) (hx _)
  refine h.trans (add_le_add le_rfl ?_)
  calc
    _ ≤ 2 / p.η * 2 := mul_le_mul_of_nonneg_left hc (div_nonneg (by linarith) p.pos.le)
    _ = _ := by ring

/-- Either choice of the relative sign of any pair stays in range. -/
def InRange (x : Bool × ι → ℝ) : Prop :=
  ∀ j, (x (true, j) + x (false, j)) ^ 2 ≤ p.limit ∧
    (x (true, j) - x (false, j)) ^ 2 ≤ p.limit

theorem inRange_of_budget (hη : p.η ≤ 1 / 4) (hx : ∀ i, x i ^ 2 ≤ p.limit)
    (hc : p.charge x ≤ 2) {b : ℝ} (hbudget : budget x + 4 / p.η ≤ b)
    (hmax : (1 + b) ^ 2 ≤ p.limit) : p.InRange x := by
  have h (s : ℝ) (hs : IsSign s) :=
    p.range_of_budget ((p.merge_budget x (fun _ => s) hη (fun _ => hs) hx hc).trans hbudget) hmax
  intro j
  constructor
  · simpa [merge] using h 1 (Or.inl rfl) j
  · simpa [merge, sub_eq_add_neg] using h (-1) (Or.inr rfl) j

theorem column_bounds (hr : p.InRange x) (hc : p.charge x ≤ 2) :
    (∑ j, |p.column x j|) ≤ 2 ∧ energy (p.column x) ≤ p.η := by
  constructor
  · refine le_trans ?_ hc
    unfold charge
    rw [sum_siblings]
    exact Finset.sum_le_sum fun j _ => (p.coeff_abs _ _ (hr j).1 (hr j).2).1
  · calc
      _ ≤ p.η / 2 * p.charge x := by
        unfold energy charge
        rw [sum_siblings, Finset.mul_sum]
        exact Finset.sum_le_sum fun j _ => p.coeff_sq _ _ (hr j).1 (hr j).2
      _ ≤ p.η := by linarith [mul_le_mul_of_nonneg_left hc p.pos.le]

theorem merge_charge (hr : p.InRange x) (ht : ∀ j, IsSign (t j)) {δ : ℝ}
    (hδ : |∑ j, p.column x j * t j| ≤ δ) :
    p.charge (merge x t) ≤ p.charge x + δ := by
  refine le_trans ?_ (add_le_add le_rfl (le_trans (le_abs_self _) hδ))
  unfold charge
  rw [sum_siblings (fun i => p.f (x i)), ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum fun j _ => p.signed_charge _ _ (ht j) (hr j).1 (hr j).2

end Cap
end WalshSigns.CappedEnergy
