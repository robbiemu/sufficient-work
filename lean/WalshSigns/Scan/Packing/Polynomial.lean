module

public import WalshSigns.Research.Cap
public import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Sparse coefficients for the three block polynomials

In the cap the two constant terms cancel. The remaining powers are precisely
the positive even powers up to `2*N`. We generate each scaled coefficient by
the multiplicative binomial recurrence with real divisions by positive indices.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Packing

open CappedEnergy (Cap)

inductive Query where
  | linear
  | square
  | cap (p : Cap)

namespace Query

def eval : Query → ℝ → ℝ
  | linear, x => x
  | square, x => x^2
  | cap p, x => p.f x

def degree : Query → ℕ
  | linear => 1
  | square => 2
  | cap p => 2*p.N

def count : Query → ℕ
  | linear => 1
  | square => 1
  | cap p => p.N

def order : (F : Query) → Fin F.count → ℕ
  | linear, _ => 1
  | square, _ => 2
  | cap _, i => 2*(i.val+1)

/-- Exact-real recurrence. The numerator factors use the current index. -/
def term (N : ℕ) (t : ℝ) : ℕ → ℝ
  | 0 => 1
  | i+1 => term N t i * ((N-i : ℕ) : ℝ) * t / ((i+1 : ℕ) : ℝ)

theorem term_eq (N : ℕ) (t : ℝ) (i : ℕ) : term N t i = N.choose i * t^i := by
  induction i with
  | zero => simp [term]
  | succ i ih =>
    have h : (N.choose (i+1) : ℝ) * ((i+1 : ℕ) : ℝ) =
        N.choose i * ((N-i : ℕ) : ℝ) := by exact_mod_cast Nat.choose_succ_right_eq N i
    rw [term, ih, div_eq_iff (by positivity)]
    calc
      _ = (N.choose i * ((N-i : ℕ) : ℝ)) * (t^i * t) := by ring
      _ = _ := by rw [← h, pow_succ]; ring

def coefficient : (F : Query) → Fin F.count → ℝ
  | linear, _ => 1
  | square, _ => 1
  | cap p, i => -p.η * term p.N (-1/p.limit) (i.val+1)

theorem count_le (F : Query) : F.count ≤ F.degree := by
  cases F <;> simp only [count, degree] <;> omega

theorem order_le (F : Query) (i : Fin F.count) : F.order i ≤ F.degree := by
  cases F with
  | linear | square => exact le_rfl
  | cap p =>
    have hi : i.val < p.N := i.isLt
    exact Nat.mul_le_mul_left _ hi

theorem order_pos (F : Query) (i : Fin F.count) : 0 < F.order i := by
  cases F <;> simp [order]

theorem cap_expansion (p : Cap) (x : ℝ) :
    p.f x = ∑ i : Fin p.N,
      -p.η * term p.N (-1/p.limit) (i.val+1) * x^(2*(i.val+1)) := by
  let t := -1 / p.limit
  have he : (1 - x^2/p.limit) ^ p.N =
      1 + ∑ i : Fin p.N, (t*x^2)^(i.val+1) * p.N.choose (i.val+1) := by
    rw [show 1 - x^2/p.limit = t*x^2 + 1 by unfold t; ring,
      add_pow, ← Fin.sum_univ_eq_sum_range, Fin.sum_univ_succ]
    simp
  rw [Cap.f, Cap.F, he, show ∀ z : ℝ, 1 - (1 + z) = -z by intro z; ring,
    mul_neg, ← neg_mul, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [mul_pow, term_eq, pow_mul]
  unfold t
  ring

theorem expansion (F : Query) (x : ℝ) :
    F.eval x = ∑ i, F.coefficient i * x ^ F.order i := by
  cases F with
  | linear =>
    change x = ∑ _i : Fin 1, 1 * x ^ 1
    simp
  | square =>
    change x ^ 2 = ∑ _i : Fin 1, 1 * x ^ 2
    simp
  | cap p => exact cap_expansion p x

theorem eval_zero (F : Query) : F.eval 0 = 0 := by
  rw [expansion]
  exact Finset.sum_eq_zero fun i _ => by rw [zero_pow (F.order_pos i).ne', mul_zero]

end Query
end WalshSigns.Scan.Packing
