module

public import WalshSigns.Scan.Rough.Gap
public import WalshSigns.Scan.Rough.Rows
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A single potential combines both orientations of every row with the gaps
on the coordinate grid. Every bin comparison is made across the whole matrix. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (IsSign)

structure State (R ι : Type) where
  y : ι → ℝ
  x : R → ℝ
  V : R → ℝ
  w : ℝ

variable {q : ℕ} {R ι : Type}

def initial (R ι : Type) : State R ι := ⟨0, 0, 0, 1⟩

def advance (g : ι → Fin q) (s : State R ι) (z : R → Fin q → ℝ) (δ : Fin q → ℝ) :
    State R ι where
  y i := Grid.move q (s.y i) (δ (g i))
  x r := s.x r + jump (z r) δ
  V r := s.V r + variance (z r)
  w := s.w / decay q

variable [Fintype R] [Fintype ι] (θ : ℝ) (g : ι → Fin q) (s : State R ι)
  (z : R → Fin q → ℝ)

def potential : ℝ :=
  (∑ r, (term θ (s.x r) (s.V r) + term (-θ) (s.x r) (s.V r))) +
    s.w * ∑ i, (1 - s.y i ^ 2)

def score (δ : Fin q → ℝ) : ℝ :=
  (∑ r, (rowScore θ (s.x r) (s.V r) (z r) δ +
         rowScore (-θ) (s.x r) (s.V r) (z r) δ)) +
    s.w / decay q * ∑ i, gapScore q (s.y i) (δ (g i))

theorem score_conditional : Conditional (score θ g s z) := by
  refine Conditional.add ?_ (Conditional.scale _ ?_)
  · exact Conditional.sum
      (fun r δ => rowScore θ (s.x r) (s.V r) (z r) δ +
        rowScore (-θ) (s.x r) (s.V r) (z r) δ)
      (fun _ => Conditional.add (rowScore_conditional _ _ _ _) (rowScore_conditional _ _ _ _))
  · exact Conditional.sum (fun i δ => gapScore q (s.y i) (δ (g i)))
      (fun _ => gap_conditional _ _)

theorem score_zero (hq : 1 < q) (hw : 0 ≤ s.w) :
    score θ g s z 0 ≤ potential θ s := by
  apply add_le_add
  · exact Finset.sum_le_sum fun _ _ => add_le_add (rowScore_zero ..) (rowScore_zero ..)
  · have hd := decay_pos hq
    have h := Finset.sum_le_sum (s := Finset.univ) (fun i _ => gap_zero q (s.y i))
    rw [← Finset.mul_sum] at h
    refine (mul_le_mul_of_nonneg_left h (div_nonneg hw hd.le)).trans_eq ?_
    rw [← mul_assoc, div_mul_cancel₀ _ hd.ne']

theorem score_fixed (δ : Fin q → ℝ) (hd : ∀ k, IsSign (δ k)) :
    score θ g s z δ = potential θ (advance g s z δ) := by
  simp only [score, potential, advance, rowScore_fixed _ _ _ _ δ hd, gap_fixed _ _ (hd _)]

theorem advance_le (hq : 1 < q) (hw : 0 ≤ s.w) :
    potential θ (advance g s z (choose (score θ g s z)).signs) ≤ potential θ s := by
  rw [← score_fixed θ g s z _ (choose_sign _)]
  exact (choose_le _ (score_conditional θ g s z)).trans (score_zero θ g s z hq hw)

theorem initial_potential :
    potential θ (initial R ι) = 2 * (Fintype.card R : ℝ) + Fintype.card ι := by
  simp [initial, potential, term, mul_comm]
  ring

end WalshSigns.Scan.Rough
