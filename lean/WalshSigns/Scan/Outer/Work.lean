module

public import WalshSigns.Scan.Outer.Walk
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Work of the actual branch selected by the walk. One charge for a direction
call can be added for each of the recorded calls. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

variable {m d : ℕ} {p : Params}

/-- The two adaptive searches at each entry fit the table allowance charged
to a stage. The fuel may be far larger than the number of comparisons. -/
theorem prepare_cost_le {u : Bank m d} {y : Fin d → ℝ} (hp : p.Valid m d)
    (hu : ∀ i, energy (u i) ≤ 1) (hy : ∀ j, Grid.On p.K (y j)) :
    (∑ l, ∑ j, (42 + (searchCell p u y l j 1).work + (searchCell p u y l j (-1)).work)) ≤
      prepareCost p m d := by
  calc
    _ ≤ ∑ _l : Label m, ∑ _j : Fin d, (42 + 2 * searchCost (p.Q d * p.C)) := by
      refine Finset.sum_le_sum fun l _ => Finset.sum_le_sum fun j _ => ?_
      have h₁ := (searchCell_spec hp hu hy l j (a := 1) (Or.inl rfl)).2
      have h₂ := (searchCell_spec hp hu hy l j (a := -1) (Or.inr rfl)).2
      omega
    _ = _ := by
      simp only [Finset.sum_const, Finset.card_univ, smul_eq_mul, Label, Fintype.card_prod,
        Fintype.card_bool, Fintype.card_fin, prepareCost]
      ring

theorem step_work (p : Params) (choose : Oracle m d) (u : Bank m d) (st : State m d) :
    (step p choose u st).localCost = st.localCost + stepCost p m d ∧
    (step p choose u st).calls = st.calls + 1 := by
  unfold step State.orient
  dsimp only
  split <;> exact ⟨rfl, rfl⟩

theorem evolve_work (p : Params) (choose : Oracle m d) (u : Bank m d) (t : ℕ) :
    (evolve p choose u t).localCost = setupCost m d + t * stepCost p m d ∧
    (evolve p choose u t).calls = t := by
  induction t with
  | zero => simp [evolve, start]
  | succ t ih =>
    rw [evolve, (step_work _ _ _ _).1, (step_work _ _ _ _).2, ih.1, ih.2,
      Nat.succ_mul, add_assoc]
    exact ⟨rfl, rfl⟩

theorem execute_calls (p : Params) (choose : Oracle m d) (u : Bank m d) :
    (execute p choose u).calls = p.T :=
  (evolve_work p choose u p.T).2

theorem execute_work (p : Params) (choose : Oracle m d) (u : Bank m d) :
    (execute p choose u).localCost = setupCost m d + p.T * stepCost p m d + d :=
  congrArg (· + d) (evolve_work p choose u p.T).1

private theorem step_allowance (p : Params) (hm : 0 < m) (hd : 0 < d) :
    setupCost m d + stepCost p m d + d ≤ m * d * (300 + 4 * searchCost (p.Q d * p.C)) := by
  have hmd : 1 ≤ m * d := Nat.mul_pos hm hd
  have hd' : d ≤ m * d := Nat.le_mul_of_pos_left _ hm
  calc
    _ = m * d * (174 + 4 * searchCost (p.Q d * p.C)) + 26 * d + 48 := by
      unfold setupCost stepCost proposalCost prepareCost
      ring
    _ ≤ m * d * (174 + 4 * searchCost (p.Q d * p.C)) + 126 * (m * d) := by omega
    _ = _ := by ring

/-- Local work on a normalized bank, including the output mask. -/
theorem execute_work_le (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d)
    (choose : Oracle m d) (u : Bank m d) :
    (execute p choose u).localCost ≤ p.T * (m * d) * (300 + 4 * searchCost (p.Q d * p.C)) := by
  have hT : 0 < p.T := by
    have hL := hp.L_pos
    have hK := hp.K_pos
    unfold Params.T
    positivity
  rw [execute_work]
  calc
    _ ≤ p.T * setupCost m d + p.T * stepCost p m d + p.T * d :=
      Nat.add_le_add (Nat.add_le_add_right (Nat.le_mul_of_pos_left _ hT) _)
        (Nat.le_mul_of_pos_left _ hT)
    _ = p.T * (setupCost m d + stepCost p m d + d) := by ring
    _ ≤ _ := by rw [mul_assoc p.T]; exact Nat.mul_le_mul_left _ (step_allowance p hm hd)

end WalshSigns.Scan.Outer
