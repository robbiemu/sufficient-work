module

public import WalshSigns.Scan.Outer.Invariant
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # The peak and its strict margin

Both orientations of each constraint occur in the same weight array. After
the walk, multiply the clipped-coordinate inequalities with the original,
unrounded vector on their left sides.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

variable {m d : ℕ} {p : Params} {A : Table d} {u : Bank m d}
  {y : Fin d → ℝ} {st : State m d}

private theorem baseline (lam : ℝ) {x : Fin d → ℝ} (hx : energy x ≤ 1) :
    ∏ j, Real.exp ((lam * x j) ^ 2 / 2) ≤ Real.exp (lam ^ 2 / 2) := by
  rw [← Real.exp_sum, Real.exp_le_exp]
  calc
    _ = lam ^ 2 / 2 * energy x := by
      rw [energy, Finset.mul_sum]
      exact Finset.sum_congr rfl fun j _ => by ring
    _ ≤ _ := mul_le_of_le_one_right (by positivity) hx

theorem exp_estimate (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1)
    (hy : ∀ j, Grid.On p.K (y j)) (hs : ∀ j, IsSign (y j)) (r : Row m d) :
    Real.exp (p.lam * (polarity r.1.2 * ∑ j, A r.2 j * u r.1.1 j * y j)) ≤
      Real.exp (p.lam ^ 2 / 2) * estimate p A u y r := by
  let a := fun j => polarity r.1.2 * A r.2 j
  let x := fun j => p.lam * u r.1.1 j
  calc
    _ = ∏ j, Real.exp (a j * y j * x j) := by
      rw [← Real.exp_sum, Finset.mul_sum, Finset.mul_sum]
      congr 1
      refine Finset.sum_congr rfl fun j _ => ?_
      dsimp only [a, x]
      ring
    _ ≤ ∏ j, (Real.exp (x j ^ 2 / 2) * (1 + a j * clip (x j) * y j)) := by
      refine Finset.prod_le_prod₀ (fun j _ => (Real.exp_pos _).le) fun j _ => ?_
      have ha : IsSign (a j) := (polarity_sign _).mul (hA _ _)
      rw [mul_right_comm (a j) (clip (x j))]
      exact clip_exp _ (ha.mul (hs j))
    _ = (∏ j, Real.exp (x j ^ 2 / 2)) * estimate p A u y r := Finset.prod_mul_distrib
    _ ≤ _ := mul_le_mul_of_nonneg_right (baseline _ (hu _)) (estimate_pos hA hy r).le

theorem margin_scalar (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d) {z w : ℝ}
    (hw : w < 3 / 2)
    (hz : Real.exp (p.lam * z) ≤ Real.exp (p.lam ^ 2 / 2) * (count m d * w)) :
    z < p.lam - Real.log (4 / 3) / p.lam := by
  have hhalf : Real.exp (p.lam ^ 2 / 2) = 2 * count m d := by
    rw [show p.lam ^ 2 / 2 = Real.log (4 * (m : ℝ) * d) by rw [hp.lam_sq]; ring,
      Real.exp_log (by positivity), count]
    ring
  have hfull : Real.exp (p.lam ^ 2) = Real.exp (p.lam ^ 2 / 2) * Real.exp (p.lam ^ 2 / 2) := by
    rw [← Real.exp_add]
    congr 1
    ring
  have hexp : Real.exp (p.lam * z) < Real.exp (p.lam ^ 2 - Real.log (4 / 3)) := by
    refine hz.trans_lt ?_
    calc
      _ < Real.exp (p.lam ^ 2 / 2) * (count m d * (3 / 2)) :=
        mul_lt_mul_of_pos_left (mul_lt_mul_of_pos_left hw (count_pos hm hd)) (Real.exp_pos _)
      _ = _ := by
        rw [Real.exp_sub, Real.exp_log (by norm_num), hfull, hhalf]
        ring
  apply lt_of_mul_lt_mul_left _ hp.lam_pos.le
  rw [mul_sub, mul_div_cancel₀ _ hp.lam_pos.ne', ← sq]
  exact Real.exp_lt_exp.mp hexp

theorem Invariant.margin (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1)
    (hi : Invariant p A u p.T st) (hpot : st.potential < 3 / 2)
    (i : Fin m) (k : Fin d) :
    |∑ j, A k j * u i j * st.y j| < p.lam - Real.log (4 / 3) / p.lam := by
  have hs := hi.endpoints hp hd hpot
  have hrow (r : Row m d) :
      polarity r.1.2 * (∑ j, A r.2 j * u r.1.1 j * st.y j) <
        p.lam - Real.log (4 / 3) / p.lam :=
    margin_scalar hp hm hd (hi.weight_lt hp hpot r)
      ((exp_estimate hA hu hi.grid hs r).trans
        (mul_le_mul_of_nonneg_left (hi.bound r) (Real.exp_pos _).le))
  have h₁ := hrow ((i, true), k)
  have h₂ := hrow ((i, false), k)
  simp [polarity] at h₁ h₂
  exact abs_lt.mpr ⟨by linarith only [h₂], h₁⟩

end WalshSigns.Scan.Outer
