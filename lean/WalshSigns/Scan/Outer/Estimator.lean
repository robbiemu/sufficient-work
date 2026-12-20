module

public import WalshSigns.Scan.Outer.Direction
import WalshSigns.Scan.Taylor
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # Scoring a simultaneous move

The score uses the rounded linear and diagonal terms. The extra cubic allowance
covers both the analytic remainder and the replacement of the true coefficients.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

variable {m d : ℕ} {p : Params} {A : Table d} {u : Bank m d} {y : Fin d → ℝ}
  {W : Row m d → ℝ} {out : Direction m d}

/-- The multiplicative weight update computable from the two returned arrays. -/
def G (p : Params) (b z v : ℝ) : ℝ :=
  1 + b * p.h * z + 1 / 2 * p.h ^ 2 * (z ^ 2 - v) + p.growth

/-- Rounding increases the needed cubic allowance by at most two units. -/
theorem Bounds.score (hp : p.Valid m d) {Z v zhat vhat b : ℝ}
    (h : Bounds p Z v zhat vhat) (hb : IsSign b) :
    1 + b * p.h * Z + 1 / 2 * p.h ^ 2 * (Z ^ 2 - v) + 10 * p.h ^ 3 * p.B ^ 3 ≤
      G p b zhat vhat := by
  have hlin : b * p.h * Z - b * p.h * zhat ≤ p.h ^ 3 := by
    rw [← mul_sub]
    refine (le_abs_self _).trans ?_
    rw [abs_mul, hb.abs_mul, abs_of_pos hp.h_pos, show p.h ^ 3 = p.h * p.h ^ 2 by ring]
    exact mul_le_mul_of_nonneg_left h.error hp.h_pos.le
  have hsq : Z ^ 2 - zhat ^ 2 ≤ 2 * p.B * p.h ^ 2 := by
    rw [sq_sub_sq]
    refine (le_abs_self _).trans ?_
    rw [abs_mul]
    exact mul_le_mul ((abs_add_le _ _).trans (by linarith only [h.abs_le, h.cap, hp.B_pos]))
      h.error (abs_nonneg _) (by linarith only [hp.B_pos])
  have hquad : 1 / 2 * p.h ^ 2 * (Z ^ 2 - v) -
      1 / 2 * p.h ^ 2 * (zhat ^ 2 - vhat) ≤ p.h ^ 3 := by
    linarith only [mul_le_mul_of_nonneg_left hsq (sq_nonneg p.h),
      mul_le_mul_of_nonneg_left h.diagonal (sq_nonneg p.h),
      mul_le_mul_of_nonneg_left hp.small (pow_pos hp.h_pos 3).le, pow_pos hp.h_pos 3]
  have hh : p.h ^ 3 ≤ p.h ^ 3 * p.B ^ 3 :=
    le_mul_of_one_le_right (pow_pos hp.h_pos _).le (by linarith only [hp.B_ge, hp.B_cube])
  unfold G Params.growth
  linarith only [hlin, hquad, hh]

private theorem signed_energy (x s : Fin d → ℝ) (hs : ∀ j, IsSign (s j)) :
    (∑ j, (x j * s j) ^ 2) = energy x := by
  refine Finset.sum_congr rfl fun j _ => ?_
  rcases hs j with h | h <;> simp [h]

theorem Bounds.product_le (hp : p.Valid m d) {x s : Fin d → ℝ} {z v b : ℝ}
    (h : Bounds p (total x s) (CappedEnergy.energy x) z v)
    (hs : ∀ j, IsSign (s j)) (hb : IsSign b) :
    ∏ j, (1 + b * p.h * (x j * s j)) ≤ G p b z v := by
  have hx : |b * p.h| = p.h := (hb.abs_mul _).trans (abs_of_pos hp.h_pos)
  have hv : (∑ j, (x j * s j) ^ 2) ≤ p.B ^ 2 := by
    rw [signed_energy _ _ hs]
    exact h.energy.trans (pow_le_pow_left₀ hp.C_pos.le
      (by linarith only [hp.twice_C_le, hp.C_pos]) _)
  have ht := Taylor.product_le (fun j => x j * s j) hp.B_pos hp.h_pos hp.small hx h.abs_le hv
  rw [signed_energy _ _ hs] at ht
  exact ht.trans (h.score hp hb)

/-- Product on the right of the invariant, before division by the number of rows. -/
def estimate (p : Params) (A : Table d) (u : Bank m d) (y : Fin d → ℝ) (r : Row m d) : ℝ :=
  ∏ j, (1 + polarity r.1.2 * A r.2 j * clip (p.lam * u r.1.1 j) * y j)

def shift (p : Params) (y s : Fin d → ℝ) (b : ℝ) (j : Fin d) : ℝ :=
  Grid.move p.K (y j) (b * s j)

theorem shift_on (hp : p.Valid m d) (hy : ∀ j, Grid.On p.K (y j))
    {s : Fin d → ℝ} (hs : ∀ j, IsSign (s j)) {b : ℝ} (hb : IsSign b) (j : Fin d) :
    Grid.On p.K (shift p y s b j) :=
  (hy j).move hp.K_pos (hb.mul (hs j))

theorem estimate_pos (hA : ∀ i j, IsSign (A i j))
    (hy : ∀ j, Grid.On p.K (y j)) (r : Row m d) : 0 < estimate p A u y r :=
  Finset.prod_pos fun j _ => denominator_pos ((polarity_sign r.1.2).mul (hA _ _)) (hy j).1

private theorem factor_move (p : Params) (x s b : ℝ) {a t : ℝ} (ha : IsSign a) (ht : |t| ≤ 1) :
    1 + a * clip x * Grid.move p.K t (b * s) =
      (1 + a * clip x * t) * (1 + b * p.h * (slope x a t * s)) := by
  unfold Grid.move slope Params.h
  split_ifs
  · have hn := (denominator_pos (x := x) ha ht).ne'
    field_simp
    ring
  · ring

theorem estimate_shift (hA : ∀ i j, IsSign (A i j)) (hy : ∀ j, Grid.On p.K (y j))
    (s : Fin d → ℝ) (b : ℝ) (r : Row m d) :
    estimate p A u (shift p y s b) r = estimate p A u y r *
      ∏ j, (1 + b * p.h * (actual p A u y r j * s j)) := by
  unfold estimate
  rw [← Finset.prod_mul_distrib]
  exact Finset.prod_congr rfl fun j _ =>
    factor_move p _ _ _ ((polarity_sign r.1.2).mul (hA _ _)) (hy j).1

theorem Spec.estimate_le (hp : p.Valid m d) (hA : ∀ i j, IsSign (A i j))
    (hy : ∀ j, Grid.On p.K (y j)) (spec : Spec p A u y W out)
    {b : ℝ} (hb : IsSign b) (r : Row m d) :
    estimate p A u (shift p y out.signs b) r ≤
      estimate p A u y r * G p b (out.z r) (out.v r) := by
  rw [estimate_shift hA hy]
  exact mul_le_mul_of_nonneg_left ((spec.bounds r).product_le hp spec.signs hb)
    (estimate_pos hA hy r).le

theorem Spec.G_pos (hp : p.Valid m d) (hA : ∀ i j, IsSign (A i j))
    (hy : ∀ j, Grid.On p.K (y j)) (spec : Spec p A u y W out)
    {b : ℝ} (hb : IsSign b) (r : Row m d) : 0 < G p b (out.z r) (out.v r) :=
  pos_of_mul_pos_right ((estimate_pos hA (shift_on hp hy spec.signs hb) r).trans_le
    (spec.estimate_le hp hA hy hb r)) (estimate_pos hA hy r).le

end WalshSigns.Scan.Outer
