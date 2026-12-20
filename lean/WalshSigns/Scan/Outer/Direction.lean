module

public import WalshSigns.Scan.Outer.Coefficients
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # The common direction on the rounded data

The two scale factors recover the rounded linear and diagonal terms. The
uniform error controls individual constraints, while the normalized weighted
inequality controls the sum with the walk's unnormalized weights.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

variable {m d : ℕ} {p : Params} {A : Table d} {u : Bank m d} {y : Fin d → ℝ}
  {W : Row m d → ℝ} {choose : Oracle m d}

def normalize (W : Row m d → ℝ) : Row m d → ℝ :=
  let mass := ∑ r, W r
  fun r => W r / mass

def Direction.scaled (out : Direction m d) (p : Params) : Direction m d :=
  ⟨out.signs, fun r => p.C * out.z r, fun r => (p.C : ℝ) ^ 2 * out.v r⟩

/-- One direction call, with no explicit table access outside the call. -/
def propose (p : Params) (choose : Oracle m d) (u : Bank m d) (y : Fin d → ℝ)
    (W : Row m d → ℝ) : Direction m d :=
  let t := prepare p u y
  let out := choose t.U t.V (p.R d) (normalize W)
  out.scaled p

structure Bounds (p : Params) (Z v zhat vhat : ℝ) : Prop where
  cap : |zhat| ≤ p.B / 2
  error : |Z - zhat| ≤ p.h ^ 2
  abs_le : |Z| ≤ p.B
  diagonal : vhat ≤ v
  energy : v ≤ (p.C : ℝ) ^ 2

structure Spec (p : Params) (A : Table d) (u : Bank m d) (y : Fin d → ℝ) (W : Row m d → ℝ)
    (out : Direction m d) : Prop where
  signs : ∀ j, IsSign (out.signs j)
  bounds : ∀ r, Bounds p (total (actual p A u y r) out.signs) (energy (actual p A u y r))
    (out.z r) (out.v r)
  weighted : (∑ r, W r * (out.z r ^ 2 - out.v r)) ≤ 0

theorem matrix_total (hp : p.Valid m d) (hd : 0 < d) (hA : ∀ i j, IsSign (A i j))
    (hu : ∀ i, energy (u i) ≤ 1) (hy : ∀ j, Grid.On p.K (y j))
    (s : Fin d → ℝ) (r : Row m d) :
    p.C * total (matrix p A u y r) s =
      total (fun j => rounded (p.Q d) (actual p A u y r j)) s := by
  unfold total
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← mul_assoc, matrix_eq hp hd hA hu hy]

theorem matrix_diagonal (hp : p.Valid m d) (hd : 0 < d) (hA : ∀ i j, IsSign (A i j))
    (hu : ∀ i, energy (u i) ≤ 1) (hy : ∀ j, Grid.On p.K (y j))
    (r : Row m d) :
    (p.C : ℝ) ^ 2 * energy (matrix p A u y r) ≤ energy (actual p A u y r) := by
  unfold energy
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun j _ => ?_
  rw [← mul_pow, matrix_eq hp hd hA hu hy]
  simpa only [sq_abs] using
    pow_le_pow_left₀ (abs_nonneg _) (rounded_le (hp.Q_pos hd) (actual p A u y r j)) 2

private theorem row_bounds (hp : p.Valid m d) (hd : 0 < d) (hA : ∀ i j, IsSign (A i j))
    (hu : ∀ i, energy (u i) ≤ 1) (hy : ∀ j, Grid.On p.K (y j))
    {out : Direction m d} (hs : ∀ j, IsSign (out.signs j)) (r : Row m d)
    (hcap : |total (matrix p A u y r) out.signs| ≤ p.D)
    (hz : out.z r = total (matrix p A u y r) out.signs)
    (hv : out.v r = energy (matrix p A u y r)) :
    Bounds p (total (actual p A u y r) out.signs) (energy (actual p A u y r))
      ((out.scaled p).z r) ((out.scaled p).v r) := by
  have hz' : |(out.scaled p).z r| ≤ p.B / 2 := by
    rw [Direction.scaled, Params.B]
    dsimp only
    rw [hz, abs_mul, abs_of_pos hp.C_pos]
    linarith only [mul_le_mul_of_nonneg_left hcap hp.C_pos.le]
  have herr : |total (actual p A u y r) out.signs - (out.scaled p).z r| ≤ p.h ^ 2 := by
    simp only [Direction.scaled, hz, matrix_total hp hd hA hu hy]
    exact (total_error (hp.Q_pos hd) _ _ hs).trans_eq (hp.grid_error hd)
  refine ⟨hz', herr, ?_, ?_, actual_energy hp hA hu hy r⟩
  · have h := abs_sub_le (total (actual p A u y r) out.signs) ((out.scaled p).z r) 0
    rw [sub_zero, sub_zero] at h
    linarith only [h, hz', herr, hp.h_sq, hp.B_ge]
  · simp only [Direction.scaled, hv]
    exact matrix_diagonal hp hd hA hu hy r

/-- Undo both normalizations in the comparison made by the direction routine. -/
private theorem weighted_scaled (p : Params) (hW : 0 < ∑ r, W r)
    {a : Row m d → Fin d → ℝ} {out : Direction m d}
    (h : (∑ r, normalize W r * total (a r) out.signs ^ 2) ≤ weighted (normalize W) a)
    (hz : ∀ r, out.z r = total (a r) out.signs)
    (hv : ∀ r, out.v r = energy (a r)) :
    (∑ r, W r * ((out.scaled p).z r ^ 2 - (out.scaled p).v r)) ≤ 0 := by
  calc
    _ = (p.C : ℝ) ^ 2 * (∑ r, W r) *
        ((∑ r, normalize W r * total (a r) out.signs ^ 2) - weighted (normalize W) a) := by
      unfold weighted
      rw [← Finset.sum_sub_distrib, Finset.mul_sum]
      refine Finset.sum_congr rfl fun r _ => ?_
      simp only [Direction.scaled, hz, hv, normalize]
      field_simp
    _ ≤ _ := mul_nonpos_of_nonneg_of_nonpos (mul_nonneg (sq_nonneg _) hW.le) (sub_nonpos.mpr h)

theorem propose_spec (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1)
    (hy : ∀ j, Grid.On p.K (y j)) (hW : ∀ r, 0 < W r)
    (good : Good choose A p) : Spec p A u y W (propose p choose u y W) := by
  have hsum : 0 < ∑ r, W r :=
    Finset.sum_pos (fun r _ => hW r) ⟨((⟨0, hm⟩, true), ⟨0, hd⟩), Finset.mem_univ _⟩
  have hnonneg (r : Row m d) : 0 ≤ normalize W r := (div_pos (hW r) hsum).le
  have htotal : (∑ r, normalize W r) = 1 := by
    simp only [normalize, div_eq_mul_inv, ← Finset.sum_mul, mul_inv_cancel₀ hsum.ne']
  let t := prepare p u y
  let out := choose t.U t.V (p.R d) (normalize W)
  obtain ⟨⟨hs, hcap, henergy⟩, hz, hv⟩ :=
    good t.U t.V (p.R d) (normalize W) rfl (hp.R_pos hd) (prepare_bounds hp hu hy)
      (matrix_energy hp hd hA hu hy) hnonneg htotal
  exact ⟨hs, fun r => row_bounds hp hd hA hu hy (out := out) hs r (hcap r) (hz r) (hv r),
    weighted_scaled p hsum (out := out) henergy hz hv⟩

end WalshSigns.Scan.Outer
