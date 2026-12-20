module

public import WalshSigns.Scan.Grid
public import WalshSigns.Scan.Outer.Clip
public import WalshSigns.Scan.Outer.Parameters
public import WalshSigns.Scan.Outer.Search
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # From live coordinates to two integer tables

The computed tables depend on the bank and the walk position only. In the
proof we can evaluate the unrounded coefficients on individual matrix entries.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

def polarity (b : Bool) : ℝ := if b then 1 else -1

theorem polarity_sign (b : Bool) : IsSign (polarity b) := by
  cases b <;> simp [polarity, IsSign]

/-- A frozen coordinate has no increment, so its coefficient is zero. -/
def slope (x a y : ℝ) : ℝ :=
  if Grid.live y then a * clip x / (1 + a * clip x * y) else 0

variable {m d : ℕ} {p : Params} {A : Table d} {u : Bank m d} {y : Fin d → ℝ}

theorem slope_le (hp : p.Valid m d) (v : ℝ) {a t : ℝ} (ha : IsSign a) (ht : |t| ≤ 1) :
    |slope (p.lam * v) a t| ≤ p.C * |v| := by
  unfold slope
  split
  · rw [abs_div, ha.abs_mul, abs_of_pos (denominator_pos ha ht)]
    calc
      _ ≤ |p.lam * v| / Real.exp (-4) :=
        div_le_div₀ (abs_nonneg _) (abs_clip_le _) (Real.exp_pos _) (denominator_ge ha ht)
      _ = p.lam * Real.exp 4 * |v| := by
        rw [abs_mul, abs_of_pos hp.lam_pos, Real.exp_neg, div_inv_eq_mul]
        ring
      _ ≤ _ := mul_le_mul_of_nonneg_right hp.C_ge (abs_nonneg v)
  · rw [abs_zero]
    exact mul_nonneg hp.C_pos.le (abs_nonneg v)

/-- Coefficient for either possible table entry `a`. -/
def coeff (p : Params) (u : Bank m d) (y : Fin d → ℝ) (l : Label m) (j : Fin d) (a : ℝ) :
    ℝ := slope (p.lam * u l.1 j) (polarity l.2 * a) (y j)

/-- Evaluating this array is needed only in the proof. -/
def actual (p : Params) (A : Table d) (u : Bank m d) (y : Fin d → ℝ)
    (r : Row m d) (j : Fin d) : ℝ := coeff p u y r.1 j (A r.2 j)

structure Tables (m d : ℕ) where
  U : Cells m d
  V : Cells m d

def searchCell (p : Params) (u : Bank m d) (y : Fin d → ℝ)
    (l : Label m) (j : Fin d) (a : ℝ) : Search.Result ℤ :=
  Search.quantize (p.Q d) p.C (coeff p u y l j a)

/-- Materialize both numerator tables once, then take their sum and difference. -/
def prepare (p : Params) (u : Bank m d) (y : Fin d → ℝ) : Tables m d :=
  let plus := fun l j => (searchCell p u y l j 1).value
  let minus := fun l j => (searchCell p u y l j (-1)).value
  ⟨fun l j => plus l j + minus l j, fun l j => plus l j - minus l j⟩

theorem actual_le (hp : p.Valid m d) (hA : ∀ i j, IsSign (A i j))
    (hy : ∀ j, Grid.On p.K (y j)) (r : Row m d) (j : Fin d) :
    |actual p A u y r j| ≤ p.C * |u r.1.1 j| :=
  slope_le hp _ ((polarity_sign r.1.2).mul (hA _ _)) (hy j).1

theorem coeff_le (hp : p.Valid m d) (hu : ∀ i, energy (u i) ≤ 1)
    (hy : ∀ j, Grid.On p.K (y j)) (l : Label m) (j : Fin d) {a : ℝ} (ha : IsSign a) :
    |coeff p u y l j a| ≤ p.C := by
  have hsq : u l.1 j ^ 2 ≤ 1 :=
    (Finset.single_le_sum (f := fun k => u l.1 k ^ 2)
      (fun k _ => sq_nonneg _) (Finset.mem_univ j)).trans (hu _)
  have hj : |u l.1 j| ≤ 1 := by nlinarith only [hsq, sq_abs (u l.1 j)]
  exact (slope_le hp _ ((polarity_sign l.2).mul ha) (hy j).1).trans
    (mul_le_of_le_one_right hp.C_pos.le hj)

theorem searchCell_spec (hp : p.Valid m d) (hu : ∀ i, energy (u i) ≤ 1)
    (hy : ∀ j, Grid.On p.K (y j)) (l : Label m) (j : Fin d) {a : ℝ} (ha : IsSign a) :
    (searchCell p u y l j a).value = numerator (p.Q d) (coeff p u y l j a) ∧
      (searchCell p u y l j a).work ≤ searchCost (p.Q d * p.C) :=
  Search.quantize_spec (coeff_le hp hu hy l j ha)

/-- The comparison searches implement mathematical truncation on all inputs
reached by the walk. -/
theorem prepare_eq (hp : p.Valid m d) (hu : ∀ i, energy (u i) ≤ 1)
    (hy : ∀ j, Grid.On p.K (y j)) :
    prepare p u y =
      let plus := fun l j => numerator (p.Q d) (coeff p u y l j 1)
      let minus := fun l j => numerator (p.Q d) (coeff p u y l j (-1))
      ⟨fun l j => plus l j + minus l j, fun l j => plus l j - minus l j⟩ := by
  simp only [prepare, (searchCell_spec hp hu hy _ _ (a := 1) (Or.inl rfl)).1,
    (searchCell_spec hp hu hy _ _ (a := -1) (Or.inr rfl)).1]

theorem prepare_bounds (hp : p.Valid m d) (hu : ∀ i, energy (u i) ≤ 1)
    (hy : ∀ j, Grid.On p.K (y j)) (l : Label m) (j : Fin d) :
    |(prepare p u y).U l j| ≤ (p.R d : ℤ) ∧ |(prepare p u y).V l j| ≤ (p.R d : ℤ) := by
  have hp' := numerator_le (Q := p.Q d) (coeff_le hp hu hy l j (a := 1) (Or.inl rfl))
  have hm' := numerator_le (Q := p.Q d) (coeff_le hp hu hy l j (a := -1) (Or.inr rfl))
  have hsum : ((p.Q d * p.C : ℕ) : ℤ) + ((p.Q d * p.C : ℕ) : ℤ) = (p.R d : ℤ) := by
    unfold Params.R
    push_cast
    ring
  rw [prepare_eq hp hu hy]
  dsimp only
  constructor
  · exact (abs_add_le _ _).trans ((add_le_add hp' hm').trans_eq hsum)
  · rw [sub_eq_add_neg]
    exact (abs_add_le _ _).trans ((add_le_add hp' (by rw [abs_neg]; exact hm')).trans_eq hsum)

/-- Mathematical coefficient array represented by the two tables. -/
def matrix (p : Params) (A : Table d) (u : Bank m d) (y : Fin d → ℝ) :
    Row m d → Fin d → ℝ :=
  let t := prepare p u y
  affine A t.U t.V (p.R d)

theorem matrix_eq (hp : p.Valid m d) (hd : 0 < d) (hA : ∀ i j, IsSign (A i j))
    (hu : ∀ i, energy (u i) ≤ 1) (hy : ∀ j, Grid.On p.K (y j))
    (r : Row m d) (j : Fin d) :
    (p.C : ℝ) * matrix p A u y r j = rounded (p.Q d) (actual p A u y r j) := by
  have hQ := hp.Q_pos hd
  have hC := hp.C_pos
  simp only [matrix, prepare_eq hp hu hy, affine, actual, rounded, Params.R]
  push_cast
  rcases hA r.2 j with h | h <;> rw [h] <;> field_simp <;> ring

private theorem energy_scaled {x v : Fin d → ℝ} {c : ℝ} (hv : energy v ≤ 1)
    (hx : ∀ j, |x j| ≤ c * |v j|) : energy x ≤ c ^ 2 := by
  calc
    _ ≤ c ^ 2 * energy v := by
      unfold energy
      rw [Finset.mul_sum]
      refine Finset.sum_le_sum fun j _ => ?_
      simpa only [mul_pow, sq_abs] using pow_le_pow_left₀ (abs_nonneg _) (hx j) 2
    _ ≤ _ := mul_le_of_le_one_right (sq_nonneg _) hv

theorem actual_energy (hp : p.Valid m d) (hA : ∀ i j, IsSign (A i j))
    (hu : ∀ i, energy (u i) ≤ 1) (hy : ∀ j, Grid.On p.K (y j)) (r : Row m d) :
    energy (actual p A u y r) ≤ (p.C : ℝ) ^ 2 :=
  energy_scaled (hu r.1.1) (actual_le hp hA hy r)

theorem matrix_energy (hp : p.Valid m d) (hd : 0 < d) (hA : ∀ i j, IsSign (A i j))
    (hu : ∀ i, energy (u i) ≤ 1) (hy : ∀ j, Grid.On p.K (y j)) (r : Row m d) :
    energy (matrix p A u y r) ≤ 1 := by
  have he : ∀ j, |matrix p A u y r j| ≤ 1 * |u r.1.1 j| := by
    intro j
    rw [one_mul]
    apply le_of_mul_le_mul_left _ hp.C_pos
    rw [← abs_of_pos hp.C_pos, ← abs_mul, abs_of_pos hp.C_pos, matrix_eq hp hd hA hu hy]
    exact (rounded_le (hp.Q_pos hd) _).trans (actual_le hp hA hy r j)
  simpa only [one_pow] using energy_scaled (hu r.1.1) he

end WalshSigns.Scan.Outer
