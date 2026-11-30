module

public import WalshSigns.Definitions
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # From a Walsh moment bound to a crest bound

The estimates in this file use only the initial row energies, the final cosh
potential, and the number of rows and coordinates.
-/

public section

namespace WalshSigns

variable {I T : Type*} [Fintype I] [Fintype T]

/-- The maximum absolute coordinate of a finite nonempty row. -/
@[expose] noncomputable def rowPeak [Nonempty T] (z : T → ℝ) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty (fun t => |z t|)

theorem abs_le_rowPeak [Nonempty T] (z : T → ℝ) (t : T) : |z t| ≤ rowPeak z :=
  Finset.le_sup' (fun t => |z t|) (Finset.mem_univ t)

theorem exists_abs_eq_rowPeak [Nonempty T] (z : T → ℝ) : ∃ t, |z t| = rowPeak z := by
  obtain ⟨t, _, ht⟩ := Finset.univ.exists_mem_eq_sup' Finset.univ_nonempty (fun t => |z t|)
  exact ⟨t, ht.symm⟩

theorem rowPeak_nonneg [Nonempty T] (z : T → ℝ) : 0 ≤ rowPeak z := by
  obtain ⟨t, ht⟩ := exists_abs_eq_rowPeak z
  exact ht ▸ abs_nonneg (z t)

theorem rowPeak_le_iff [Nonempty T] (z : T → ℝ) (a : ℝ) :
    rowPeak z ≤ a ↔ ∀ t, |z t| ≤ a := by
  simp [rowPeak, Finset.sup'_le_iff]

@[simp] theorem rowPeak_zero [Nonempty T] : rowPeak (0 : T → ℝ) = 0 := by
  apply le_antisymm _ (rowPeak_nonneg _)
  exact (rowPeak_le_iff _ _).mpr (by simp)

theorem rowPeak_const_mul [Nonempty T] (a : ℝ) (z : T → ℝ) :
    rowPeak (fun t => a * z t) = |a| * rowPeak z := by
  apply le_antisymm
  · apply (rowPeak_le_iff _ _).mpr
    intro t
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (abs_le_rowPeak z t) (abs_nonneg a)
  · obtain ⟨t, ht⟩ := exists_abs_eq_rowPeak z
    rw [← ht, ← abs_mul]
    exact abs_le_rowPeak (fun j => a * z j) t

/-- The individual coordinate bound obtained from a bound on the row energy. -/
theorem abs_le_sqrt_of_sum_sq_le (z : T → ℝ) (D : ℝ) (h : ∑ t, z t ^ 2 ≤ D) (t : T) :
    |z t| ≤ Real.sqrt D := by
  have ht : z t ^ 2 ≤ ∑ j, z j ^ 2 :=
    Finset.single_le_sum (fun j _ => sq_nonneg (z j)) (Finset.mem_univ t)
  simpa only [Real.sqrt_sq_eq_abs] using Real.sqrt_le_sqrt (ht.trans h)

/-- The subgaussian moment bound for a single sign. -/
theorem cosh_le_exp_sq_half (x : ℝ) : Real.cosh x ≤ Real.exp (x ^ 2 / 2) :=
  Real.cosh_le_exp_half_sq x

/-- The product at the singleton stage of the selector is subgaussian. -/
theorem prod_cosh_le_of_energy_le_one (a : ℝ) (u : T → ℝ) (hu : ∑ j, u j ^ 2 ≤ 1) :
    ∏ j, Real.cosh (a * u j) ≤ Real.exp (a ^ 2 / 2) := by
  calc
    ∏ j, Real.cosh (a * u j) ≤ ∏ j, Real.exp ((a * u j) ^ 2 / 2) :=
      Finset.prod_le_prod₀ (fun _ _ => (Real.cosh_pos _).le) (fun _ _ => cosh_le_exp_sq_half _)
    _ = Real.exp ((a ^ 2 / 2) * ∑ j, u j ^ 2) := by
      rw [← Real.exp_sum, Finset.mul_sum]
      congr 1
      exact Finset.sum_congr rfl (fun j _ => by ring)
    _ ≤ Real.exp (a ^ 2 / 2) := Real.exp_le_exp.mpr (mul_le_of_le_one_right (by positivity) hu)

/-- Temperature used to bound every row of a width-`d` bank of size `m`. -/
@[expose] noncomputable def crestTemperature (m d : ℕ) : ℝ :=
  Real.sqrt (2 * Real.log (2 * (m : ℝ) * (d : ℝ)))

theorem crestTemperature_pos {m d : ℕ} (hm : 0 < m) (hd : 0 < d) :
    0 < crestTemperature m d := by
  have hm' : 1 ≤ (m : ℝ) := by exact_mod_cast hm
  have hd' : 1 ≤ (d : ℝ) := by exact_mod_cast hd
  apply Real.sqrt_pos.mpr
  have : 1 < 2 * (m : ℝ) * (d : ℝ) := by nlinarith [one_le_mul_of_one_le_of_one_le hm' hd']
  exact mul_pos (by norm_num) (Real.log_pos this)

theorem crestTemperature_sq {m d : ℕ} (hm : 0 < m) (hd : 0 < d) :
    crestTemperature m d ^ 2 = 2 * Real.log (2 * (m : ℝ) * (d : ℝ)) := by
  apply Real.sq_sqrt
  exact (Real.sqrt_pos.mp (crestTemperature_pos hm hd)).le

/-- Comparison with the exponential at this temperature turns a single cosh
bound into a bound on the absolute coordinate. -/
theorem abs_le_crestTemperature_of_cosh_le {m d : ℕ} (hm : 0 < m) (hd : 0 < d) (x : ℝ)
    (h : Real.cosh (crestTemperature m d * x) ≤
      (m : ℝ) * (d : ℝ) * Real.exp (crestTemperature m d ^ 2 / 2)) :
    |x| ≤ crestTemperature m d := by
  set a := crestTemperature m d
  have ha : 0 < a := crestTemperature_pos hm hd
  have he : Real.exp (a ^ 2 / 2) = 2 * (m : ℝ) * (d : ℝ) := by
    rw [show a ^ 2 / 2 = Real.log (2 * (m : ℝ) * (d : ℝ)) by
      dsimp [a]; rw [crestTemperature_sq hm hd]; ring]
    exact Real.exp_log (by positivity)
  have hlower : Real.exp (a * |x|) ≤ 2 * Real.cosh (a * x) := by
    rw [← Real.cosh_abs (a * x), abs_mul, abs_of_pos ha, Real.cosh_eq]
    linarith [Real.exp_pos (-(a * |x|))]
  have hupper : 2 * Real.cosh (a * x) ≤ Real.exp (a ^ 2) := by
    rw [show a ^ 2 = a ^ 2 / 2 + a ^ 2 / 2 by ring, Real.exp_add]
    calc
      2 * Real.cosh (a * x) ≤ 2 * ((m : ℝ) * (d : ℝ) * Real.exp (a ^ 2 / 2)) := by linarith
      _ = Real.exp (a ^ 2 / 2) * Real.exp (a ^ 2 / 2) := by rw [he]; ring
  have hax := Real.exp_le_exp.mp (hlower.trans hupper)
  exact (le_of_mul_le_mul_left (by simpa [pow_two] using hax) ha)

/-- A nonnegative summand is bounded by the size of its index type times its average. -/
theorem term_le_card_mul_avg (f : T → ℝ) (hf : ∀ t, 0 ≤ f t) (t : T) :
    f t ≤ (Fintype.card T : ℝ) * avg f := by
  have hd : (Fintype.card T : ℝ) ≠ 0 := by
    exact_mod_cast (Fintype.card_pos_iff.mpr ⟨t⟩).ne'
  have he : (Fintype.card T : ℝ) * avg f = ∑ j, f j := by
    unfold avg
    field_simp
  rw [he]
  exact Finset.single_le_sum (fun j _ => hf j) (Finset.mem_univ t)

/-- The unweighted final potential bounds every coordinate of every row. -/
theorem abs_le_crestTemperature_of_moment (z : I → T → ℝ)
    (h : ∑ i, avg (fun t => Real.cosh (crestTemperature (Fintype.card I) (Fintype.card T) *
      z i t)) ≤ (Fintype.card I : ℝ) *
        Real.exp (crestTemperature (Fintype.card I) (Fintype.card T) ^ 2 / 2)) (i : I) (t : T) :
    |z i t| ≤ crestTemperature (Fintype.card I) (Fintype.card T) := by
  let a := crestTemperature (Fintype.card I) (Fintype.card T)
  let c (r : I) := avg (fun j : T => Real.cosh (a * z r j))
  change ∑ r, c r ≤ (Fintype.card I : ℝ) * Real.exp (a ^ 2 / 2) at h
  have hc (r : I) : 0 ≤ c r :=
    div_nonneg (Finset.sum_nonneg fun t _ => (Real.cosh_pos (a * z r t)).le) (Nat.cast_nonneg _)
  have hi : c i ≤ ∑ r, c r := Finset.single_le_sum (fun r _ => hc r) (Finset.mem_univ i)
  refine abs_le_crestTemperature_of_cosh_le (m := Fintype.card I) (d := Fintype.card T)
    (Fintype.card_pos_iff.mpr ⟨i⟩) (Fintype.card_pos_iff.mpr ⟨t⟩) (z i t) ?_
  change Real.cosh (a * z i t) ≤
    (Fintype.card I : ℝ) * (Fintype.card T : ℝ) * Real.exp (a ^ 2 / 2)
  calc
    Real.cosh (a * z i t) ≤ (Fintype.card T : ℝ) * c i :=
      term_le_card_mul_avg (fun j => Real.cosh (a * z i j)) (fun _ => (Real.cosh_pos _).le) t
    _ ≤ (Fintype.card T : ℝ) * ((Fintype.card I : ℝ) * Real.exp (a ^ 2 / 2)) :=
      mul_le_mul_of_nonneg_left (hi.trans h) (Nat.cast_nonneg _)
    _ = _ := by ac_rfl

end WalshSigns
