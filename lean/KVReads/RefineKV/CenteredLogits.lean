module

public import Mathlib.Analysis.Convex.SpecificFunctions.Basic
public import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic

/-! Exact finite-average inequalities used by RefineKV's mass and value bounds. -/

@[expose] public section

namespace KVReads.RefineKV

open scoped BigOperators

variable {ι : Type*} [Fintype ι]

/-- Arithmetic mean on a finite row type. The analytic results assume that it is nonempty. -/
noncomputable def realMean (f : ι → ℝ) : ℝ := (∑ i, f i) / Fintype.card ι

private theorem realMean_mono {f g : ι → ℝ} (h : ∀ i, f i ≤ g i) :
    realMean f ≤ realMean g :=
  div_le_div_of_nonneg_right (Finset.sum_le_sum fun i _ ↦ h i) (Nat.cast_nonneg _)

private theorem realMean_add (f g : ι → ℝ) :
    realMean (fun i ↦ f i + g i) = realMean f + realMean g := by
  simp only [realMean, Finset.sum_add_distrib, add_div]

theorem realMean_sub (f g : ι → ℝ) :
    realMean (fun i ↦ f i - g i) = realMean f - realMean g := by
  simp only [realMean, Finset.sum_sub_distrib, sub_div]

private theorem realMean_mul_right (f : ι → ℝ) (b : ℝ) :
    realMean (fun i ↦ f i * b) = realMean f * b := by
  rw [realMean, ← Finset.sum_mul, realMean]
  ring

theorem realMean_const [Nonempty ι] (b : ℝ) :
    realMean (fun _ : ι ↦ b) = b := by
  have hn : (Fintype.card ι : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  simp [realMean, nsmul_eq_mul, hn]

variable [Nonempty ι]

private theorem exp_le_chord {d x : ℝ} (hd : 0 < d) (hx : |x| ≤ d) :
    Real.exp x ≤ Real.cosh d + x * ((Real.exp d - Real.exp (-d)) / (2 * d)) := by
  obtain ⟨hl, hu⟩ := abs_le.mp hx
  let a := (d - x) / (2 * d)
  let b := (d + x) / (2 * d)
  have hab : a + b = 1 := by dsimp [a, b]; field_simp; ring
  have hcenter : a * (-d) + b * d = x := by dsimp [a, b]; field_simp; ring
  have h := convexOn_exp.2 (Set.mem_univ (-d)) (Set.mem_univ d)
    (show 0 ≤ a from div_nonneg (sub_nonneg.mpr hu) (by positivity))
    (show 0 ≤ b from div_nonneg (by linarith) (by positivity)) hab
  simp only [smul_eq_mul, hcenter] at h
  calc
    Real.exp x ≤ a * Real.exp (-d) + b * Real.exp d := h
    _ = _ := by dsimp [a, b]; rw [Real.cosh_eq]; field_simp; ring

/-- The uniform mean mass correction lies between one and the centered exponential chord. -/
theorem centered_exp_bounds (x : ι → ℝ) (d : ℝ) (hmean : realMean x = 0)
    (hbox : ∀ i, |x i| ≤ d) :
    1 ≤ realMean (fun i ↦ Real.exp (x i)) ∧
      realMean (fun i ↦ Real.exp (x i)) ≤ Real.cosh d := by
  constructor
  · have h := realMean_mono fun i ↦ Real.add_one_le_exp (x i)
    simpa only [realMean_add, realMean_const, hmean, zero_add] using h
  · obtain ⟨i₀⟩ := ‹Nonempty ι›
    have hd := (abs_nonneg (x i₀)).trans (hbox i₀)
    rcases hd.eq_or_lt with heq | hpos
    · subst d
      have hx : x = fun _ ↦ 0 := funext fun i ↦ abs_nonpos_iff.mp (hbox i)
      simp [hx, realMean_const]
    · have h := realMean_mono fun i ↦ exp_le_chord hpos (hbox i)
      simpa only [realMean_add, realMean_mul_right, realMean_const, hmean, zero_mul, add_zero]
        using h

/-- Rewrite the half-angle distortion factor by a single exponential. -/
theorem tanh_half (d : ℝ) :
    Real.tanh (d / 2) = (Real.exp d - 1) / (Real.exp d + 1) := by
  have hd : Real.exp d = Real.exp (d / 2) * Real.exp (d / 2) := by
    rw [← Real.exp_add]; congr 1; ring
  rw [Real.tanh_eq, Real.exp_neg, hd]
  field_simp

/-- Bound the mean absolute deviation of unnormalized softmax weights by their mean. -/
private theorem exp_mean_abs_le (x : ι → ℝ) (d : ℝ) (hbox : ∀ i, |x i| ≤ d) :
    realMean (fun i ↦ |Real.exp (x i) - realMean (fun j ↦ Real.exp (x j))|) ≤
      2 * realMean (fun i ↦ Real.exp (x i)) * Real.tanh (d / 2) := by
  obtain ⟨i₀⟩ := ‹Nonempty ι›
  have hd := (abs_nonneg (x i₀)).trans (hbox i₀)
  rcases hd.eq_or_lt with heq | hd
  · subst d
    have hx : x = fun _ ↦ 0 := funext fun i ↦ abs_nonpos_iff.mp (hbox i)
    simp [hx, realMean_const]
  let y := fun i ↦ Real.exp (x i)
  let l := Real.exp (-d)
  let u := Real.exp d
  let μ := realMean y
  have hlu : l < u := Real.exp_lt_exp.mpr (by linarith)
  have hlu_one : l * u = 1 := by dsimp [l, u]; rw [← Real.exp_add]; simp
  have hlow (i : ι) : l ≤ y i := Real.exp_le_exp.mpr (abs_le.mp (hbox i)).1
  have hhigh (i : ι) : y i ≤ u := Real.exp_le_exp.mpr (abs_le.mp (hbox i)).2
  have hlμ : l ≤ μ := by simpa only [realMean_const] using realMean_mono hlow
  have hμu : μ ≤ u := by simpa only [realMean_const] using realMean_mono hhigh
  have chord (i : ι) :
      |y i - μ| * (u - l) ≤ (u - y i) * (μ - l) + (y i - l) * (u - μ) := by
    rcases le_total (y i) μ with h | h
    · rw [abs_of_nonpos (sub_nonpos.mpr h)]
      nlinarith [mul_nonneg (sub_nonneg.mpr (hlow i)) (sub_nonneg.mpr hμu)]
    · rw [abs_of_nonneg (sub_nonneg.mpr h)]
      nlinarith [mul_nonneg (sub_nonneg.mpr (hhigh i)) (sub_nonneg.mpr hlμ)]
  have hchord := realMean_mono chord
  simp only [realMean_add, realMean_mul_right, realMean_sub, realMean_const] at hchord
  change realMean (fun i ↦ |y i - μ|) * (u - l) ≤
    (u - μ) * (μ - l) + (μ - l) * (u - μ) at hchord
  have hratio : (u - 1) / (u + 1) * (u - l) = u + l - 2 := by
    have hu : 0 < u := Real.exp_pos d
    rw [div_mul_eq_mul_div, div_eq_iff (by positivity)]
    nlinarith [hlu_one]
  rw [tanh_half]
  change realMean (fun i ↦ |y i - μ|) ≤ 2 * μ * ((u - 1) / (u + 1))
  apply (mul_le_mul_iff_left₀ (sub_pos.mpr hlu)).mp
  apply hchord.trans
  rw [mul_assoc (2 * μ), hratio]
  nlinarith [sq_nonneg (μ - 1), hlu_one]

/-- Total variation from uniform for an arbitrary finite softmax with bounded logits,
expressed as the full ℓ¹ distance (twice total variation). -/
theorem softmax_uniform_l1 (x : ι → ℝ) (d : ℝ) (hbox : ∀ i, |x i| ≤ d) :
    ∑ i, |Real.exp (x i) / (∑ j, Real.exp (x j)) - (Fintype.card ι : ℝ)⁻¹| ≤
      2 * Real.tanh (d / 2) := by
  let y := fun i ↦ Real.exp (x i)
  let μ := realMean y
  have hn : 0 < (Fintype.card ι : ℝ) := by exact_mod_cast Fintype.card_pos
  have hy : 0 < ∑ i, y i := Finset.sum_pos (fun i _ ↦ Real.exp_pos (x i)) Finset.univ_nonempty
  have hpoint (i : ι) :
      |y i / (∑ j, y j) - (Fintype.card ι : ℝ)⁻¹| = |y i - μ| / (∑ j, y j) := by
    calc
      |y i / (∑ j, y j) - (Fintype.card ι : ℝ)⁻¹| = |(y i - μ) / (∑ j, y j)| := by
        congr 1
        dsimp [μ, realMean]
        field_simp
      _ = _ := by rw [abs_div, abs_of_pos hy]
  calc
    ∑ i, |y i / (∑ j, y j) - (Fintype.card ι : ℝ)⁻¹| =
        (∑ i, |y i - μ|) / (∑ j, y j) := by
          rw [Finset.sum_div]; exact Finset.sum_congr rfl (fun i _ ↦ hpoint i)
    _ ≤ 2 * Real.tanh (d / 2) := by
      have h := exp_mean_abs_le x d hbox
      change (∑ i, |y i - μ|) / (Fintype.card ι : ℝ) ≤
        2 * ((∑ j, y j) / (Fintype.card ι : ℝ)) * Real.tanh (d / 2) at h
      rw [div_le_iff₀ hn] at h
      rw [div_le_iff₀ hy]
      convert h using 1
      field_simp

end KVReads.RefineKV
