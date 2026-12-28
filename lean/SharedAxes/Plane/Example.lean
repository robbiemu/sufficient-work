module

public import SharedAxes.Plane.Mixture
public import SharedAxes.Gap.Sharp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The opening example has two unit columns meeting at π/4. The problem
with equal errors selects the midpoint in the angle parameter or the mode
weight. These two different midpoints give the two stated exact costs. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Matrix Finset Real

variable {m n k : ℕ}

open Set

theorem equal_minimum {R : ℝ → ℝ → Prop} {f : ℝ → ℝ} {w : ℝ}
    (h : Frontier R f f w) : IsLeast {r | R r r} (f (w/2)) := by
  have hm : w/2 ∈ Icc 0 w := ⟨by linarith [h.width], by linarith [h.width]⟩
  constructor
  · have e := h.attain _ hm
    rwa [show w-w/2 = w/2 by ring] at e
  · intro r hr
    obtain ⟨x,hx,hl,hr'⟩ := h.dominate r r hr
    rcases le_total (w/2) x with h₁|h₁
    · exact (h.right.monotoneOn hm hx h₁).trans hr'
    · exact (h.left.monotoneOn hm (other_angle hx) (by linarith)).trans hl

namespace Example

open SharedAxes.Gap.Example

private def turn : Axes 2 :=
  ⟨!![√2/2, -(√2/2); √2/2, √2/2], by
    apply (mem_orthogonalGroup_iff _ _).mpr
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num [Matrix.mul_apply, Fin.sum_univ_two, Matrix.one_apply] <;>
      nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]⟩

private def plane :
    Frame ((1 : Matrix (Fin 2) (Fin 2) ℝ) * first) ((1 : Matrix (Fin 2) (Fin 2) ℝ) * second) where
  U := 1
  iso := by simp
  first := by simp
  second := by simp
  span := by
    intro E h₁ h₂
    rw [Matrix.one_mul] at h₁ h₂
    have h (i : Fin 2) : E i 0 = if i = 0 then 1 else 0 := by
      simpa [Matrix.mul_apply, Fin.sum_univ_two,second] using congrFun (congrFun h₂ i) 0
    have u (i : Fin 2) : E i 0 + E i 1 = 1 := by
      have e : (E i 0 + E i 1) * (√2/2) = 1 * (√2/2) := by
        simpa [add_mul,Matrix.mul_apply,Fin.sum_univ_two,first] using congrFun (congrFun h₁ i) 0
      exact mul_right_cancel₀ (by positivity) e
    rw [Matrix.mul_one]
    ext i j
    specialize u i
    rw [h] at u
    fin_cases i <;> fin_cases j <;> norm_num [Matrix.one_apply,h] at * <;> linarith

private def one :
    Spectrum (plane.Uᵀ * ((1 : Matrix (Fin 2) (Fin 2) ℝ) * first)) where
  axes := turn
  a := 1
  b := 0
  nonneg := le_rfl
  ordered := zero_le_one
  eq := by
    simp only [plane,transpose_one,Matrix.one_mul]
    have h : turn.valᵀ * first = second := by
      ext i j
      fin_cases i <;> fin_cases j <;>
        norm_num [turn,first,second,Matrix.mul_apply,Fin.sum_univ_two]
      nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
    rw [← gram_left_axes,h]
    ext i j
    fin_cases i <;> fin_cases j <;> norm_num [gram,second,Matrix.mul_apply,diagonal_apply]

private def two :
    Spectrum (plane.Uᵀ * ((1 : Matrix (Fin 2) (Fin 2) ℝ) * second)) where
  axes := 1
  a := 1
  b := 0
  nonneg := le_rfl
  ordered := zero_le_one
  eq := by
    simp only [plane,transpose_one,Matrix.one_mul]
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num [gram,second,inBasis,Matrix.mul_apply,diagonal_apply]

private theorem separation : gap one.axes two.axes = π/4 := by
  have he : angle one.axes two.axes = π/4 := by
    change arccos |(turn.valᵀ * (1 : Matrix (Fin 2) (Fin 2) ℝ)) 0 0| = π/4
    rw [Matrix.mul_one]
    change arccos |√2/2| = π/4
    rw [abs_of_nonneg (by positivity),← cos_pi_div_four,arccos_cos (by positivity)
      (by linarith [pi_pos])]
  rw [gap,he,show π/2-π/4 = π/4 by ring,min_self]


theorem unit_cost {x : ℝ} (hx : x ∈ Icc 0 (π/4)) : d 1 0 x = cos x + sin x - 1 := by
  have hc := Cost.cos_pos hx
  have he : c 1 0 x = cos x := by simp [c,sqrt_sq hc.le]
  simp [d,fee,he,hc.ne']

/-- Both values use the same input pair and the same two-bit field format. -/
theorem equal_errors :
    IsLeast {r | Fixed (1 : Matrix (Fin 2) (Fin 2) ℝ) first second r r}
      (cos (π/8) + sin (π/8) - 1) ∧
    IsLeast {r | Mixed (1 : Matrix (Fin 2) (Fin 2) ℝ) first second r r} ((√2 - 1)/2) := by
  have hB : Contraction ((1 : Matrix (Fin 2) (Fin 2) ℝ) * first) := by
    simpa using (Gap.unit_line _ first_unit).1
  have hD : Contraction ((1 : Matrix (Fin 2) (Fin 2) ℝ) * second) := by
    simpa using (Gap.unit_line _ second_unit).1
  have curve := fixed_frontier hB hD plane one two (by exact zero_lt_one) (by exact zero_lt_one)
  rw [separation] at curve
  change Frontier _ (d 1 0) (d 1 0) (π/4) at curve
  have hc := d_concave (le_refl (0:ℝ)) zero_lt_one
  have fixed := equal_minimum curve
  have mixed := equal_minimum (mixed_frontier curve (by positivity) hc hc)
  have hx : π/8 ∈ Icc 0 (π/4) := ⟨by positivity, by linarith [pi_pos]⟩
  rw [show π/4/2 = π/8 by ring,unit_cost hx] at fixed
  have hq : π/4 ∈ Icc 0 (π/4) := ⟨by positivity,le_rfl⟩
  have hl : line (d 1 0) (π/4) (1/2) = (√2 - 1)/2 := by
    rw [line, d_zero le_rfl zero_lt_one, unit_cost hq, cos_pi_div_four, sin_pi_div_four]
    ring
  rw [hl] at mixed
  exact ⟨fixed,mixed⟩

end Example

end SharedAxes.Plane
