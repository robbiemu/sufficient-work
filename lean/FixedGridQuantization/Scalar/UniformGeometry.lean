module

public import FixedGridQuantization.Scalar.Basic
import Mathlib.Algebra.Order.Round
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Geometry of a finite alphabet containing a full coarse grid, with a sharp gap at the top. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

/-- Differences of consecutive distinct alphabet elements, using the order on real values. -/
def consecutiveGaps (S : Set ℝ) : Set ℝ :=
  {w | ∃ x ∈ S, ∃ y ∈ S, x < y ∧ (∀ z ∈ S, z ≤ x ∨ y ≤ z) ∧ y - x = w}

structure UniformEnvelope (S : Set ℝ) (step : ℝ) (N : ℤ) : Prop where
  step_pos : 0 < step
  count_pos : 0 < N
  grid_mem : ∀ j : ℤ, -N ≤ j → j ≤ N → step * j ∈ S
  bounded : ∀ z ∈ S, |z| ≤ step * N
  top_gap : ∀ z ∈ S, z ≤ step * N - step ∨ z = step * N

variable {S : Set ℝ} {d : ℝ} {N : ℤ}

private theorem midpoint_distance {x y : ℝ} (hx : x ∈ S) (hxy : x < y)
    (h : ∀ z ∈ S, z ≤ x ∨ y ≤ z) :
    Metric.infDist ((x + y) / 2) S = (y - x) / 2 := by
  apply le_antisymm
  · calc
      _ ≤ dist ((x + y) / 2) x := Metric.infDist_le_dist_of_mem hx
      _ = _ := by rw [Real.dist_eq, abs_of_nonneg (by linarith)]; ring
  · apply (Metric.le_infDist ⟨x, hx⟩).mpr
    intro z hz
    rcases h z hz with hz' | hz'
    · rw [Real.dist_eq, abs_of_nonneg (by linarith)]; linarith
    · rw [Real.dist_eq, abs_of_nonpos (by linarith)]; linarith

private theorem top_endpoints (E : UniformEnvelope S d N) :
    d * N - d ∈ S ∧ d * N ∈ S ∧ d * N - d < d * N ∧
      ∀ z ∈ S, z ≤ d * N - d ∨ d * N ≤ z := by
  have hn := E.count_pos
  have hlast := E.grid_mem (N - 1) (by omega) (by omega)
  rw [Int.cast_sub, Int.cast_one, mul_sub, mul_one] at hlast
  exact ⟨hlast, E.grid_mem N (by omega) le_rfl, sub_lt_self _ E.step_pos,
    fun z hz => (E.top_gap z hz).imp_right Eq.ge⟩

private theorem mid_in_range {x y R : ℝ} (hx : |x| ≤ R) (hy : |y| ≤ R) :
    |(x + y) / 2| ≤ R := by
  obtain ⟨hx₁, hx₂⟩ := abs_le.mp hx
  obtain ⟨hy₁, hy₂⟩ := abs_le.mp hy
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- A nearest multiple of the coarse step in the full range is within half a step. -/
theorem UniformEnvelope.in_range (E : UniformEnvelope S d N) {c : ℝ} (hc : |c| ≤ d * N) :
    Metric.infDist c S ≤ d / 2 := by
  have hd := E.step_pos
  let q := round (c / d)
  have hq : |c / d - q| ≤ 1 / 2 := abs_sub_round (c / d)
  have hx := abs_le.mp hc
  have hlo : -(N : ℝ) ≤ c / d := (le_div_iff₀ hd).mpr (by linarith [hx.1])
  have hhi : c / d ≤ (N : ℝ) := (div_le_iff₀ hd).mpr (by linarith [hx.2])
  have hmin : -N ≤ q := by
    by_contra! hf
    have hj : (q : ℝ) ≤ -(N : ℝ) - 1 := by exact_mod_cast (show q ≤ -N - 1 by omega)
    linarith [(abs_le.mp hq).2]
  have hmax : q ≤ N := by
    by_contra! hf
    have hj : (N : ℝ) + 1 ≤ (q : ℝ) := by exact_mod_cast (show N + 1 ≤ q by omega)
    linarith [(abs_le.mp hq).1]
  calc
    _ ≤ dist c (d * q) := Metric.infDist_le_dist_of_mem (E.grid_mem q hmin hmax)
    _ = d * |c / d - q| := by
      rw [Real.dist_eq, show c - d * q = d * (c / d - q) by field_simp,
        abs_mul, abs_of_pos hd]
    _ ≤ d * (1 / 2) := mul_le_mul_of_nonneg_left hq hd.le
    _ = _ := by ring

theorem UniformEnvelope.largest_gap (E : UniformEnvelope S d N) :
    IsGreatest (consecutiveGaps S) d := by
  obtain ⟨hl, hr, hlt, hgap⟩ := top_endpoints E
  refine ⟨⟨_, hl, _, hr, hlt, hgap, by ring⟩, ?_⟩
  rintro _ ⟨x, hx, y, hy, hxy, hedge, rfl⟩
  have hb := E.in_range (mid_in_range (E.bounded x hx) (E.bounded y hy))
  rw [midpoint_distance hx hxy hedge] at hb
  linarith

theorem UniformEnvelope.worst_in_range (E : UniformEnvelope S d N) :
    IsGreatest ((fun c => Metric.infDist c S ^ 2) '' {c | |c| ≤ d * N}) ((d / 2) ^ 2) := by
  obtain ⟨hl, hr, hlt, hgap⟩ := top_endpoints E
  refine ⟨⟨_, mid_in_range (E.bounded _ hl) (E.bounded _ hr), ?_⟩, ?_⟩
  · dsimp only
    rw [midpoint_distance hl hlt hgap]
    ring
  · rintro _ ⟨c, hc, rfl⟩
    exact pow_le_pow_left₀ Metric.infDist_nonneg (E.in_range hc) 2

theorem UniformEnvelope.outside (E : UniformEnvelope S d N) {c : ℝ}
    (hc : d * N < |c|) : Metric.infDist c S = |c| - d * N := by
  let R := d * N
  have hn := E.count_pos
  have hp : R ∈ S := E.grid_mem N (by omega) le_rfl
  have hm : -R ∈ S := by simpa [R] using E.grid_mem (-N) le_rfl (by omega)
  have hne : S.Nonempty := ⟨R, hp⟩
  by_cases hpos : 0 ≤ c
  · rw [abs_of_nonneg hpos] at hc ⊢
    refine le_antisymm ?_ ((Metric.le_infDist hne).mpr ?_)
    · simpa only [Real.dist_eq, abs_of_nonneg (sub_nonneg.mpr hc.le), R] using
        (Metric.infDist_le_dist_of_mem (x := c) hp)
    · intro z hz
      have hz' := (abs_le.mp (E.bounded z hz)).2
      rw [Real.dist_eq, abs_of_nonneg (by linarith)]
      linarith
  · rw [abs_of_neg (lt_of_not_ge hpos)] at hc ⊢
    refine le_antisymm ?_ ((Metric.le_infDist hne).mpr ?_)
    · calc
        _ ≤ dist c (-R) := Metric.infDist_le_dist_of_mem hm
        _ = _ := by dsimp [R]; rw [Real.dist_eq, abs_of_nonpos (by linarith)]; ring
    · intro z hz
      have hz' := (abs_le.mp (E.bounded z hz)).1
      rw [Real.dist_eq, abs_of_nonpos (by linarith)]
      linarith

end FixedGridQuantization.Scalar
