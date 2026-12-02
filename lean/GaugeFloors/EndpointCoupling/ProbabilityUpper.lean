module

public import GaugeFloors.EndpointCoupling.MatrixEvents
public import GaugeFloors.EndpointCoupling.Balance
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Bounds on reaching the saturated product with prescribed clipped marginals. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors.EndpointCoupling

open Stochastic FixedGridQuantization

variable {n Ω Λ : Type*} [Fintype n] [Fintype Ω] [Fintype Λ]

noncomputable def maximumWeight [DecidableEq n] (U V : Matrix n n ℤ) : ℝ :=
  if U * V = maximumCode then 1 else 0

noncomputable def maximumProbability [DecidableEq n] {μ : Law Ω} {X Y : Matrix n n ℝ}
    (U : Rounding μ X) (V : Rounding μ Y) : ℝ :=
  μ.expect (fun a ↦ maximumWeight (U.code a) (V.code a))

omit [Fintype n] in
theorem expected_abs_code {μ : Law Ω} {X : Matrix n n ℝ} (U : Rounding μ X)
    (i j : n) : μ.expect (fun a ↦ |(U.code a i j : ℝ)|) = min 1 |X i j| := by
  by_cases hx : 0 ≤ X i j
  · have h (a : Ω) : 0 ≤ U.code a i j := by
      rcases U.adjacent a i j with he | he | he
      · simp [he]
      · simp [he.1]
      · exact (not_lt_of_ge hx he.2).elim
    have hc (a : Ω) : |(U.code a i j : ℝ)| = (U.code a i j : ℝ) :=
      abs_of_nonneg (by exact_mod_cast h a)
    simp only [hc, U.marginal, abs_of_nonneg hx, clip,
      max_eq_right (le_trans (by norm_num : (-1 : ℝ) ≤ 0) hx)]
  · have hx' : X i j < 0 := lt_of_not_ge hx
    have h (a : Ω) : U.code a i j ≤ 0 := by
      rcases U.adjacent a i j with he | he | he
      · simp [he]
      · exact (not_lt_of_ge hx'.le he.2).elim
      · simp [he.1]
    have hc (a : Ω) : |(U.code a i j : ℝ)| = -(U.code a i j : ℝ) :=
      abs_of_nonpos (by exact_mod_cast h a)
    calc
      _ = μ.expect (fun a ↦ (-1 : ℝ) * (U.code a i j : ℝ)) := by
        congr 1
        funext a
        rw [hc, neg_one_mul]
      _ = -(clip (X i j)) := by rw [μ.expect_smul, U.marginal, neg_one_mul]
      _ = _ := by
        rw [clip, min_eq_right (max_le (by norm_num) (hx'.le.trans (by norm_num))), abs_of_neg hx']
        by_cases h₁ : -1 ≤ X i j
        · rw [max_eq_right h₁, min_eq_right (by linarith)]
        · rw [max_eq_left (le_of_not_ge h₁), min_eq_left (by linarith [lt_of_not_ge h₁])]
          norm_num


omit [Fintype n] in
private theorem abs_product_of_saturated_atom {μ : Law Ω} {ν : Law Λ} {X Y : Matrix n n ℝ}
    (U : Rounding μ X) (V : Rounding ν Y) (a : Ω) (b : Λ) {s : n → ℤ}
    (hs : ∀ j, s j = -1 ∨ s j = 1) (hu : ∀ i j, U.code a i j = s j)
    (hv : ∀ j l, V.code b j l = s j) (i j l : n) :
    0 < |X i j| ∧ 0 < |Y j l| ∧ |X i j| * |Y j l| = X i j * Y j l := by
  obtain h | h := hs j
  · have signs {x : ℝ} {c : ℤ} (hc : c = -1) (ha : Adjacent x c) : x < 0 := by
      simpa [Adjacent, hc] using ha
    have hx := signs ((hu i j).trans h) (U.adjacent a i j)
    have hy := signs ((hv j l).trans h) (V.adjacent b j l)
    rw [abs_of_neg hx, abs_of_neg hy, neg_mul_neg]
    exact ⟨neg_pos.mpr hx, neg_pos.mpr hy, rfl⟩
  · have signs {x : ℝ} {c : ℤ} (hc : c = 1) (ha : Adjacent x c) : 0 < x := by
      simpa [Adjacent, hc] using ha
    have hx := signs ((hu i j).trans h) (U.adjacent a i j)
    have hy := signs ((hv j l).trans h) (V.adjacent b j l)
    simp [abs_of_pos hx, abs_of_pos hy, hx, hy]

private theorem positive_factors_of_saturated_atom [Nonempty n] [DecidableEq n] {μ : Law Ω} {ν : Law Λ}
    {X Y : Matrix n n ℝ} (U : Rounding μ X) (V : Rounding ν Y)
    (a : Ω) (b : Λ) (ha : U.code a * V.code b = maximumCode) :
    ∃ P Q : Matrix n n ℝ, P * Q = X * Y ∧
      (∀ i j, P i j = |X i j|) ∧ (∀ j l, Q j l = |Y j l|) ∧ Above P 0 ∧ Above Q 0 := by
  let anchor := Classical.arbitrary n
  obtain ⟨s, hs, hu, hv⟩ := saturation_forces_channelSigns
    (roundedCode_ternary U a) (roundedCode_ternary V b) ha anchor
  let term := abs_product_of_saturated_atom U V a b hs hu hv
  refine ⟨X.map abs, Y.map abs, ?_, fun _ _ ↦ rfl, fun _ _ ↦ rfl,
    fun i j ↦ (term i j anchor).1, fun j l ↦ (term anchor j l).2.1⟩
  ext i l
  simp only [Matrix.mul_apply, Matrix.map_apply]
  exact Finset.sum_congr rfl fun j _ ↦ (term i j l).2.2

private theorem maximumWeight_range [DecidableEq n] (U V : Matrix n n ℤ) :
    0 ≤ maximumWeight U V ∧ maximumWeight U V ≤ 1 := by
  unfold maximumWeight
  split <;> norm_num

private theorem weighted_abs_lower [DecidableEq n] {μ : Law Ω} {ν : Law Λ} {X Y : Matrix n n ℝ}
    (U : Rounding μ X) (V : Rounding ν Y) (a : Ω) (b : Λ) (i j l : n) :
    maximumWeight (U.code a) (V.code b) ≤ |(U.code a i j : ℝ)| ∧
      maximumWeight (U.code a) (V.code b) ≤ |(V.code b j l : ℝ)| := by
  by_cases ha : U.code a * V.code b = maximumCode
  · have hn := saturation_forces_channelProducts (roundedCode_ternary U a)
      (roundedCode_ternary V b) ha i j l
    have hcast {c d : ℤ} (he : c * d = 1) (hc : c = -1 ∨ c = 0 ∨ c = 1) :
        |(c : ℝ)| = 1 := by
      rcases hc with hc | hc | hc
      · norm_num [hc]
      · simp [hc] at he
      · norm_num [hc]
    have hn' : V.code b j l * U.code a i j = 1 := by rw [mul_comm, hn]
    simp [maximumWeight, ha, hcast hn (roundedCode_ternary U a i j),
      hcast hn' (roundedCode_ternary V b j l)]
  · simp [maximumWeight, ha, abs_nonneg]

private theorem probability_bounds [DecidableEq n] {μ : Law Ω} {X Y : Matrix n n ℝ}
    (U : Rounding μ X) (V : Rounding μ Y) :
    0 ≤ maximumProbability U V ∧ maximumProbability U V ≤ 1 := by
  have h0 := μ.expect_mono (fun a ↦ (maximumWeight_range (U.code a) (V.code a)).1)
  have h1 := μ.expect_mono (fun a ↦ (maximumWeight_range (U.code a) (V.code a)).2)
  rw [μ.expect_const] at h0 h1
  exact ⟨h0, h1⟩

/-- For every exact refactorization and every adjacent-marginal coupling, the chance
of the maximum product is bounded by the largest positive channel floor. -/
theorem maximumProbability_upper [Nonempty n] [DecidableEq n] {μ : Law Ω}
    {X Y : Matrix n n ℝ} (U : Rounding μ X) (V : Rounding μ Y)
    {t : ℝ} (ht : IsGreatest {z | FeasiblePositiveFloor (X * Y) z} t) :
    maximumProbability U V ≤ min 1 (√t) := by
  refine le_min (probability_bounds U V).2 ?_
  by_cases hex : ∃ a, U.code a * V.code a = maximumCode
  · obtain ⟨a, ha⟩ := hex
    obtain ⟨P, Q, hPQ, hP, hQ, hp, hq⟩ := positive_factors_of_saturated_atom U V a a ha
    let p := maximumProbability U V
    have hp0 : 0 ≤ p := (probability_bounds U V).1
    have hfeas : FeasiblePositiveFloor (X * Y) (p^2) := by
      refine ⟨P, Q, hPQ, hp, hq, fun i j l ↦ ?_⟩
      have hpu := μ.expect_mono (fun b ↦ (weighted_abs_lower U V b b i j l).1)
      have hpv := μ.expect_mono (fun b ↦ (weighted_abs_lower U V b b i j l).2)
      rw [expected_abs_code U i j] at hpu
      rw [expected_abs_code V j l] at hpv
      have hpx : p ≤ P i j := hpu.trans ((min_le_right _ _).trans_eq (hP i j).symm)
      have hpy : p ≤ Q j l := hpv.trans ((min_le_right _ _).trans_eq (hQ j l).symm)
      rw [pow_two]
      exact mul_le_mul hpx hpy hp0 (hp i j).le
    have hle : p ^ 2 ≤ t := ht.2 hfeas
    exact (Real.sqrt_sq hp0).symm.trans_le (Real.sqrt_le_sqrt hle)
  · have hz : maximumProbability U V = 0 := by
      simp [maximumProbability, maximumWeight, fun a ↦ not_exists.mp hex a, μ.expect_const]
    rw [hz]
    exact Real.sqrt_nonneg _

/-- Product law for the two factor matrices, allowing dependence within either factor. -/
noncomputable def independentMaximumProbability [DecidableEq n] {μ : Law Ω} {ν : Law Λ}
    {X Y : Matrix n n ℝ} (U : Rounding μ X) (V : Rounding ν Y) : ℝ :=
  μ.expect (fun a ↦ ν.expect (fun b ↦ maximumWeight (U.code a) (V.code b)))

/-- Independence of the two factor matrices already implies the stronger event bound.
Full coefficient independence, as in the manuscript, is a special case. -/
theorem independentMaximumProbability_upper [Nonempty n] [DecidableEq n] {μ : Law Ω} {ν : Law Λ}
    {X Y : Matrix n n ℝ} (U : Rounding μ X) (V : Rounding ν Y)
    {t : ℝ} (ht : 0 ≤ t) (hf : IsGreatest {z | FeasiblePositiveFloor (X * Y) z} t) :
    independentMaximumProbability U V ≤ min 1 t := by
  let p := independentMaximumProbability U V
  have hp1 : p ≤ 1 := by
    rw [← μ.expect_const 1]
    apply μ.expect_mono
    intro a
    rw [← ν.expect_const 1]
    exact ν.expect_mono fun b ↦ (maximumWeight_range (U.code a) (V.code b)).2
  refine le_min hp1 ?_
  by_cases hex : ∃ a b, U.code a * V.code b = maximumCode
  · obtain ⟨a, b, hab⟩ := hex
    obtain ⟨P, Q, hPQ, hP, hQ, hp, hq⟩ := positive_factors_of_saturated_atom U V a b hab
    refine hf.2 ⟨P, Q, hPQ, hp, hq, fun i j l ↦ ?_⟩
    have bound (a : Ω) (b : Λ) :
        maximumWeight (U.code a) (V.code b) ≤ |(U.code a i j : ℝ)| * |(V.code b j l : ℝ)| := by
      have hw := weighted_abs_lower U V a b i j l
      calc
        _ = maximumWeight (U.code a) (V.code b) * maximumWeight (U.code a) (V.code b) := by
          unfold maximumWeight
          split <;> norm_num
        _ ≤ _ := mul_le_mul hw.1 hw.2 (maximumWeight_range (U.code a) (V.code b)).1 (abs_nonneg _)
    calc
      p ≤ μ.expect (fun a ↦ ν.expect (fun b ↦ |(U.code a i j : ℝ)| * |(V.code b j l : ℝ)|)) :=
        μ.expect_mono (fun a ↦ ν.expect_mono (bound a))
      _ = (min 1 |X i j|) * (min 1 |Y j l|) := by
        calc
          _ = μ.expect (fun a ↦ (min 1 |Y j l|) * |(U.code a i j : ℝ)|) := by
            simp only [ν.expect_smul, expected_abs_code V j l]
            congr 1
            funext a
            rw [mul_comm]
          _ = _ := by rw [μ.expect_smul, expected_abs_code U i j, mul_comm]
      _ ≤ P i j * Q j l := by
        rw [hP, hQ]
        exact mul_le_mul (min_le_right _ _) (min_le_right _ _)
          (le_min zero_le_one (abs_nonneg _)) (abs_nonneg _)
  · have hz : p = 0 := by
      simp [p, independentMaximumProbability, maximumWeight,
        fun a b ↦ not_exists.mp (not_exists.mp hex a) b, μ.expect_const, ν.expect_const]
    change p ≤ t
    rw [hz]
    exact ht

end GaugeFloors.EndpointCoupling
