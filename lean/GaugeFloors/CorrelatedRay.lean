module

public import GaugeFloors.Stochastic.Law
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! An exact coupled optimum along the positive two-dimensional fixed-axis ray. -/

@[expose] public section

namespace GaugeFloors

open Stochastic FixedGridQuantization Matrix

private theorem nearest_zero_integer_lower_bound {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1 / 2)
    (z : ℤ) : t ^ 2 ≤ (t - (z : ℝ)) ^ 2 := by
  by_cases hz : z ≤ 0
  · have hz' : (z : ℝ) ≤ 0 := by exact_mod_cast hz
    exact pow_le_pow_left₀ ht (show t ≤ t - (z : ℝ) by linarith) 2
  · have hz₁ : (1 : ℝ) ≤ (z : ℝ) := by exact_mod_cast (show 1 ≤ z by omega)
    have hlt : t ≤ (z : ℝ) - t := by linarith
    have he : ((z : ℝ) - t) ^ 2 = (t - z) ^ 2 := by ring
    exact (pow_le_pow_left₀ ht hlt 2).trans_eq he

private theorem nearest_one_integer_lower_bound {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1 / 2)
    (z : ℤ) : t ^ 2 ≤ (1 - t - (z : ℝ)) ^ 2 := by
  have h := nearest_zero_integer_lower_bound ht ht' (1 - z)
  exact h.trans_eq (by push_cast; ring)

theorem ray_integer_loss_lower_bound {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1 / 2)
    (Z : Plane ℤ) : 4 * t ^ 2 ≤ matrixLoss (ray t) (Z.map (Int.cast : ℤ → ℝ)) := by
  simp only [matrixLoss, Fin.sum_univ_two, Matrix.map_apply]
  change 4 * t ^ 2 ≤
    ((1 - t - (Z 0 0 : ℝ)) ^ 2 + (t - (Z 0 1 : ℝ)) ^ 2) +
    ((t - (Z 1 0 : ℝ)) ^ 2 + (1 - t - (Z 1 1 : ℝ)) ^ 2)
  linarith [nearest_one_integer_lower_bound ht ht' (Z 0 0),
    nearest_zero_integer_lower_bound ht ht' (Z 0 1),
    nearest_zero_integer_lower_bound ht ht' (Z 1 0),
    nearest_one_integer_lower_bound ht ht' (Z 1 1)]

private theorem ray_identity_loss (t : ℝ) : matrixLoss (ray t) (1 : Plane ℝ) = 4 * t ^ 2 := by
  norm_num [matrixLoss, ray, Fin.sum_univ_two]
  ring

private theorem exists_mode {t : ℝ} (ht : 0 < t) (ht' : t < 1 / 2) :
    ∃ p : ℝ, 1 / 2 < p ∧ p < 1 ∧ 2 * p * (1 - p) = t := by
  let z := √(1 - 2 * t)
  have hn : 0 < 1 - 2 * t := by linarith
  have hz : 0 < z := Real.sqrt_pos.mpr hn
  have hz' : z < 1 :=
    (Real.sqrt_lt_sqrt hn.le (show 1 - 2 * t < 1 by linarith)).trans_eq Real.sqrt_one
  have hsq : z ^ 2 = 1 - 2 * t := Real.sq_sqrt hn.le
  refine ⟨(1 + z) / 2, by linarith, by linarith, ?_⟩
  nlinarith only [hsq]

private noncomputable def permutationMode (p : ℝ) : Plane ℝ := !![p, 1 - p; 1 - p, p]

private theorem permutationMode_square (p t : ℝ) (hpt : 2 * p * (1 - p) = t) :
    permutationMode p * permutationMode p = ray t := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [permutationMode, ray, Matrix.mul_apply, Fin.sum_univ_two] <;> nlinarith [hpt]

def permutationSwapCode : Plane ℤ := !![0,1;1,0]

theorem permutationSwapCode_sq : permutationSwapCode * permutationSwapCode = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [permutationSwapCode, Matrix.mul_apply, Fin.sum_univ_two]

/-- The same two-permutation law gives the coupled witness with a common draw
and the sharp identity-event witness with independent draws. -/
theorem ray_permutation_rounding {t : ℝ} (ht : 0 < t) (ht' : t < 1 / 2) :
    ∃ (p : ℝ) (X : Plane ℝ) (μ : Law (Fin 2)) (U : Rounding μ X),
      2*p*(1-p) = t ∧ X*X = ray t ∧ μ.mass 0 = p ∧ μ.mass 1 = 1-p ∧
        U.code 0 = 1 ∧ U.code 1 = permutationSwapCode := by
  obtain ⟨p, hp, hp', hpt⟩ := exists_mode ht ht'
  let X := permutationMode p
  have hXY : X * X = ray t := permutationMode_square p t hpt
  let μ : Law (Fin 2) :=
    { mass := ![p, 1 - p]
      nonneg := by intro a; fin_cases a <;> simp <;> linarith
      total := by simp [Fin.sum_univ_two] }
  let codes : Fin 2 → Plane ℤ := ![1, permutationSwapCode]
  have hclip (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1) : clip x = x :=
    by simp [clip, max_eq_right (by linarith : (-1 : ℝ) ≤ x), min_eq_right h1]
  let U : Rounding μ X :=
    { code := codes
      adjacent := by
        intro a i j
        fin_cases a <;> fin_cases i <;> fin_cases j <;>
          norm_num [codes, X, permutationMode, permutationSwapCode, Adjacent] <;> linarith
      marginal := by
        intro i j
        fin_cases i <;> fin_cases j <;>
          simp [μ, codes, X, permutationMode, permutationSwapCode, Law.expect, Fin.sum_univ_two] <;>
          exact (hclip _ (by linarith) (by linarith)).symm }
  exact ⟨p, X, μ, U, hpt, hXY, rfl, rfl, rfl, rfl⟩

private theorem coupled_ray_witness {t : ℝ} (ht : 0 < t) (ht' : t < 1 / 2) :
    4 * t ^ 2 ∈ CoupledValues (ray t) := by
  obtain ⟨_, X, μ, U, _, hXY, _, _, hU0, hU1⟩ := ray_permutation_rounding ht ht'
  have hcode (a : Fin 2) : U.code a * U.code a = 1 := by
    fin_cases a
    · change U.code 0 * U.code 0 = _
      rw [hU0, mul_one]
    · change U.code 1 * U.code 1 = _
      rw [hU1, permutationSwapCode_sq]
  refine ⟨X, X, hXY, Fin 2, inferInstance, μ, U, U, ?_⟩
  unfold coupledRisk
  have hy (a : Fin 2) : cost (ray t) (U.code a) (U.code a) = 4 * t ^ 2 := by
    change matrixLoss (ray t) ((U.code a * U.code a).map (Int.cast : ℤ → ℝ)) = _
    rw [hcode]
    have he : (1 : Plane ℤ).map (Int.cast : ℤ → ℝ) = 1 := by
      ext i j
      fin_cases i <;> fin_cases j <;> norm_num
    rw [he, ray_identity_loss]
  simp_rw [hy]
  exact μ.expect_const _

/-- The global coupled risk minimum over every exact real factorization is the
integer alphabet floor, attained by the two fully dependent permutation modes. -/
theorem correlated_ray_exact_minimum {t : ℝ} (ht : 0 < t) (ht' : t < 1 / 2) :
    IsLeast (CoupledValues (ray t)) (4 * t ^ 2) := by
  refine ⟨coupled_ray_witness ht ht', ?_⟩
  rintro r ⟨X, Y, _, Ω, _, μ, U, V, rfl⟩
  rw [← μ.expect_const (4 * t ^ 2)]
  exact μ.expect_mono fun a ↦ ray_integer_loss_lower_bound ht.le ht'.le (U.code a * V.code a)

private theorem ternary_exists_integer_matrix (M : Plane ℝ) (hM : TernaryMatrix M) :
    ∃ U : Plane ℤ, U.map (Int.cast : ℤ → ℝ) = M := by
  have h (i j : Fin 2) : ∃ z : ℤ, (z : ℝ) = M i j := by
    rcases hM i j with h | h | h
    · exact ⟨-1, by simpa using h.symm⟩
    · exact ⟨0, by simpa using h.symm⟩
    · exact ⟨1, by simpa using h.symm⟩
  choose U hU using h
  exact ⟨Matrix.of U, Matrix.ext hU⟩

private theorem ray_alphabet_lower_bound {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1 / 2)
    (Z : Plane ℝ) (hZ : ProductAlphabet (k := Fin 2) Z) :
    4 * t ^ 2 ≤ matrixLoss (ray t) Z := by
  obtain ⟨U, V, hU, hV, rfl⟩ := hZ
  obtain ⟨A, rfl⟩ := ternary_exists_integer_matrix U hU
  obtain ⟨B, rfl⟩ := ternary_exists_integer_matrix V hV
  have he : (A * B).map (Int.cast : ℤ → ℝ) =
      A.map (Int.cast : ℤ → ℝ) * B.map (Int.cast : ℤ → ℝ) := Matrix.map_mul (f := Int.castRingHom ℝ)
  rw [← he]
  exact ray_integer_loss_lower_bound ht ht' _

/-- On the same fixed-axis ray, deterministic nearest rounding and the full
algebraic alphabet also attain the value of the correlated optimum. -/
theorem ray_deterministic_exact_minimum {t : ℝ} (ht : 0 < t) (ht' : t < 1 / 2) :
    IsLeast {r : ℝ | ∃ Z, Attainable (ray t) Z ∧ matrixLoss (ray t) Z = r} (4 * t ^ 2) ∧
    IsLeast {r : ℝ | ∃ Z, ProductAlphabet (k := Fin 2) Z ∧ matrixLoss (ray t) Z = r} (4 * t ^ 2) := by
  obtain ⟨p, hp, hp', hpt⟩ := exists_mode ht ht'
  let X := permutationMode p
  have hX : roundMatrix X = 1 := by
    have hoff : ternary (1 - p) = 0 :=
      (ternary_eq_zero_iff _).mpr ⟨by linarith, by linarith⟩
    have hdiag : ternary p = 1 := (ternary_eq_one_iff _).mpr hp
    ext i j
    fin_cases i <;> fin_cases j <;> simp [X, permutationMode, hdiag, hoff]
  have hatt : Attainable (ray t) 1 :=
    ⟨X, X, permutationMode_square p t hpt, by simp [hX]⟩
  refine ⟨⟨⟨1, hatt, ray_identity_loss t⟩, ?_⟩,
    ⟨⟨1, attainable_mem_alphabet hatt, ray_identity_loss t⟩, ?_⟩⟩
  · rintro r ⟨Z, hZ, rfl⟩
    exact ray_alphabet_lower_bound ht.le ht'.le Z (attainable_mem_alphabet hZ)
  · rintro r ⟨Z, hZ, rfl⟩
    exact ray_alphabet_lower_bound ht.le ht'.le Z hZ

end GaugeFloors
