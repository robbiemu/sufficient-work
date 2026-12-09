module

public import Mathlib.Probability.Distributions.Binomial
public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.Data.Nat.Log

/-! The length-scaled grid and funded original-row budget. -/

@[expose] public section

open scoped ProbabilityTheory unitInterval
open MeasureTheory

namespace KVReads.SharedMarks.ChargedGrid

def gridExponent (n K : ℕ) : ℕ := Nat.log 2 (n / K)

theorem gridExponent_spec {n K : ℕ} (hK : 0 < K) (hn : K ≤ n) :
    K * 2 ^ gridExponent n K ≤ n ∧ n < K * 2 ^ (gridExponent n K + 1) := by
  have hq : 0 < n / K := Nat.div_pos hn hK
  constructor
  · have hpow : 2 ^ gridExponent n K ≤ n / K := Nat.pow_log_le_self 2 hq.ne'
    simpa only [Nat.mul_comm] using (Nat.le_div_iff_mul_le hK).mp hpow
  · have hpow : n / K < 2 ^ (gridExponent n K + 1) :=
      Nat.lt_pow_succ_log_self (by decide) (n / K)
    simpa only [Nat.mul_comm] using (Nat.div_lt_iff_lt_mul hK).mp hpow

def cutoff (n K J j : ℕ) : ℚ := 1 / 2 ^ (gridExponent n K + (J - 1 - j))

noncomputable def terminal (n K : ℕ) : I :=
  ⟨1 / (2 : ℝ) ^ gridExponent n K, by positivity,
    (div_le_one (by positivity)).2 (one_le_pow₀ (by norm_num))⟩

@[simp] theorem terminal_val (n K : ℕ) :
    (terminal n K : ℝ) = 1 / (2 : ℝ)^gridExponent n K := rfl

theorem terminal_bounds {n K : ℕ} (hK : 0 < K) (hn : K ≤ n) :
    (K : ℝ) ≤ n * (terminal n K : ℝ) ∧ n * (terminal n K : ℝ) < 2 * K := by
  have bounds := gridExponent_spec hK hn
  have hpos : (0 : ℝ) < 2 ^ gridExponent n K := by positivity
  have hlo : (K : ℝ) * 2 ^ gridExponent n K ≤ n := by exact_mod_cast bounds.1
  have hhi : (n : ℝ) < (K : ℝ) * 2 ^ (gridExponent n K + 1) := by
    exact_mod_cast bounds.2
  constructor
  · simp only [terminal_val, mul_one_div]
    exact (le_div_iff₀ hpos).2 hlo
  · simp only [terminal_val, mul_one_div]
    apply (div_lt_iff₀ hpos).2
    rw [pow_succ] at hhi
    nlinarith only [hhi]

def addressWidth (n : ℕ) : ℕ := Nat.clog 2 (n + 1)

def addressCap (n K : ℕ) : ℕ := 4*K + 3*addressWidth n

theorem addressWidth_spec (n : ℕ) : n + 1 ≤ 2 ^ addressWidth n :=
  Nat.le_pow_clog (by decide) (n + 1)

theorem binomial_exponential_moment (m : ℕ) (p : I) :
    ∫ x, (2 : ℝ)^x ∂Bin(m, p) = (1 + (p : ℝ))^m := by
  rw [ProbabilityTheory.integral_binomial, ← m.range_succ_eq_Iic]
  calc
    _ = ∑ k ∈ Finset.range (m + 1), (2 * (p : ℝ)) ^ k *
          (1 - (p : ℝ)) ^ (m - k) * (m.choose k : ℝ) := by
      apply Finset.sum_congr rfl
      intro k _
      rw [smul_eq_mul, mul_pow]
      ring
    _ = (2 * (p : ℝ) + (1 - (p : ℝ))) ^ m := (add_pow _ _ _).symm
    _ = (1 + (p : ℝ)) ^ m := by
      congr 1
      ring

theorem cap_probability (m n K : ℕ) (p : I) (hm : (m : ℝ) * (p : ℝ) ≤ 2*K) :
    (Bin(m, p)).real {x | addressCap n K < x} ≤ (1 : ℝ) / (n + 1)^3 := by
  have moment := binomial_exponential_moment m p
  have moment_le : (1 + (p : ℝ))^m ≤ (2 : ℝ) ^ (4*K) := by
    calc
      _ ≤ (Real.exp (p : ℝ))^m :=
        pow_le_pow_left₀ (by linarith [p.2.1]) (by linarith [Real.add_one_le_exp (p : ℝ)]) m
      _ = Real.exp ((m : ℝ) * p) := (Real.exp_nat_mul _ _).symm
      _ ≤ Real.exp (2 * K) := Real.exp_le_exp.mpr hm
      _ = (Real.exp 1) ^ (2*K : ℕ) := by rw [← Real.exp_nat_mul]; push_cast; ring_nf
      _ ≤ (4 : ℝ) ^ (2*K : ℕ) :=
        pow_le_pow_left₀ (Real.exp_pos _).le (by linarith [Real.exp_one_lt_three]) _
      _ = (2 : ℝ) ^ (4*K) := by
        rw [show (4 : ℝ) = 2^2 by norm_num, ← pow_mul]
        congr 1
        omega
  have markov := MeasureTheory.mul_meas_ge_le_integral_of_nonneg
    (μ := Bin(m, p)) (f := fun x : ℕ => (2 : ℝ)^x)
    (ae_of_all _ fun _ => by positivity) (ProbabilityTheory.integrable_binomial _)
    ((2 : ℝ)^addressCap n K)
  rw [moment] at markov
  have hsub : {x : ℕ | addressCap n K < x} ⊆
      {x : ℕ | (2 : ℝ)^addressCap n K ≤ (2 : ℝ)^x} := by
    intro x hx
    change addressCap n K < x at hx
    change (2 : ℝ)^addressCap n K ≤ (2 : ℝ)^x
    exact pow_le_pow_right₀ (by norm_num) (Nat.le_of_lt hx)
  have hmeas := MeasureTheory.measureReal_mono (μ := Bin(m, p)) hsub
  have hp : 0 < (2 : ℝ)^addressCap n K := by positivity
  have hbound : (Bin(m, p)).real {x | addressCap n K < x} ≤
      (2 : ℝ) ^ (4*K) / 2 ^ addressCap n K := by
    apply (le_div_iff₀ hp).2
    rw [mul_comm]
    exact (mul_le_mul_of_nonneg_left hmeas hp.le).trans (markov.trans moment_le)
  have hwidth : (n : ℝ) + 1 ≤ (2 : ℝ)^addressWidth n := by
    exact_mod_cast addressWidth_spec n
  calc
    _ ≤ (2 : ℝ) ^ (4*K) / 2 ^ addressCap n K := hbound
    _ = 1 / ((2 : ℝ)^addressWidth n)^3 := by
      rw [addressCap, pow_add, mul_comm 3 (addressWidth n), pow_mul]
      field_simp
      rw [pow_mul]
    _ ≤ _ := one_div_le_one_div_of_le (by positivity)
      (pow_le_pow_left₀ (by positivity) hwidth _)

end KVReads.SharedMarks.ChargedGrid
