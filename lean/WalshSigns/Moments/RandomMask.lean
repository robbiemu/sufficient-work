module

public import WalshSigns.MomentBounds
public import WalshSigns.Moments.IndependentRetries
public import WalshSigns.Walsh
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Random shared masks

The sample space is the set of all functions from Walsh coordinates to
`ZMod 2`, with the uniform distribution. The same sampled function is used
for every row and frequency.
-/

public section

namespace WalshSigns

private theorem exp_factor_two_signs (b : ZMod 2) (a x : ℝ) :
    (∑ c : ZMod 2, Real.exp (a * (bitSign b * bitSign c * x))) / 2 = Real.cosh (a * x) := by
  rcases bit_eq_zero_or_one b with rfl | rfl <;> simp [sumBit, Real.cosh_eq, add_comm]

/-- Exact exponential moment of a signed Walsh coefficient under independent
uniform input signs. The frequency disappears by evenness of cosh. -/
theorem avg_exp_signedWalsh {k : ℕ} (a : ℝ) (x : Bits k → ℝ) (t : Bits k) :
    avg (fun s => Real.exp (a * signedWalsh s x t)) = ∏ j, Real.cosh (a * x j) := by
  let f (j : Bits k) (b : ZMod 2) := Real.exp (a * (character t j * bitSign b * x j))
  have hfactor (s : Bits k → ZMod 2) :
      Real.exp (a * signedWalsh s x t) = ∏ j, f j (s j) := by
    unfold signedWalsh
    rw [Finset.mul_sum, Real.exp_sum]
  have hone (j : Bits k) : avg (f j) = Real.cosh (a * x j) := by
    change (∑ c : ZMod 2, Real.exp (a * (bitSign (dot t j) * bitSign c * x j))) /
      (Fintype.card (ZMod 2) : ℝ) = _
    rw [ZMod.card, Nat.cast_ofNat]
    exact exp_factor_two_signs (dot t j) a (x j)
  calc
    avg (fun s : Bits k → ZMod 2 => Real.exp (a * signedWalsh s x t)) =
      avg (fun s : Bits k → ZMod 2 => ∏ j, f j (s j)) := congrArg avg (funext hfactor)
    _ = ∏ j, avg (f j) := avg_prod_coordinates (J := Bits k) (Ω := ZMod 2) f
    _ = _ := Finset.prod_congr rfl fun j _ => hone j

/-- Exact cosh moment at one row and frequency. -/
theorem avg_cosh_signedWalsh {k : ℕ} (a : ℝ) (x : Bits k → ℝ) (t : Bits k) :
    avg (fun s => Real.cosh (a * signedWalsh s x t)) = ∏ j, Real.cosh (a * x j) := by
  calc
    avg (fun s => Real.cosh (a * signedWalsh s x t)) =
        (1 / 2) * (avg (fun s => Real.exp (a * signedWalsh s x t)) +
          avg (fun s => Real.exp ((-a) * signedWalsh s x t))) := by
      rw [← avg_add, ← avg_const_mul]
      congr 1
      funext s
      rw [Real.cosh_eq, neg_mul]
      ring
    _ = _ := by
      rw [avg_exp_signedWalsh a x t, avg_exp_signedWalsh (-a) x t]
      simp only [neg_mul, Real.cosh_neg]
      ring

/-- Two-sided Chernoff bound for each coefficient of a normalized input. -/
theorem randomMask_coordinate_tail {k : ℕ} (x : Bits k → ℝ) (t : Bits k) (u : ℝ) (hu : 0 ≤ u) :
    uniformProbability {s | u < |signedWalsh s (normalizedRow x) t|} ≤ 2 * Real.exp (-(u ^ 2) / 2) := by
  classical
  let z (s : Bits k → ZMod 2) := signedWalsh s (normalizedRow x) t
  have hind (s : Bits k → ZMod 2) : (if u < |z s| then (1 : ℝ) else 0) ≤
      (2 * Real.exp (-(u ^ 2))) * Real.cosh (u * z s) := by
    split_ifs with hs
    · have habs : Real.exp (u * |z s|) ≤ 2 * Real.cosh (u * z s) := by
        rw [← Real.cosh_abs (u * z s), abs_mul, abs_of_nonneg hu, Real.cosh_eq]
        linarith [Real.exp_pos (-(u * |z s|))]
      have hsq : u ^ 2 ≤ u * |z s| := by rw [pow_two]; exact mul_le_mul_of_nonneg_left hs.le hu
      have h := mul_le_mul_of_nonneg_left ((Real.exp_le_exp.mpr hsq).trans habs)
        (Real.exp_pos (-(u ^ 2))).le
      rw [← Real.exp_add, neg_add_cancel, Real.exp_zero] at h
      linarith
    · exact mul_nonneg (mul_nonneg (by norm_num) (Real.exp_pos _).le) (Real.cosh_pos _).le
  calc
    uniformProbability {s | u < |z s|} ≤ avg (fun s => (2 * Real.exp (-(u ^ 2))) *
        Real.cosh (u * z s)) := avg_mono hind
    _ = (2 * Real.exp (-(u ^ 2))) * ∏ j, Real.cosh (u * normalizedRow x j) := by
      rw [avg_const_mul, avg_cosh_signedWalsh]
    _ ≤ (2 * Real.exp (-(u ^ 2))) * Real.exp (u ^ 2 / 2) :=
      mul_le_mul_of_nonneg_left
        (prod_cosh_le_of_energy_le_one u (normalizedRow x) (energy_normalizedRow_le_one x))
        (by positivity)
    _ = 2 * Real.exp (-(u ^ 2) / 2) := by rw [mul_assoc, ← Real.exp_add]; congr 2; ring

/-- The audit passes when all rows and frequencies meet its threshold. -/
@[expose] def randomAuditPass {m k : ℕ} (x : Fin m → Bits k → ℝ) (u : ℝ) :
    Set (Bits k → ZMod 2) := {s | ∀ i t, |signedWalsh s (normalizedRow (x i)) t| ≤ u}

/-- A union bound over the `m * 2^k` coefficients of the shared-mask bank. -/
theorem randomMask_bank_tail {m k : ℕ} (x : Fin m → Bits k → ℝ) (u : ℝ) (hu : 0 ≤ u) :
    uniformProbability (randomAuditPass x u)ᶜ ≤
      2 * (m : ℝ) * (2 : ℝ) ^ k * Real.exp (-(u ^ 2) / 2) := by
  let A (p : Fin m × Bits k) : Set (Bits k → ZMod 2) :=
    {s | u < |signedWalsh s (normalizedRow (x p.1)) p.2|}
  have hevent : (randomAuditPass x u)ᶜ = {s | ∃ p, s ∈ A p} := by
    ext s
    simp [randomAuditPass, A]
  rw [hevent]
  calc
    uniformProbability {s | ∃ p, s ∈ A p} ≤ ∑ p, uniformProbability (A p) :=
      uniformProbability_exists_le_sum A
    _ ≤ ∑ _p : Fin m × Bits k, 2 * Real.exp (-(u ^ 2) / 2) :=
      Finset.sum_le_sum fun p _ => randomMask_coordinate_tail (x p.1) p.2 u hu
    _ = _ := by simp; ring

/-- The looser random-trial threshold in the manuscript. -/
@[expose] noncomputable def randomAuditTemperature (m d : ℕ) : ℝ :=
  Real.sqrt (2 * Real.log (4 * (m : ℝ) * (d : ℝ)))

/-- At the random threshold, at least half of all masks pass the bank audit. -/
theorem randomMask_passProbability_ge_half {m k : ℕ} (hm : 0 < m) (x : Fin m → Bits k → ℝ) :
    1 / 2 ≤ uniformProbability (randomAuditPass x (randomAuditTemperature m (2 ^ k))) := by
  let d := (2 : ℝ) ^ k
  let u := randomAuditTemperature m (2 ^ k)
  have hm' : 1 ≤ (m : ℝ) := by exact_mod_cast hm
  have hd : 1 ≤ d := one_le_pow₀ (by norm_num : (1 : ℝ) ≤ 2)
  have hlog : 1 ≤ 4 * (m : ℝ) * d := by nlinarith [one_le_mul_of_one_le_of_one_le hm' hd]
  have hsq : u ^ 2 = 2 * Real.log (4 * (m : ℝ) * d) := by
    simpa only [u, randomAuditTemperature, Nat.cast_pow, Nat.cast_ofNat, d] using
      Real.sq_sqrt (mul_nonneg (by norm_num : (0 : ℝ) ≤ 2) (Real.log_nonneg hlog))
  have he : 2 * (m : ℝ) * d * Real.exp (-(u ^ 2) / 2) = 1 / 2 := by
    rw [hsq, show -(2 * Real.log (4 * (m : ℝ) * d)) / 2 = -Real.log (4 * (m : ℝ) * d) by ring,
      Real.exp_neg, Real.exp_log (zero_lt_one.trans_le hlog)]
    have hd' : d ≠ 0 := (zero_lt_one.trans_le hd).ne'
    have hm'' : (m : ℝ) ≠ 0 := (zero_lt_one.trans_le hm').ne'
    field_simp
    ring
  have h := randomMask_bank_tail x u (Real.sqrt_nonneg _)
  rw [uniformProbability_compl] at h
  change 1 - uniformProbability (randomAuditPass x u) ≤ 2 * (m : ℝ) * d * Real.exp (-(u ^ 2) / 2) at h
  linarith [h.trans_eq he]

/-- Independent retries at the random threshold take at most two draws in
expectation. The term for `n` counts the sequences that first pass on draw `n+1`. -/
theorem randomMask_expectedDraws_le_two {m k : ℕ} (hm : 0 < m) (x : Fin m → Bits k → ℝ) :
    (∑' n : ℕ, ((n : ℝ) + 1) *
      uniformProbability (firstPassOn (randomAuditPass x (randomAuditTemperature m (2 ^ k))) n)) ≤ 2 := by
  let A := randomAuditPass x (randomAuditTemperature m (2 ^ k))
  have hhalf : 1 / 2 ≤ uniformProbability A := randomMask_passProbability_ge_half hm x
  have hp : 0 < uniformProbability A := by linarith
  rw [(expectedDraws_until_firstPass A hp).tsum_eq]
  exact (div_le_iff₀ hp).mpr (by linarith)

end WalshSigns
