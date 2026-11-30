module

public import WalshSigns.MomentBounds
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.Convex.Mul
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Energy-weighted crests

Jensen's inequality for each even-power term of the cosh series bounds the
weighted root mean square of the row peaks at a temperature independent of
the bank size.
-/

public section

namespace WalshSigns

variable {I T : Type*} [Fintype I] [Fintype T]

/-- Jensen's inequality for `y ↦ cosh (a * sqrt y)`, evaluated at `yᵢ = vᵢ²`.
The sign of `a` and the signs of the `vᵢ` are unrestricted. -/
theorem cosh_weighted_rms_le (a : ℝ) (p v : I → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hsum : ∑ i, p i = 1) :
    Real.cosh (a * Real.sqrt (∑ i, p i * v i ^ 2)) ≤ ∑ i, p i * Real.cosh (a * v i) := by
  let E := ∑ i, p i * v i ^ 2
  have hE : 0 ≤ E := Finset.sum_nonneg fun i _ => mul_nonneg (hp i) (sq_nonneg _)
  refine hasSum_le ?_ (Real.hasSum_cosh (a * Real.sqrt E))
    (hasSum_sum fun i _ => (Real.hasSum_cosh (a * v i)).mul_left (p i))
  intro n
  have hpow : E ^ n ≤ ∑ i, p i * (v i ^ 2) ^ n := by
    simpa only [smul_eq_mul] using (convexOn_pow (𝕜 := ℝ) n).map_sum_le
      (fun i _ => hp i) hsum (fun i _ => show v i ^ 2 ∈ Set.Ici (0 : ℝ) from sq_nonneg _)
  let c := a ^ (2 * n) / (Nat.factorial (2 * n) : ℝ)
  have hc : 0 ≤ c := by
    dsimp [c]
    rw [pow_mul]
    positivity
  calc
    (a * Real.sqrt E) ^ (2 * n) / (Nat.factorial (2 * n) : ℝ) = c * E ^ n := by
      simp only [c, mul_pow, pow_mul, Real.sq_sqrt hE]
      ring
    _ ≤ c * ∑ i, p i * (v i ^ 2) ^ n := mul_le_mul_of_nonneg_left hpow hc
    _ = _ := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      simp only [c, mul_pow, pow_mul]
      ring

/-- A selector run at `crestTemperature 1 d` with normalized nonnegative
weights bounds the weighted *squared* row crest by `2 * log (2*d)`. -/
theorem weighted_rowPeak_sq_le_of_moment [Nonempty T] (z : I → T → ℝ) (p : I → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hsum : ∑ i, p i = 1)
    (h : ∑ i, p i * avg (fun t => Real.cosh (crestTemperature 1 (Fintype.card T) * z i t)) ≤
      Real.exp (crestTemperature 1 (Fintype.card T) ^ 2 / 2)) :
    ∑ i, p i * rowPeak (z i) ^ 2 ≤ 2 * Real.log (2 * (Fintype.card T : ℝ)) := by
  let a := crestTemperature 1 (Fintype.card T)
  let E := ∑ i, p i * rowPeak (z i) ^ 2
  have ha : 0 < a := crestTemperature_pos (by decide) Fintype.card_pos
  have hE : 0 ≤ E := Finset.sum_nonneg fun i _ => mul_nonneg (hp i) (sq_nonneg _)
  have hc (i : I) : Real.cosh (a * rowPeak (z i)) ≤
      (Fintype.card T : ℝ) * avg (fun t => Real.cosh (a * z i t)) := by
    obtain ⟨t, ht⟩ := exists_abs_eq_rowPeak (z i)
    calc
      Real.cosh (a * rowPeak (z i)) = Real.cosh |a * z i t| := by rw [abs_mul, abs_of_pos ha, ht]
      _ = Real.cosh (a * z i t) := Real.cosh_abs _
      _ ≤ _ := term_le_card_mul_avg (fun j => Real.cosh (a * z i j))
        (fun _ => (Real.cosh_pos _).le) t
  have hmoment : Real.cosh (a * Real.sqrt E) ≤ (Fintype.card T : ℝ) * Real.exp (a ^ 2 / 2) := by
    calc
      Real.cosh (a * Real.sqrt E) ≤ ∑ i, p i * Real.cosh (a * rowPeak (z i)) :=
        cosh_weighted_rms_le a p _ hp hsum
      _ ≤ ∑ i, p i * ((Fintype.card T : ℝ) * avg (fun t => Real.cosh (a * z i t))) :=
        Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hc i) (hp i)
      _ = (Fintype.card T : ℝ) * ∑ i, p i * avg (fun t => Real.cosh (a * z i t)) := by
        rw [Finset.mul_sum]
        exact Finset.sum_congr rfl (fun i _ => by ring)
      _ ≤ _ := mul_le_mul_of_nonneg_left h (Nat.cast_nonneg _)
  have hs : Real.sqrt E ≤ a := by
    simpa only [abs_of_nonneg (Real.sqrt_nonneg _)] using
      abs_le_crestTemperature_of_cosh_le (m := 1) (d := Fintype.card T) (by decide) Fintype.card_pos
        (Real.sqrt E) (by simpa [a] using hmoment)
  calc
    E = (Real.sqrt E) ^ 2 := (Real.sq_sqrt hE).symm
    _ ≤ a ^ 2 := pow_le_pow_left₀ (Real.sqrt_nonneg _) hs 2
    _ = 2 * Real.log (2 * (Fintype.card T : ℝ)) := by
      simpa [a] using crestTemperature_sq (m := 1) (d := Fintype.card T) (by decide) Fintype.card_pos

end WalshSigns
