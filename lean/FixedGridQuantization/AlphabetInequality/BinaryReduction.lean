module

public import FixedGridQuantization.AlphabetInequality.Means
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Sign removal and pointwise minimization when one vector has binary coefficients. -/

@[expose] public section

namespace FixedGridQuantization.AlphabetInequality

variable {n : Type*} [Fintype n] [Nonempty n]

noncomputable def vectorGap (u v : n → ℝ) : ℝ :=
  deficitMoment (avg u) (avg v) (avg (fun i ↦ u i ^ 2)) (avg (fun i ↦ v i ^ 2))
    (avg (fun i ↦ u i * v i))

omit [Nonempty n] in
theorem vectorGap_comm (u v : n → ℝ) : vectorGap u v = vectorGap v u := by
  have he : (fun i ↦ u i * v i) = fun i ↦ v i * u i := funext fun i ↦ mul_comm ..
  unfold vectorGap deficitMoment
  rw [he]
  ring

theorem vectorGap_nonneg_of_binary (u v : n → ℝ) (hu : ∀ i, u i = 0 ∨ u i = 1)
    (hv : TernaryVector v) : 0 ≤ vectorGap u v := by
  let a := avg u
  let L := min 0 (min (3 - 4 * a) (12 * a - 3))
  have ha0 : 0 ≤ a := by
    rw [← avg_const (n := n) 0]
    exact avg_le _ _ (fun i ↦ by rcases hu i with h | h <;> norm_num [h])
  have ha1 : a ≤ 1 := by
    rw [← avg_const (n := n) 1]
    exact avg_le _ _ (fun i ↦ by rcases hu i with h | h <;> norm_num [h])
  have hL0 : L ≤ 0 := min_le_left ..
  have hL1 : L ≤ 3 - 4 * a := (min_le_right _ _).trans (min_le_left _ _)
  have hL2 : L ≤ 12 * a - 3 := (min_le_right _ _).trans (min_le_right _ _)
  let expr (i : n) := 4 * a * v i ^ 2 - 8 * a * v i + 3 * (u i * v i)
  have hpoint (i : n) : -4 * a * (1 - u i) + L * u i ≤ expr i := by
    dsimp [expr]
    rcases hu i with hu | hu <;> rcases hv i with hv | hv | hv <;>
      rw [hu, hv] <;> norm_num <;> linarith
  have hmean := avg_le (fun i ↦ -4 * a * (1 - u i) + L * u i) expr hpoint
  simp only [expr, avg_add, avg_sub, avg_mul_left, avg_const] at hmean
  have hu2 : (fun i ↦ u i ^ 2) = u := funext fun i ↦ by
    rcases hu i with h | h <;> norm_num [h]
  unfold vectorGap deficitMoment
  rw [hu2]
  change 0 ≤ 1 - 8 * a * avg v + 4 * a * avg (fun i ↦ v i ^ 2) + 3 * avg (fun i ↦ u i * v i)
  have hbase : 0 ≤ 1 - 4 * a * (1 - a) + L * a := by
    have hcases : L = 0 ∨ L = 3 - 4 * a ∨ L = 12 * a - 3 := by
      dsimp [L]
      rcases min_choice (0 : ℝ) (min (3 - 4 * a) (12 * a - 3)) with h | h
      · exact Or.inl h
      · rw [h]
        exact Or.inr (min_choice _ _)
    rcases hcases with h | h | h <;> rw [h] <;>
      nlinarith [sq_nonneg (2 * a - 1), sq_nonneg (4 * a - 7 / 8)]
  change -4 * a * (1 - a) + L * a ≤ _ at hmean
  linarith

/-- Removing all negative coordinates from the first factor does not increase its gap
when the second factor's two moments clear the sign-removal threshold. -/
theorem vectorGap_nonneg_of_signRemoval (u v : n → ℝ) (hu : TernaryVector u)
    (hv : TernaryVector v) (hthreshold : 3 ≤ 8 * avg v + 4 * avg (fun i ↦ v i ^ 2)) :
    0 ≤ vectorGap u v := by
  let plus (i : n) := max 0 (u i)
  let diff (i : n) := plus i - u i
  have hplus : ∀ i, plus i = 0 ∨ plus i = 1 := by
    intro i
    dsimp [plus]
    rcases hu i with h | h | h <;> norm_num [h]
  have hnonneg (i : n) : 0 ≤ diff i := sub_nonneg.mpr (le_max_right _ _)
  have hd : 0 ≤ avg diff := by
    simpa only [avg_const] using avg_le (fun _ : n ↦ 0) diff hnonneg
  have hva : avg plus = avg u + avg diff := by
    rw [← avg_add]
    congr 1
    funext i
    dsimp [diff]
    ring
  have hsqEq (i : n) : plus i ^ 2 = u i ^ 2 - diff i := by
    dsimp [diff, plus]
    rcases hu i with h | h | h <;> rw [h] <;> norm_num
  have hsq : avg (fun i ↦ plus i ^ 2) = avg (fun i ↦ u i ^ 2) - avg diff := by
    rw [← avg_sub]
    congr 1
    exact funext hsqEq
  have hcross : avg (fun i ↦ plus i * v i) = avg (fun i ↦ u i * v i) + avg (fun i ↦ diff i * v i) := by
    rw [← avg_add]
    congr 1
    funext i
    dsimp [diff]
    ring
  have hcross_le : avg (fun i ↦ diff i * v i) ≤ avg diff := by
    apply avg_le
    intro i
    have hv1 : v i ≤ 1 := by rcases hv i with h | h | h <;> norm_num [h]
    simpa using mul_le_mul_of_nonneg_left hv1 (hnonneg i)
  apply (vectorGap_nonneg_of_binary plus v hplus hv).trans
  unfold vectorGap deficitMoment
  rw [hva, hsq, hcross]
  have hprod := mul_nonneg hd (sub_nonneg.mpr hthreshold)
  nlinarith

end FixedGridQuantization.AlphabetInequality
