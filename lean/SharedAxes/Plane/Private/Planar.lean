module

public import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A two-coordinate estimate for the dot product and determinant of two rows. -/

@[expose] public section

namespace SharedAxes.Plane.Private

private theorem abs_pair_le {s t B : ℝ} (hp : |s + t| ≤ B) (hm : |s - t| ≤ B) :
    |s| + |t| ≤ B := by
  obtain ⟨hp₁, hp₂⟩ := abs_le.mp hp
  obtain ⟨hm₁, hm₂⟩ := abs_le.mp hm
  rcases abs_choice s with hs | hs <;> rcases abs_choice t with ht | ht <;>
    rw [hs, ht] <;> linarith only [hp₁, hp₂, hm₁, hm₂]

/-- Both coefficients are at most the first row's absolute sum `L`, and one is
at most its length `c`. Only the other coefficient can contribute an excess,
which is multiplied by a coordinate of the shorter row, of magnitude at most `c`. -/
private theorem one_small_coefficient {p q u v c L : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (huc : u ≤ c) (hvc : v ≤ c) (hcL : c ≤ L) (hp : p ≤ L) (hq : q ≤ L)
    (hsmall : p ≤ c ∨ q ≤ c) : p * u + q * v ≤ c * (L + (u + v) - c) := by
  rcases hsmall with hp' | hq'
  · nlinarith only [mul_le_mul_of_nonneg_right hp' hu, mul_le_mul_of_nonneg_right hq hv,
      mul_nonneg (sub_nonneg.mpr hcL) (sub_nonneg.mpr hvc)]
  · nlinarith only [mul_le_mul_of_nonneg_right hp hu, mul_le_mul_of_nonneg_right hq' hv,
      mul_nonneg (sub_nonneg.mpr hcL) (sub_nonneg.mpr huc)]

/-- The sum and difference of the dot product and determinant have coefficients
`a + b` and `a - b`, up to signs and order. At least one of these has magnitude
at most the longer row's length. -/
theorem planar_bound (a b u v : ℝ) {c : ℝ} (hc : 0 ≤ c)
    (hlong : a ^ 2 + b ^ 2 = c ^ 2) (hshort : u ^ 2 + v ^ 2 ≤ c ^ 2) :
    |a * u + b * v| + |a * v - b * u| ≤ c * (|a| + |b| + (|u| + |v|) - c) := by
  have huc : |u| ≤ c := abs_le_of_sq_le_sq (by linarith only [hshort, sq_nonneg v]) hc
  have hvc : |v| ≤ c := abs_le_of_sq_le_sq (by linarith only [hshort, sq_nonneg u]) hc
  have hcL : c ≤ |a| + |b| := by
    apply le_of_sq_le_sq _ (add_nonneg (abs_nonneg _) (abs_nonneg _))
    nlinarith only [hlong, sq_abs a, sq_abs b, mul_nonneg (abs_nonneg a) (abs_nonneg b)]
  have hsmall : |a + b| ≤ c ∨ |a - b| ≤ c := by
    rcases le_total (a * b) 0 with hab | hab
    · exact Or.inl (abs_le_of_sq_le_sq (by nlinarith only [hlong, hab]) hc)
    · exact Or.inr (abs_le_of_sq_le_sq (by nlinarith only [hlong, hab]) hc)
  apply abs_pair_le
  · calc
      _ = |(a - b) * u + (a + b) * v| := by congr 1; ring
      _ ≤ |a - b| * |u| + |a + b| * |v| := by
        simpa only [abs_mul] using abs_add_le ((a - b) * u) ((a + b) * v)
      _ ≤ _ := one_small_coefficient (abs_nonneg _) (abs_nonneg _) huc hvc hcL
        (abs_sub a b) (abs_add_le a b) hsmall.symm
  · calc
      _ = |(a + b) * u - (a - b) * v| := by congr 1; ring
      _ ≤ |a + b| * |u| + |a - b| * |v| := by
        simpa only [abs_mul] using abs_sub ((a + b) * u) ((a - b) * v)
      _ ≤ _ := one_small_coefficient (abs_nonneg _) (abs_nonneg _) huc hvc hcL
        (abs_add_le a b) (abs_sub a b) hsmall

end SharedAxes.Plane.Private
