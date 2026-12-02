module

public import FixedGridQuantization.Scalar.Attainment
public import FixedGridQuantization.Scalar.UniformGeometry
public import FixedGridQuantization.Scalar.UniformIndices
import Mathlib.Tactic.Ring

/-! The largest alphabet gap, sharp in-range loss, and outside-range saturation formula. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

private theorem scaled_endpoint (h : ℝ) (k : ℕ) (L M : ℤ) :
    h * (min L M : ℤ) * (((k : ℤ) * max L M : ℤ) : ℝ) = h * (((k : ℤ) * (L * M) : ℤ) : ℝ) := by
  rcases le_total L M with h' | h'
  · rw [min_eq_left h', max_eq_right h']
    push_cast
    ring
  · rw [min_eq_right h', max_eq_left h']
    push_cast
    ring

theorem uniform_envelope {k : ℕ} (hk : 0 < k) {A B : Codebook}
    {δ ε : ℝ} (hδ : 0 < δ) (hε : 0 < ε) {L M : ℤ} (hL : 0 < L) (hM : 0 < M)
    (hA : IsSignedUniform A δ L) (hB : IsSignedUniform B ε M) :
    UniformEnvelope (sumset k A B) (δ * ε * (min L M : ℤ)) ((k : ℤ) * max L M) := by
  have hs := mul_pos hδ hε
  have hsum := sumset_eq_scaled_indices hA hB k
  refine ⟨mul_pos hs (by exact_mod_cast lt_min hL hM),
    mul_pos (by exact_mod_cast hk) (hL.trans_le (le_max_left _ _)), ?_, ?_, ?_⟩
  · intro j hlo hhi
    rw [hsum]
    refine ⟨_, coarse_index_mem hL.le hM.le (abs_le.mpr ⟨hlo, hhi⟩), ?_⟩
    push_cast
    ring
  · intro _ hz
    obtain ⟨w, hw, rfl⟩ := hsum.le hz
    rw [scaled_endpoint, abs_mul, abs_of_pos hs, ← Int.cast_abs]
    apply mul_le_mul_of_nonneg_left _ hs.le
    exact_mod_cast (index_bounds_gap hL hM hw).1
  · intro _ hz
    obtain ⟨w, hw, rfl⟩ := hsum.le hz
    rw [scaled_endpoint]
    rcases (index_bounds_gap hL hM hw).2 with hw' | rfl
    · left
      have hc : (w : ℝ) ≤ (((k : ℤ) * (L * M) : ℤ) : ℝ) - (min L M : ℤ) := by
        exact_mod_cast hw'
      simpa only [mul_sub] using mul_le_mul_of_nonneg_left hc hs.le
    · exact Or.inr rfl

/-- Each element is the attained least gauge error of an input in the given scalar range. -/
def optimizedErrorsInRange {k : ℕ} {A B : Codebook} (QA : Nearest A) (QB : Nearest B)
    (R : ℝ) : Set ℝ :=
  {u | ∃ a b : Vec k, |dotProduct a b| ≤ R ∧
    IsLeast (Set.range (fun G : Gauge k => |decoded QA QB a b G - dotProduct a b| ^ 2)) u}

private theorem optimizedErrorsInRange_eq {k : ℕ} (hk : 0 < k) {A B : Codebook}
    (QA : Nearest A) (QB : Nearest B) (R : ℝ) :
    optimizedErrorsInRange (k := k) QA QB R =
      (fun c => Metric.infDist c (sumset k A B) ^ 2) '' {c | |c| ≤ R} := by
  ext u
  constructor
  · rintro ⟨a, b, hab, hmin⟩
    exact ⟨dotProduct a b, hab, (scalar_sumset_attainment hk QA QB a b).unique hmin⟩
  · rintro ⟨c, hc, rfl⟩
    let a : Vec k := Pi.single ⟨0, hk⟩ c
    let b : Vec k := fun _ => 1
    have h : dotProduct a b = c := by simp [a, b]
    exact ⟨a, b, h ▸ hc, h ▸ scalar_sumset_attainment hk QA QB a b⟩

/-- The signed uniform grids corollary. Both maxima are attained. The worst
in-range error ranges over all input pairs and minimizes over actual matrices;
the outside-range formula holds at every supplied input and for every nearest rule. -/
theorem signed_uniform_grids {k : ℕ} (hk : 0 < k) {A B : Codebook}
    {δ ε : ℝ} (hδ : 0 < δ) (hε : 0 < ε) {L M : ℤ} (hL : 0 < L) (hM : 0 < M)
    (hA : IsSignedUniform A δ L) (hB : IsSignedUniform B ε M)
    (QA : Nearest A) (QB : Nearest B) :
    let d := δ * ε * (min L M : ℤ)
    let R := δ * ε * (k : ℝ) * ((L : ℝ) * M)
    IsGreatest (consecutiveGaps (sumset k A B)) d ∧
      IsGreatest (optimizedErrorsInRange (k := k) QA QB R) ((d / 2) ^ 2) ∧
      ∀ a b : Vec k, R < |dotProduct a b| →
        IsLeast (Set.range (fun G : Gauge k => |decoded QA QB a b G - dotProduct a b| ^ 2))
          ((|dotProduct a b| - R) ^ 2) := by
  have E := uniform_envelope hk hδ hε hL hM hA hB
  have hR : δ * ε * (min L M : ℤ) * (((k : ℤ) * max L M : ℤ) : ℝ) =
      δ * ε * (k : ℝ) * ((L : ℝ) * M) := by
    rw [scaled_endpoint]
    push_cast
    ring
  refine ⟨E.largest_gap, ?_, ?_⟩
  · rw [optimizedErrorsInRange_eq hk, ← hR]
    exact E.worst_in_range
  · intro a b hab
    have h := E.outside (c := dotProduct a b) (by rwa [hR])
    rw [hR] at h
    simpa only [h] using scalar_sumset_attainment hk QA QB a b

end FixedGridQuantization.Scalar
