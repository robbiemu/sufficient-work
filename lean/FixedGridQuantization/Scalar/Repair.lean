module

public import FixedGridQuantization.Scalar.Basic
import Mathlib.Tactic.Linarith

/-! Fix all right code coordinates and repair one left coordinate. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

variable {k : ℕ} {A B : Codebook}

/-- A representation of any alphabet point can be chosen with a nonzero right
coordinate. For a representation with all right codes zero the point is zero,
and a zero left vector permits any nonzero right code. -/
private theorem represented_with_pivot (hk : 0 < k) {z : ℝ} (hz : z ∈ sumset k A B) :
    ∃ (α β : Vec k) (l : Fin k), (∀ i, α i ∈ A.codes) ∧ (∀ i, β i ∈ B.codes) ∧
      β l ≠ 0 ∧ dotProduct α β = z := by
  obtain ⟨α, β, hα, hβ, hprod⟩ := mem_sumset_iff.mp hz
  by_cases hp : ∃ l, β l ≠ 0
  · obtain ⟨l, hl⟩ := hp
    exact ⟨α, β, l, hα, hβ, hl, hprod⟩
  · have hb : β = 0 := funext fun i => not_ne_iff.mp (fun h => hp ⟨i, h⟩)
    obtain ⟨v, hv, hv'⟩ := B.exists_ne_zero
    refine ⟨0, fun _ => v, ⟨0, hk⟩, fun _ => A.zero_mem, fun _ => hv, hv', ?_⟩
    simpa [hb] using hprod

private theorem dot_sub_at_pivot (u v b : Vec k) (l : Fin k) (h : ∀ i, i ≠ l → u i = v i) :
    dotProduct u b - dotProduct v b = (u l - v l) * b l := by
  rw [← sub_dotProduct]
  apply Finset.sum_eq_single l
  · intro i _ hi
    simp [h i hi]
  · simp

/-- Repair one coefficient to enforce an arbitrary exact contraction. Upon
rounding, the absolute error is bounded by the error of the original code sum. -/
theorem repair_at_code (QA : Nearest A) (QB : Nearest B) (hk : 0 < k)
    (c : ℝ) {z : ℝ} (hz : z ∈ sumset k A B) :
    ∃ x y : Vec k, dotProduct x y = c ∧
      |dotProduct (QA.round ∘ x) (QB.round ∘ y) - c| ≤ |z - c| := by
  obtain ⟨α, β, l, hα, hβ, hl, hαβ⟩ := represented_with_pivot hk hz
  let x := Function.update α l (α l + (c - z) / β l)
  have hx (i) (hi : i ≠ l) : x i = α i := Function.update_of_ne hi _ _
  have hc : dotProduct x β = c := by
    have he := dot_sub_at_pivot x α β l hx
    rw [hαβ] at he
    simp [x, hl] at he
    linarith
  have hQ (i) (hi : i ≠ l) : (QA.round ∘ x) i = x i := by
    exact QA.fixed (hx i hi ▸ hα i)
  have hβQ : QB.round ∘ β = β := funext fun i => QB.fixed (hβ i)
  have hQchange := dot_sub_at_pivot (QA.round ∘ x) x β l hQ
  have hαchange := dot_sub_at_pivot α x β l (fun i hi => (hx i hi).symm)
  refine ⟨x, β, hc, ?_⟩
  rw [hβQ, ← hc, hQchange, ← hαβ, hαchange, abs_mul, abs_mul]
  exact mul_le_mul_of_nonneg_right (QA.nearest (x l) (α l) (hα l)) (abs_nonneg _)

end FixedGridQuantization.Scalar
