module

public import Mathlib.Analysis.InnerProductSpace.SingularValues
public import Mathlib.Analysis.CStarAlgebra.Matrix
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The leading singular value is the Euclidean operator norm. -/

@[expose] public section

open scoped BigOperators InnerProductSpace

namespace GaugeFloors

variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F] [FiniteDimensional ℝ E] [FiniteDimensional ℝ F]

theorem operatorNorm_eq_leadingSingularValue (f : E →L[ℝ] F)
    (hpos : 0 < Module.finrank ℝ E) :
    ‖f‖ = f.toLinearMap.singularValues 0 := by
  let L := f.toLinearMap
  let A := L.adjoint.comp L
  let hA : A.IsSymmetric := L.isSymmetric_adjoint_comp_self
  let d := Module.finrank ℝ E
  let b := hA.eigenvectorBasis (n := d) rfl
  let values := hA.eigenvalues (n := d) rfl
  let i₀ : Fin d := ⟨0, hpos⟩
  let σ := L.singularValues 0
  have hσ : 0 ≤ σ := L.singularValues_nonneg _
  have hσsq : σ ^ 2 = values i₀ := L.sq_singularValues_fin rfl i₀
  have hvalue (i : Fin d) : values i ≤ σ ^ 2 := by
    rw [hσsq]
    exact hA.eigenvalues_antitone rfl (Nat.zero_le i.val)
  have hq (x : E) : ‖f x‖ ^ 2 = ∑ i, values i * (b.repr x i) ^ 2 := by
    calc
      _ = ⟪A x, x⟫_ℝ := by
        change ‖f x‖ ^ 2 = ⟪LinearMap.adjoint L (L x), x⟫_ℝ
        rw [LinearMap.adjoint_inner_left, real_inner_self_eq_norm_sq]
        rfl
      _ = ⟪b.repr (A x), b.repr x⟫_ℝ := (b.repr.inner_map_map _ _).symm
      _ = _ := by
        rw [EuclideanSpace.inner_eq_star_dotProduct]
        unfold dotProduct
        refine Finset.sum_congr rfl fun i _ ↦ ?_
        change b.repr x i * b.repr (A x) i = _
        have he : b.repr (A x) i = values i * b.repr x i :=
          hA.eigenvectorBasis_apply_self_apply rfl x i
        rw [he]
        ring
  have hup : ‖f‖ ≤ σ := by
    apply f.opNorm_le_bound hσ
    intro x
    apply (sq_le_sq₀ (norm_nonneg _) (mul_nonneg hσ (norm_nonneg _))).mp
    rw [hq x, mul_pow, ← b.repr.norm_map x, EuclideanSpace.real_norm_sq_eq, Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ ↦ mul_le_mul_of_nonneg_right (hvalue i) (sq_nonneg _)
  have hlo : σ ≤ ‖f‖ := by
    have hfv : ‖f (b i₀)‖ ^ 2 = σ ^ 2 := by
      have hvec : A (b i₀) = values i₀ • b i₀ := hA.apply_eigenvectorBasis rfl i₀
      calc
        _ = ⟪A (b i₀), b i₀⟫_ℝ := by
          change ‖f (b i₀)‖ ^ 2 = ⟪L.adjoint (L (b i₀)), b i₀⟫_ℝ
          rw [LinearMap.adjoint_inner_left, real_inner_self_eq_norm_sq]
          rfl
        _ = _ := by rw [hvec, real_inner_smul_left, real_inner_self_eq_norm_sq, b.norm_eq_one,
          one_pow, mul_one, hσsq]
    have heq := (sq_eq_sq₀ (norm_nonneg _) hσ).mp hfv
    have h := f.le_opNorm (b i₀)
    rw [heq, b.norm_eq_one, mul_one] at h
    exact h
  exact le_antisymm hup hlo

end GaugeFloors
