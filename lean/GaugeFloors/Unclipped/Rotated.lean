module

public import GaugeFloors.Unclipped
public import GaugeFloors.Unclipped.TraceFloor
public import GaugeFloors.NestedDeterministic.Decomposition

/-! The clipping-free nuclear-norm formula on the full orthogonal orbit. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open Matrix
open scoped BigOperators

variable {N : ℕ}

abbrev Square (N : ℕ) := Matrix (Fin N) (Fin N) ℝ

def RotatedUnclippedValues (K : Square N) : Set ℝ :=
  {r | ∃ (L R : orthogonalGroup (Fin N) ℝ) (X Y : Square N),
    X*Y=(L : Square N)*K*(R : Square N)ᵀ ∧ UnitEntries X ∧ UnitEntries Y ∧
      ∃ (Ω Λ : Type) (_ : Fintype Ω) (_ : Fintype Λ) (μ : Law Ω) (ν : Law Λ)
        (U : Rounding μ X) (V : Rounding ν Y),
        independentMatrixRisk (X*Y) U V = r}

theorem frobenius_sq_sum_singular (K : Square N) :
    FixedGridQuantization.matrixLoss K 0 = ∑ i : Fin N, (matrixSingularValue K i)^2 := by
  simpa [FixedGridQuantization.matrixLoss, NestedDeterministic.frobeniusSquare] using
    NestedDeterministic.frobenius_singular K

/-- The nuclear norm minus the squared Frobenius norm is the attained
clipping-free optimum over all square real refactorizations and both outer
orthogonal rotations, when the leading singular value is at most one. -/
theorem rotated_noClip_risk_minimum (K : Square N)
    (hm : matrixSingularValue K 0 ≤ 1) :
    IsLeast (RotatedUnclippedValues K)
      (∑ i : Fin N, (matrixSingularValue K i - (matrixSingularValue K i)^2)) := by
  obtain ⟨L, R, hdecomp⟩ := NestedDeterministic.orthogonal_decomposition_all K
  let s (i : Fin N) := matrixSingularValue K i
  let D := diagonal s
  have hL := (mem_orthogonalGroup_iff' (Fin N) ℝ).mp L.property
  have hR := (mem_orthogonalGroup_iff' (Fin N) ℝ).mp R.property
  change K = (L : Square N)*D*(R : Square N)ᵀ at hdecomp
  have hs (i : Fin N) : 0 ≤ s i := matrixSingularValue_nonneg _ _
  constructor
  · have hD : UnitEntries D := by
      intro i j
      by_cases he : i=j
      · subst j
        have htop : s i ≤ matrixSingularValue K 0 :=
          (Matrix.toEuclideanLin K).singularValues_antitone (Nat.zero_le (i : ℕ))
        simpa [D,abs_of_nonneg (hs i)] using htop.trans hm
      · simp [D,Matrix.diagonal_apply_ne _ he]
    let L' : orthogonalGroup (Fin N) ℝ :=
      ⟨(L : Square N)ᵀ, (mem_orthogonalGroup_iff (Fin N) ℝ).mpr (by simpa using hL)⟩
    let R' : orthogonalGroup (Fin N) ℝ :=
      ⟨(R : Square N)ᵀ, (mem_orthogonalGroup_iff (Fin N) ℝ).mpr (by simpa using hR)⟩
    have halign : (L' : Square N)*K*(R' : Square N)ᵀ = D := by
      change (L : Square N)ᵀ*K*((R : Square N)ᵀ)ᵀ = D
      rw [hdecomp, transpose_transpose]
      calc
        _ = ((L : Square N)ᵀ*(L : Square N))*D*((R : Square N)ᵀ*(R : Square N)) := by
          simp only [Matrix.mul_assoc]
        _ = _ := by rw [hL,hR,Matrix.one_mul,Matrix.mul_one]
    obtain ⟨μ,ν,U,V,hone,hprod,hval⟩ := independent_noClip_risk_attained D hD
    refine ⟨L',R',1,D,hprod.trans halign.symm,hone,hD,Unit,(Fin N × Fin N → Bool),inferInstance,
      inferInstance,μ,ν,U,V,?_⟩
    rw [hprod,hval,diagonal_variance_floor s hs]
  · rintro r ⟨P,Q,X,Y,hXY,hX,hY,Ω,Λ,_,_,μ,ν,U,V,rfl⟩
    have hP := (mem_orthogonalGroup_iff' (Fin N) ℝ).mp P.property
    have hQ := (mem_orthogonalGroup_iff' (Fin N) ℝ).mp Q.property
    have he : X*Y = ((P : Square N)*(L : Square N))*D*((Q : Square N)*(R : Square N))ᵀ := by
      rw [hXY,hdecomp,Matrix.transpose_mul]
      simp only [Matrix.mul_assoc]
    have hBound := orthogonal_variance_floor _ _ (orthogonal_mul hP hL) (orthogonal_mul hQ hR) s
    rw [← he] at hBound
    exact hBound.trans (independent_noClip_risk_lower hX hY U V)

end GaugeFloors.Stochastic
