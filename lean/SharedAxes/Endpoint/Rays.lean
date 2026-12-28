module

public import SharedAxes.Endpoint.Private
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Turn a family of mutually orthogonal columns into coordinate lines, without
selecting a basis in the kernel of any zero column. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

def ray (T : Matrix (Fin m) (Fin n) ℝ) (j : Fin n) : Matrix (Fin m) (Fin m) ℝ :=
  vecMulVec (T.col j) (T.col j)

theorem ray_apply (T : Matrix (Fin m) (Fin n) ℝ) (j : Fin n) (a b : Fin m) :
    ray T j a b = T a j * T b j := rfl

theorem ray_symm (T : Matrix (Fin m) (Fin n) ℝ) (j : Fin n) : (ray T j).IsHermitian := by
  rw [isHermitian_iff_isSymm]
  change (ray T j)ᵀ = _
  simp [ray]

theorem ray_mul {T : Matrix (Fin m) (Fin n) ℝ} {U : Matrix (Fin m) (Fin k) ℝ}
    {i : Fin n} {j : Fin k} (h : (Tᵀ * U) i j = 0) : ray T i * ray U j = 0 := by
  ext a b
  calc
    _ = T a i * ((Tᵀ * U) i j) * U b j := by
      simp only [Matrix.mul_apply,ray_apply,transpose_apply,Finset.mul_sum,Finset.sum_mul]
      exact sum_congr rfl fun _ _ ↦ by ring
    _ = _ := by simp [h]

theorem ray_comm {T : Matrix (Fin m) (Fin n) ℝ} {U : Matrix (Fin m) (Fin k) ℝ}
    {i : Fin n} {j : Fin k} (h : (Tᵀ * U) i j = 0) : Commute (ray T i) (ray U j) := by
  have he : ray U j * ray T i = 0 := by
    have ht := congrArg Matrix.transpose (ray_mul h)
    rwa [transpose_mul,(ray_symm _ _).isSymm.eq,(ray_symm _ _).isSymm.eq,transpose_zero] at ht
  exact (ray_mul h).trans he.symm

theorem eigen_ray {T : Matrix (Fin m) (Fin n) ℝ} {H : Matrix (Fin m) (Fin m) ℝ}
    (hh : H.IsHermitian) {c : ℝ} (he : H * T = c • T) (j : Fin n) :
    Commute H (ray T j) := by
  have eq : H * ray T j = c • ray T j := by
    ext a b
    calc
      _ = (H*T) a j * T b j := by
        simp only [Matrix.mul_apply,ray_apply,Finset.sum_mul,mul_assoc]
      _ = _ := by simp [he,ray_apply,mul_assoc]
  have ht := congrArg Matrix.transpose eq
  rw [transpose_mul,(ray_symm _ _).isSymm.eq,hh.isSymm.eq,transpose_smul,
    (ray_symm _ _).isSymm.eq] at ht
  exact eq.trans ht.symm

theorem ray_rotated (P : Axes m) (T : Matrix (Fin m) (Fin n) ℝ) (i : Fin n) :
    inBasis P (ray T i) = ray (P.valᵀ * T) i := by
  ext a b
  rw [inBasis,Matrix.mul_apply,ray_apply,Matrix.mul_apply,Matrix.mul_apply,sum_mul_sum,sum_comm]
  refine sum_congr rfl fun j _ ↦ ?_
  rw [Matrix.mul_apply, Finset.sum_mul]
  exact sum_congr rfl fun l _ ↦ by simp only [ray_apply,transpose_apply]; ring

theorem ray_matching {T : Matrix (Fin m) (Fin n) ℝ} (hd : (gram Tᵀ).IsDiag)
    (hr : ∀ j, (ray T j).IsDiag) : PartialMatching T := by
  have singles (j i k) (hi : T i j ≠ 0) (hk : T k j ≠ 0) : i = k :=
    Classical.byContradiction fun h ↦ mul_ne_zero hi hk (hr j h)
  refine ⟨?_,singles⟩
  intro i j k hj hk
  by_contra hne
  have hz : ∑ a, T a j * T a k = 0 := hd hne
  rw [sum_eq_single i] at hz
  · exact mul_ne_zero hj hk hz
  · intro a _ ha
    exact mul_eq_zero.mpr (.inl (Classical.byContradiction fun h ↦ ha (singles j a i h hj)))
  · simp

end SharedAxes.Endpoint
