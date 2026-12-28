module

public import SharedAxes.Endpoint.Rays
public import SharedAxes.Attainment
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Use a common private eigenbasis and diagonalize the resulting column lines
alongside the second Gram and the supplied range projector. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

variable {a b : ℕ}

def bundle (C : Matrix (Fin m) (Fin a) ℝ) (D : Matrix (Fin m) (Fin b) ℝ)
    (Q : Axes a) (i : Block D) := proj D i * C * Q.val

def Ready (C : Matrix (Fin m) (Fin a) ℝ) (D : Matrix (Fin m) (Fin b) ℝ) (Q : Axes a) :=
  ∀ j : Block D, (inBasis Q (privateGram C D j)).IsDiag

variable {C : Matrix (Fin m) (Fin a) ℝ} {D : Matrix (Fin m) (Fin b) ℝ}
  {Q : Axes a}

theorem ready_basis (h : Compatible C D) : ∃ Q : Axes a, Ready C D Q := by
  refine exists_common_diagonal_family (privateGram C D) (fun j ↦ ?_) h
  rw [private_gram]
  exact gram_hermitian _

theorem bundle_orthogonal (h : Ready C D Q) {i j : Block D} {p q : Fin a}
    (hne : (i,p) ≠ (j,q)) :
    ((bundle C D Q i)ᵀ * bundle C D Q j) p q = 0 := by
  by_cases eq : i = j
  · subst j
    have e : (bundle C D Q i)ᵀ * bundle C D Q i = inBasis Q (privateGram C D i) := by
      rw [private_gram]
      simp only [gram,bundle,inBasis,transpose_mul,transpose_transpose,Matrix.mul_assoc]
    rw [e]
    exact h i (fun he ↦ hne (by rw [he]))
  · simp only [bundle,transpose_mul,proj_symm,Matrix.mul_assoc,← Matrix.mul_assoc (proj D i) (proj D j),
      proj_disjoint D eq,Matrix.zero_mul,Matrix.mul_zero,Matrix.zero_apply]

theorem commute_columns (h : Ready C D Q) (i j : Block D) (p q : Fin a) :
    Commute (ray (bundle C D Q i) p) (ray (bundle C D Q j) q) := by
  by_cases he : (i,p) = (j,q)
  · obtain ⟨rfl,rfl⟩ := Prod.mk.inj he
    exact Commute.refl _
  exact ray_comm (bundle_orthogonal h he)

theorem commute_second (Q : Axes a) (i : Block D) (p : Fin a) :
    Commute (gram D) (ray (bundle C D Q i) p) := by
  apply eigen_ray (gram_hermitian D) (c := i.val)
  simp only [bundle,← Matrix.mul_assoc,proj_eigen,Matrix.smul_mul]

theorem commute_image {E : Matrix (Fin m) (Fin m) ℝ} (he : E.IsHermitian)
    (hec : E * C = C) (hed : Commute E (gram D)) (Q : Axes a) (i : Block D) (p : Fin a) :
    Commute E (ray (bundle C D Q i) p) := by
  apply eigen_ray he (c := 1)
  simp only [bundle,← Matrix.mul_assoc,(preserve hed i).eq,one_smul,
    Matrix.mul_assoc (proj D i) E C,hec]

theorem compatible_output (h : Ready C D Q)
    {E : Matrix (Fin m) (Fin m) ℝ} (he : E.IsHermitian) (hec : E * C = C)
    (hed : Commute E (gram D)) :
    ∃ P : Axes m, (inBasis P E).IsDiag ∧ (inBasis P (gram D)).IsDiag ∧
      ∀ i, PartialMatching (inAxes P (proj D i * C) Q) := by
  let F : Bool ⊕ (Block D × Fin a) → Matrix (Fin m) (Fin m) ℝ :=
    Sum.elim (fun b ↦ if b then gram D else E) fun v ↦ ray (bundle C D Q v.1) v.2
  have hf : ∀ i, (F i).IsHermitian := by
    rintro (b|⟨i,p⟩)
    · cases b
      · exact he
      · exact gram_hermitian _
    · exact ray_symm _ _
  have hc : ∀ i j, Commute (F i) (F j) := by
    rintro (b|⟨i,p⟩) (c|⟨j,q⟩)
    · cases b <;> cases c <;> first | exact Commute.refl _ | exact hed | exact hed.symm
    · cases b
      · exact commute_image he hec hed Q j q
      · exact commute_second Q j q
    · cases c
      · exact (commute_image he hec hed Q i p).symm
      · exact (commute_second Q i p).symm
    · exact commute_columns h i j p q
  obtain ⟨P,hP⟩ := exists_common_diagonal_family F hf hc
  refine ⟨P,hP (.inl false),hP (.inl true),fun i ↦ ray_matching ?_ ?_⟩
  · rw [← private_in_axes]
    exact h i
  · intro j
    have hd : (inBasis P (ray (bundle C D Q i) j)).IsDiag := hP (.inr (i,j))
    rw [ray_rotated,bundle,← Matrix.mul_assoc P.valᵀ] at hd
    exact hd

end SharedAxes.Endpoint
