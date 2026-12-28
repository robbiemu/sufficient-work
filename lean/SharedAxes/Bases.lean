module

public import SharedAxes.Matching
public import Mathlib.Analysis.Matrix.Spectrum
public import Mathlib.Analysis.InnerProductSpace.JointEigenspace

/-! Simultaneous diagonalization of two real output Grams in actual orthogonal coordinates. -/

@[expose] public section

namespace SharedAxes

open Matrix Module.End

variable {m n a b : ℕ}

abbrev Axes (m : ℕ) := orthogonalGroup (Fin m) ℝ

theorem axes_mul_transpose (P : Axes m) : P.val * P.valᵀ = 1 :=
  (mem_orthogonalGroup_iff _ _).mp P.property

theorem axes_transpose_mul (P : Axes m) : P.valᵀ * P.val = 1 :=
  (mem_orthogonalGroup_iff' _ _).mp P.property

def gram (C : Matrix (Fin m) (Fin n) ℝ) := C * Cᵀ

/-- Columns of the orthogonal matrices are the new basis vectors in the original coordinates. -/
def inAxes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :=
  P.valᵀ * C * Q.val

def inBasis (P : Axes m) (A : Matrix (Fin m) (Fin m) ℝ) := P.valᵀ * A * P.val

theorem gram_inAxes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    gram (inAxes P C Q) = inBasis P (gram C) := by
  simp only [gram, inAxes, inBasis, transpose_mul, transpose_transpose, Matrix.mul_assoc,
    ← Matrix.mul_assoc Q.val Q.valᵀ, axes_mul_transpose, Matrix.one_mul]

theorem inBasis_injective (P : Axes m) : Function.Injective (inBasis P) := by
  intro A B he
  have h := congrArg (fun H ↦ P.val * H * P.valᵀ) he
  simpa only [inBasis, Matrix.mul_assoc, ← Matrix.mul_assoc P.val P.valᵀ,
    axes_mul_transpose, Matrix.one_mul, Matrix.mul_one] using h

theorem inBasis_mul (P : Axes m) (A B : Matrix (Fin m) (Fin m) ℝ) :
    inBasis P (A * B) = inBasis P A * inBasis P B := by
  simp only [inBasis, Matrix.mul_assoc, ← Matrix.mul_assoc P.val P.valᵀ,
    axes_mul_transpose, Matrix.one_mul]

noncomputable def basisAxes (v : OrthonormalBasis (Fin m) ℝ (EuclideanSpace ℝ (Fin m))) : Axes m :=
  ⟨(EuclideanSpace.basisFun _ ℝ).toBasis.toMatrix v.toBasis,
    (EuclideanSpace.basisFun _ ℝ).toMatrix_orthonormalBasis_mem_orthogonal v⟩

theorem inBasis_of_eigenvectors (A : Matrix (Fin m) (Fin m) ℝ)
    (v : OrthonormalBasis (Fin m) ℝ (EuclideanSpace ℝ (Fin m))) (d : Fin m → ℝ)
    (hv : ∀ i, A.toEuclideanLin (v i) = d i • v i) :
    inBasis (basisAxes v) A = diagonal d := by
  have he : A * (basisAxes v).val = (basisAxes v).val * diagonal d := by
    ext j i
    rw [mul_diagonal, mul_comm]
    exact congrArg (fun x : EuclideanSpace ℝ (Fin m) ↦ x j) (hv i)
  rw [inBasis, Matrix.mul_assoc, he, ← Matrix.mul_assoc, axes_transpose_mul, Matrix.one_mul]

/-- Build one basis on the joint eigenspaces. The finite family permits including the
projection onto the supplied left factor's range along with the two output Grams. -/
theorem exists_common_diagonal_family {ι : Type*} [Fintype ι]
    (A : ι → Matrix (Fin m) (Fin m) ℝ) (hA : ∀ i, (A i).IsHermitian)
    (hcomm : ∀ i j, Commute (A i) (A j)) :
    ∃ P : Axes m, ∀ i, (inBasis P (A i)).IsDiag := by
  classical
  let F (j : ι) := (A j).toEuclideanLin
  have hF (j : ι) : (F j).IsSymmetric := isSymmetric_toEuclideanLin_iff.mpr (hA j)
  have hFC (i j : ι) : Commute (F i) (F j) :=
    (hcomm i j).map (Matrix.toLpLinAlgEquiv (R := ℝ) (n := Fin m) 2)
  let V (p : ι → ℝ) := ⨅ j, eigenspace (F j) (p j)
  let I := {p : ι → ℝ // V p ≠ ⊥}
  have hf (p : I) (j : ι) : HasEigenvalue (F j) (p.val j) :=
    hasEigenvalue_iff.mpr fun he ↦ p.property (bot_unique ((iInf_le _ j).trans he.le))
  let eigenTuple (p : I) (j : ι) : Eigenvalues (F j) := ⟨p.val j, hf p j⟩
  have : Finite I := Finite.of_injective eigenTuple fun p q he ↦
    Subtype.ext (funext fun j ↦ congrArg Subtype.val (congrFun he j))
  let _ : Fintype I := Fintype.ofFinite I
  have ho : OrthogonalFamily ℝ (fun i : I ↦ V i) (fun i ↦ (V i).subtypeₗᵢ) :=
    fun _ _ hij ↦ LinearMap.IsSymmetric.orthogonalFamily_iInf_eigenspaces hF
      (fun h ↦ hij (Subtype.ext h))
  have hd : DirectSum.IsInternal (fun i : I ↦ V i) := by
    apply ho.isInternal_iff.mpr
    rw [Submodule.orthogonal_eq_bot_iff, iSup_ne_bot_subtype]
    exact LinearMap.IsSymmetric.iSup_iInf_eq_top_of_commute hF (fun i j _ ↦ hFC i j)
  have hm : Module.finrank ℝ (EuclideanSpace ℝ (Fin m)) = m := by simp
  let v := hd.subordinateOrthonormalBasis hm ho
  let idx (i : Fin m) := (hd.subordinateOrthonormalBasisIndex hm i ho).val
  have hv (i : Fin m) (j : ι) : F j (v i) = idx i j • v i := by
    have hi : v i ∈ ⨅ j, eigenspace (F j) (idx i j) :=
      hd.subordinateOrthonormalBasis_subordinate hm i ho
    exact mem_eigenspace_iff.mp ((Submodule.mem_iInf _).mp hi j)
  refine ⟨basisAxes v, fun j ↦ ?_⟩
  rw [inBasis_of_eigenvectors (A j) v (fun i ↦ idx i j) (fun i ↦ hv i j)]
  exact isDiag_diagonal _

theorem exists_common_diagonal {A B : Matrix (Fin m) (Fin m) ℝ}
    (hA : A.IsHermitian) (hB : B.IsHermitian) (hAB : Commute A B) :
    ∃ P : Axes m, (inBasis P A).IsDiag ∧ (inBasis P B).IsDiag := by
  let f (i : Bool) := if i then A else B
  have hf (i : Bool) : (f i).IsHermitian := by cases i <;> assumption
  have hc (i j : Bool) : Commute (f i) (f j) := by
    cases i <;> cases j <;> first | exact Commute.refl _ | exact hAB | exact hAB.symm
  obtain ⟨P, hp⟩ := exists_common_diagonal_family f hf hc
  exact ⟨P, hp true, hp false⟩

theorem commute_of_common_diagonal (P : Axes m) {A B : Matrix (Fin m) (Fin m) ℝ}
    (hA : (inBasis P A).IsDiag) (hB : (inBasis P B).IsDiag) : Commute A B := by
  apply inBasis_injective P
  rw [inBasis_mul, inBasis_mul, ← hA.diagonal_diag, ← hB.diagonal_diag,
    diagonal_mul_diagonal, diagonal_mul_diagonal]
  exact congrArg diagonal (funext fun i ↦ mul_comm _ _)

theorem gram_hermitian (C : Matrix (Fin m) (Fin n) ℝ) : (gram C).IsHermitian := by
  simpa only [gram, conjTranspose_eq_transpose_of_trivial] using isHermitian_mul_conjTranspose_self C

/-- The common-output-axes criterion for rectangular products, including zero ranks. -/
theorem common_diagonal_iff_commuting_grams (C : Matrix (Fin m) (Fin a) ℝ)
    (D : Matrix (Fin m) (Fin b) ℝ) :
    (∃ P : Axes m, (inBasis P (gram C)).IsDiag ∧ (inBasis P (gram D)).IsDiag) ↔
      Commute (gram C) (gram D) :=
  ⟨fun ⟨P, hC, hD⟩ ↦ commute_of_common_diagonal P hC hD,
    exists_common_diagonal (gram_hermitian C) (gram_hermitian D)⟩

end SharedAxes
