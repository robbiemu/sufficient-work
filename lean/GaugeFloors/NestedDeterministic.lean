module

public import GaugeFloors.NestedDeterministic.Floor
public import GaugeFloors.NestedDeterministic.SmallDimensions
public import FixedGridQuantization.Channels
public import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Construct the aligned positive square root and its real quantized product from a
prescribed ordered singular list. The basis also diagonalizes the all-maximum code,
so the witness has exactly the squared spectral distance. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Matrix Real FixedGridQuantization
open scoped BigOperators

variable {n : ℕ}

theorem factor_mul (a b : Fin (n+1) → ℝ) :
    factor a * factor b = factor (fun i ↦ a i * b i) := by
  unfold factor
  simp only [Matrix.mul_assoc, ← Matrix.mul_assoc (basisMatrix n)ᵀ (basisMatrix n),
    basis_columns, Matrix.one_mul, ← Matrix.mul_assoc (diagonal a), diagonal_mul_diagonal]

private theorem trace_factor (a : Fin (n+1) → ℝ) : (factor a).trace = ∑ i, a i := by
  rw [factor, Matrix.trace_mul_cycle, basis_columns, Matrix.one_mul, Matrix.trace_diagonal]

theorem loss_at_alignment (a b : Fin (n+1) → ℝ) :
    matrixLoss (factor a) (factor b) = ∑ i, (a i - b i)^2 := by
  let D := factor a - factor b
  have he : matrixLoss (factor a) (factor b) = (D * Dᵀ).trace := by
    simp [D, matrixLoss, Matrix.trace, Matrix.mul_apply, sq]
  have hD : D = factor (a-b) := by
    simp only [D, factor, Pi.sub_def, ← Matrix.diagonal_sub, Matrix.mul_sub, Matrix.sub_mul]
  have hs : Dᵀ = D := by
    rw [hD]
    ext i j
    exact factor_symmetric _ _ _
  rw [he, hs, hD, factor_mul, trace_factor]
  simp only [Pi.sub_apply, sq]

/-- The spectrum of the fixed positive maximum symbol. -/
def maximumValues (n : ℕ) (i : Fin (n+1)) : ℝ := if i = 0 then (n+1 : ℝ)^2 else 0

theorem maximum_aligned (n : ℕ) : factor (maximumValues n) = allMaximum (Fin (n+1)) := by
  ext i j
  rw [factor_entry, Fin.sum_univ_succ]
  simp [maximumValues, allMaximum, uniform_product]
  field_simp

/-- For each prescribed list, the square root factorizes its orthogonally conjugated diagonal.
Its coefficients are at least the square-root spectral gap divided by the dimension. -/
theorem nested_square_root [NeZero n] (σ : Fin (n+1) → ℝ)
    (hs : Antitone σ) (hp : ∀ i, 0 ≤ σ i) :
    let H := factor (fun i ↦ √(σ i))
    H * H = factor σ ∧ ∀ i j, (√(σ 0) - √(σ (0 : Fin n).succ)) / (n+1 : ℝ) ≤ H i j := by
  dsimp only
  constructor
  · rw [factor_mul]
    congr 1
    funext i
    exact Real.mul_self_sqrt (hp i)
  · exact factor_floor _ (fun _ _ h ↦ Real.sqrt_le_sqrt (hs h)) (fun i ↦ Real.sqrt_nonneg (σ i))

/-- The actual factor pair rounds to the all-maximum product and realizes spectral alignment
whenever the ordered square-root gap exceeds half the dimension. -/
theorem allMaximum_of_spectral_gap [NeZero n] (σ : Fin (n+1) → ℝ)
    (hs : Antitone σ) (hp : ∀ i, 0 ≤ σ i)
    (hg : (n+1 : ℝ)/2 < √(σ 0) - √(σ (0 : Fin n).succ)) :
    Attainable (factor σ) (allMaximum (Fin (n+1))) ∧
      matrixLoss (factor σ) (allMaximum (Fin (n+1))) = ∑ i, (σ i - maximumValues n i)^2 := by
  obtain ⟨hprod, hfloor⟩ := nested_square_root σ hs hp
  have hgap : 1/2 < (√(σ 0) - √(σ (0 : Fin n).succ)) / (n+1 : ℝ) :=
    (lt_div_iff₀ (by positivity)).mpr (by linarith)
  refine ⟨(allMaximum_iff_positiveFactors _).mpr
    ⟨_, _, hprod, fun i j ↦ hgap.trans_le (hfloor i j), fun i j ↦ hgap.trans_le (hfloor i j)⟩, ?_⟩
  rw [← maximum_aligned, loss_at_alignment]

/-- The representative in the nested basis is an allowed two-sided rotation of the supplied
invertible target. Both rotations transport the singular frames to the same explicit basis. -/
theorem nested_outer_orbit (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ) (hK : IsUnit K) :
    ∃ L R : orthogonalGroup (Fin (n+1)) ℝ, factor (fun i : Fin (n+1) ↦ matrixSingularValue K i) =
      (L : Matrix _ _ ℝ) * K * (R : Matrix _ _ ℝ)ᵀ := by
  let σ (i : Fin (n+1)) := matrixSingularValue K i
  obtain ⟨U, V, h⟩ := orthogonal_decomposition K hK
  change K = (U : Matrix _ _ ℝ) * diagonal σ * (V : Matrix _ _ ℝ)ᵀ at h
  let Q : orthogonalGroup (Fin (n+1)) ℝ :=
    ⟨basisMatrix n, (mem_orthogonalGroup_iff _ ℝ).mpr (basis_rows n)⟩
  have hu := (mem_orthogonalGroup_iff' _ ℝ).mp U.property
  have hv := (mem_orthogonalGroup_iff' _ ℝ).mp V.property
  refine ⟨Q * star U, Q * star V, ?_⟩
  change factor σ = (basisMatrix n * (U : Matrix _ _ ℝ)ᵀ) * K *
    (basisMatrix n * (V : Matrix _ _ ℝ)ᵀ)ᵀ
  rw [h, Matrix.transpose_mul, Matrix.transpose_transpose]
  simp only [factor, Matrix.mul_assoc, ← Matrix.mul_assoc V.valᵀ V.val,
    ← Matrix.mul_assoc U.valᵀ U.val, hu, hv, Matrix.one_mul]

/-- Input-matrix form of the nested construction, giving actual outer rotations, rounded
factors and exact aligned loss from the first two Mathlib singular values. -/
theorem rotated_allMaximum_of_spectral_gap [NeZero n]
    (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ) (hK : IsUnit K)
    (hg : (n+1 : ℝ)/2 < √(matrixSingularValue K 0) - √(matrixSingularValue K 1)) :
    ∃ (L R : orthogonalGroup (Fin (n+1)) ℝ) (T : Matrix (Fin (n+1)) (Fin (n+1)) ℝ),
      T = (L : Matrix _ _ ℝ) * K * (R : Matrix _ _ ℝ)ᵀ ∧
      Attainable T (allMaximum (Fin (n+1))) ∧ matrixLoss T (allMaximum (Fin (n+1))) =
        ∑ i : Fin (n+1), (matrixSingularValue K i - maximumValues n i)^2 := by
  obtain ⟨L, R, horb⟩ := nested_outer_orbit K hK
  refine ⟨L, R, _, horb, ?_⟩
  exact allMaximum_of_spectral_gap _ (fun _ _ h ↦ (Matrix.toEuclideanLin K).singularValues_antitone h)
    (fun i ↦ matrixSingularValue_nonneg K i) hg

/-- In the original entry cube, spectral nearness of the maximum code forces the
strict square-root gap required by the nested square-root construction. -/
theorem in_range_gap [NeZero n] (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ)
    (hc : ∀ i j, |K i j| ≤ n+1) (hn : NearestMaximum K) :
    (n+1 : ℝ)/2 < √(matrixSingularValue K 0) - √(matrixSingularValue K 1) := by
  have hp : 0 < n := Nat.pos_of_ne_zero (NeZero.ne n)
  rcases (show n=1 ∨ n=2 ∨ 3≤n by omega) with rfl | rfl | h
  · norm_num at hc ⊢
    exact cube_gap_two K hc hn
  · norm_num at hc ⊢
    exact cube_gap_three K hc hn
  · exact cube_gap_large K h hc hn

/-- In-range all-maximum attainment. The hypothesis compares the genuine finite ternary
product alphabet in singular-value distance. The conclusion uses actual outer rotations
and real quantized factors, and gives equality to the singular-value distance of the code. -/
theorem in_range_allMaximum [NeZero n] (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ)
    (hK : IsUnit K) (hc : ∀ i j, |K i j| ≤ n+1) (hn : NearestMaximum K) :
    ∃ (L R : orthogonalGroup (Fin (n+1)) ℝ) (T : Matrix (Fin (n+1)) (Fin (n+1)) ℝ),
      T = (L : Matrix _ _ ℝ) * K * (R : Matrix _ _ ℝ)ᵀ ∧
      Attainable T (allMaximum (Fin (n+1))) ∧
      matrixLoss T (allMaximum (Fin (n+1))) = spectralDistance K (allMaximum (Fin (n+1))) := by
  obtain ⟨L, R, T, horb, hatt, hloss⟩ := rotated_allMaximum_of_spectral_gap K hK (in_range_gap K hc hn)
  refine ⟨L, R, T, horb, hatt, ?_⟩
  rw [hloss, spectralDistance]
  apply Finset.sum_congr rfl
  intro i _
  have hsite : matrixSingularValue (allMaximum (Fin (n+1))) i = maximumValues n i := by
    induction i using Fin.cases with
    | zero => simpa [maximumValues] using maximum_major n
    | succ i => rw [max_as_slab, slab_tail]; simp [maximumValues]
  rw [hsite]

end GaugeFloors.NestedDeterministic
