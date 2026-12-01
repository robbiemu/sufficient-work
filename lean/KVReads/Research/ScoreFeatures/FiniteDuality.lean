module

public import Mathlib.Analysis.Normed.Module.HahnBanach
public import Mathlib.Analysis.Normed.Group.Quotient
public import Mathlib.Analysis.Normed.Group.Constructions
public import Mathlib.LinearAlgebra.StdBasis
public import Mathlib.Analysis.Normed.Module.FiniteDimension
public import Mathlib.Topology.ContinuousMap.Compact
public import Mathlib.Tactic

/-! Finite sampling in the uniform norm and the annihilating dual functional on a sample. -/

@[expose] public section

namespace KVReads.Research.ScoreFeatures

open scoped BigOperators

/-- A coordinate representation of a norming functional on the quotient by `U`. -/
theorem finite_dual_witness {ι : Type*} [Fintype ι] (U : Submodule ℝ (ι → ℝ)) (v : ι → ℝ) :
    ∃ b : ι → ℝ, (∀ f ∈ U, ∑ i, b i * f i = 0) ∧ ∑ i, |b i| ≤ 1 ∧
      ∑ i, b i * v i = ‖(U.mkQ v)‖ := by
  classical
  obtain ⟨g, hg, hx⟩ := exists_dual_vector'' ℝ (U.mkQ v)
  let L := g.toLinearMap.comp U.mkQ
  let b : ι → ℝ := fun i ↦ L (Pi.single i 1)
  have hrep (f : ι → ℝ) : ∑ i, b i * f i = L f := by
    conv_rhs => rw [← Finset.univ_sum_single f, map_sum]
    apply Finset.sum_congr rfl
    intro i hi
    have he : Pi.single i (f i) = f i • (Pi.single i 1 : ι → ℝ) := by
      simpa using (Pi.single_smul (f := fun _ : ι ↦ ℝ) i (f i) (1 : ℝ))
    rw [he, map_smul, smul_eq_mul]
    exact mul_comm _ _
  let z : ι → ℝ := fun i ↦ if 0 ≤ b i then 1 else -1
  have hz : ‖z‖ ≤ 1 := (pi_norm_le_iff_of_nonneg (by norm_num)).2 (fun i ↦ by
    by_cases h : 0 ≤ b i <;> simp [z, h])
  refine ⟨b, fun f hf ↦ ?_, ?_, ?_⟩
  · rw [hrep]
    change g (Submodule.Quotient.mk f) = 0
    rw [(Submodule.Quotient.mk_eq_zero U).2 hf, map_zero]
  · have hpos : ∑ i, |b i| = L z := by
      rw [← hrep]
      apply Finset.sum_congr rfl
      intro i _
      by_cases h : 0 ≤ b i
      · simp [abs_of_nonneg h, z, h]
      · simp [abs_of_neg (lt_of_not_ge h), z, h]
    rw [hpos]
    have hnorm := g.le_opNorm (U.mkQ z)
    have hq := Submodule.Quotient.norm_mk_le U z
    change g (U.mkQ z) ≤ 1
    calc
      g (U.mkQ z) ≤ ‖g (U.mkQ z)‖ := le_abs_self _
      _ ≤ ‖g‖ * ‖U.mkQ z‖ := hnorm
      _ ≤ 1 * 1 := mul_le_mul hg (hq.trans hz) (norm_nonneg _) zero_le_one
      _ = 1 := one_mul _
  · rw [hrep]
    simpa [L] using hx

/-- A single finite evaluation set nearly norms every vector in a finite-dimensional space. -/
theorem exists_finite_norming {X : Type*} [TopologicalSpace X] [CompactSpace X]
    (V : Submodule ℝ C(X, ℝ)) [FiniteDimensional ℝ V] {η : ℝ}
    (hη : 0 ≤ η) (hη' : η < 1) :
    ∃ S : Finset X, ∀ f : V, f ≠ 0 → ∃ x ∈ S, η * ‖f‖ < |(f : C(X, ℝ)) x| := by
  classical
  let U (x : X) : Set V := {f | η < ‖(f : C(X, ℝ)) x‖}
  have hU (x : X) : IsOpen (U x) :=
    isOpen_lt continuous_const ((continuous_eval_const x : Continuous (fun f : C(X, ℝ) ↦ f x)).comp
      continuous_subtype_val).norm
  have hc : Metric.sphere (0 : V) 1 ⊆ ⋃ x, U x := by
    intro f hf
    have hnorm : ‖f‖ = 1 := by simpa [Metric.mem_sphere] using hf
    apply Set.mem_iUnion.mpr
    by_contra! h
    have hle (x : X) : ‖(f : C(X, ℝ)) x‖ ≤ η := le_of_not_gt (h x)
    have hv := ((f : C(X, ℝ)).norm_le hη).2 hle
    change ‖f‖ ≤ η at hv
    linarith
  let := FiniteDimensional.proper ℝ V
  obtain ⟨S, hS⟩ := (isCompact_sphere (0 : V) 1).elim_finite_subcover U hU hc
  refine ⟨S, fun f hf ↦ ?_⟩
  let g : V := (‖f‖⁻¹ : ℝ) • f
  have hp := norm_pos_iff.mpr hf
  have hnorm : ‖g‖ = 1 := by
    simp [g, norm_smul]
    exact inv_mul_cancel₀ hp.ne'
  have hmem : g ∈ Metric.sphere (0 : V) 1 := by simpa [Metric.mem_sphere] using hnorm
  obtain ⟨i, hi⟩ := Set.mem_iUnion.mp (hS hmem)
  obtain ⟨hiS, hiU⟩ := Set.mem_iUnion.mp hi
  refine ⟨i, hiS, ?_⟩
  change η < |‖f‖⁻¹ * (f : C(X, ℝ)) i| at hiU
  have ha : |(‖f‖⁻¹ : ℝ)| = ‖f‖⁻¹ := abs_of_nonneg (inv_nonneg.mpr (norm_nonneg f))
  have he : |‖f‖⁻¹ * (f : C(X, ℝ)) i| = |(f : C(X, ℝ)) i| / ‖f‖ := by
    calc
      _ = |(‖f‖⁻¹ : ℝ)| * |(f : C(X, ℝ)) i| := abs_mul _ _
      _ = ‖f‖⁻¹ * |(f : C(X, ℝ)) i| := congrArg (· * |(f : C(X, ℝ)) i|) ha
      _ = _ := (div_eq_inv_mul ..).symm
  exact (lt_div_iff₀ hp).mp (hiU.trans_eq he)

end KVReads.Research.ScoreFeatures
