module

public import FixedGridQuantization.Scalar.Basic
public import Mathlib.LinearAlgebra.Matrix.Dual
import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.Tactic.Abel

/-! The orbit of a row and column with nonzero pairing.
Split each space into the distinguished line and the kernel of the row. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

variable {k : ℕ}

/-- Standard coordinates turn a linear automorphism and its inverse into a matrix unit. -/
noncomputable def matrixGauge (e : Vec k ≃ₗ[ℝ] Vec k) : Gauge k where
  val := LinearMap.toMatrix' e.toLinearMap
  inv := LinearMap.toMatrix' e.symm.toLinearMap
  val_inv := by rw [← LinearMap.toMatrix'_comp]; simp
  inv_val := by rw [← LinearMap.toMatrix'_comp]; simp

theorem matrixGauge_row (e : Vec k ≃ₗ[ℝ] Vec k) (a : Vec k) :
    a ᵥ* (matrixGauge e).val =
      (dotProductEquiv ℝ (Fin k)).symm ((dotProductEquiv ℝ (Fin k) a).comp e.toLinearMap) := by
  funext j
  rfl

theorem matrixGauge_column (e : Vec k ≃ₗ[ℝ] Vec k) (b : Vec k) :
    (matrixGauge e)⁻¹.val *ᵥ b = e.symm b :=
  LinearMap.toMatrix'_mulVec _ _

/-- A scalar is the coefficient along the distinguished vector; the remaining
component is in the kernel of the row. -/
private noncomputable def assemble (f : Module.Dual ℝ (Vec k)) (v : Vec k) :
    ℝ × LinearMap.ker f →ₗ[ℝ] Vec k :=
  ((LinearMap.id : ℝ →ₗ[ℝ] ℝ).smulRight v).coprod (LinearMap.ker f).subtype

private noncomputable def lineAndKernel (f : Module.Dual ℝ (Vec k)) (v : Vec k) (h : f v ≠ 0) :
    (ℝ × LinearMap.ker f) ≃ₗ[ℝ] Vec k := by
  apply LinearEquiv.ofBijective (assemble f v)
  constructor
  · rintro ⟨r, x⟩ ⟨s, y⟩ he
    change r • v + (x : Vec k) = s • v + (y : Vec k) at he
    have hf (z : LinearMap.ker f) : f (z : Vec k) = 0 := z.property
    have hrs : r * f v = s * f v := by simpa [hf] using congrArg f he
    obtain rfl := mul_right_cancel₀ h hrs
    exact Prod.ext rfl (Subtype.ext (add_left_cancel he))
  · intro w
    let r := f w / f v
    have hz : w - r • v ∈ LinearMap.ker f := by
      simp [LinearMap.mem_ker, r, h]
    exact ⟨(r, ⟨_, hz⟩), by change r • v + (w - r • v) = w; abel⟩

private theorem lineAndKernel_apply (f : Module.Dual ℝ (Vec k)) (v : Vec k) (h : f v ≠ 0)
    (p : ℝ × LinearMap.ker f) : lineAndKernel f v h p = p.1 • v + (p.2 : Vec k) := rfl

private theorem row_on_lineAndKernel (f : Module.Dual ℝ (Vec k)) (v : Vec k) (h : f v ≠ 0)
    (p : ℝ × LinearMap.ker f) : f (lineAndKernel f v h p) = p.1 * f v := by
  have hz : f (p.2 : Vec k) = 0 := p.2.property
  simp [lineAndKernel_apply, hz]

/-- For a nonzero contraction all real factorizations are related by an actual
invertible gauge matrix, with the row and column actions used by the objective. -/
theorem exists_gauge_of_pairing {a b x y : Vec k}
    (hpair : dotProduct x y = dotProduct a b) (hc : dotProduct a b ≠ 0) :
    ∃ G : Gauge k, a ᵥ* G.val = x ∧ G⁻¹.val *ᵥ b = y := by
  let fa := dotProductEquiv ℝ (Fin k) a
  let fx := dotProductEquiv ℝ (Fin k) x
  have ha : fa b ≠ 0 := hc
  have hx : fx y ≠ 0 := hpair.trans_ne hc
  have ha' : fa ≠ 0 := fun he => ha (by rw [he]; rfl)
  have hx' : fx ≠ 0 := fun he => hx (by rw [he]; rfl)
  let H := LinearEquiv.ofFinrankEq (LinearMap.ker fx) (LinearMap.ker fa)
    (Nat.add_right_cancel ((Module.Dual.finrank_ker_add_one_of_ne_zero hx').trans
      (Module.Dual.finrank_ker_add_one_of_ne_zero ha').symm))
  let X := lineAndKernel fx y hx
  let A := lineAndKernel fa b ha
  let e := X.symm.trans (((LinearEquiv.refl ℝ ℝ).prodCongr H).trans A)
  have hrow (w : Vec k) : fa (e w) = fx w := by
    obtain ⟨p, rfl⟩ := X.surjective w
    simp only [e, LinearEquiv.trans_apply, LinearEquiv.symm_apply_apply,
      LinearEquiv.prodCongr_apply, LinearEquiv.refl_apply]
    change fa (A (p.1, H p.2)) = fx (X p)
    rw [row_on_lineAndKernel, row_on_lineAndKernel]
    exact congrArg (p.1 * ·) hpair.symm
  have hcol : e y = b := by
    have hy : X.symm y = (1, 0) := by
      apply X.symm_apply_eq.mpr
      simp [X, lineAndKernel_apply]
    simp [e, hy, A, lineAndKernel_apply]
  refine ⟨matrixGauge e, ?_, ?_⟩
  · rw [matrixGauge_row]
    apply (dotProductEquiv ℝ (Fin k)).symm_apply_eq.mpr
    apply LinearMap.ext
    intro w
    exact hrow w
  · rw [matrixGauge_column]
    exact e.symm_apply_eq.mpr hcol.symm

end FixedGridQuantization.Scalar
