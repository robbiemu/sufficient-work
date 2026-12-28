module

public import SharedAxes.Plane.Oriented
public import SharedAxes.Plane.Joint
public import SharedAxes.Plane.Extend
public import SharedAxes.Attainment
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Transport the private optimum between a coordinate plane and the ambient
output space. Compression works for any fixed policy. Extension keeps the
whole range of the supplied factor coordinate for the common gauge. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Matrix Finset Real

variable {m n k : ℕ}

open GaugeFloors.Stochastic

variable {a b : ℕ} {U : Matrix (Fin m) (Fin 2) ℝ}
    {C : Matrix (Fin m) (Fin n) ℝ}

/-- The two proposed left singular directions are orthonormal eigenvectors
in the original output coordinates, including the padded zero direction. -/
theorem eigen_frame (hu : Uᵀ * U = 1) (hc : U * (Uᵀ * C) = C) (s : Spectrum (Uᵀ * C)) :
    (U * s.axes.val)ᵀ * (U * s.axes.val) = 1 ∧
    gram C * (U * s.axes.val) = (U * s.axes.val) * diagonal ![s.a^2, s.b^2] := by
  constructor
  · rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Uᵀ, hu, Matrix.one_mul,
      axes_transpose_mul]
  · have hg : gram C = U * gram (Uᵀ * C) * Uᵀ := by
      unfold gram
      rw [← Matrix.mul_assoc, hc, Matrix.mul_assoc, ← transpose_mul, hc]
    rw [hg, ← s.eq]
    simp only [inBasis, Matrix.mul_assoc, ← Matrix.mul_assoc Uᵀ U, hu,
      ← Matrix.mul_assoc s.axes.val s.axes.valᵀ, axes_mul_transpose, Matrix.one_mul]

theorem leading_angle (hu : Uᵀ * U = 1) (P Q : Axes 2) :
    angle P Q = arccos |(U * P.val).col 0 ⬝ᵥ (U * Q.val).col 0| := by
  change _ = arccos |((U * P.val)ᵀ * (U * Q.val)) 0 0|
  rw [angle,transpose_mul,Matrix.mul_assoc,← Matrix.mul_assoc Uᵀ,hu,Matrix.one_mul]

theorem energy (hu : Uᵀ * U = 1) (hc : U * (Uᵀ * C) = C) (s : Spectrum (Uᵀ * C)) :
    pairing C C = s.a^2 + s.b^2 := by
  simpa only [hc] using (isometry_pairing U hu (Uᵀ * C)).trans s.energy

theorem floor (hu : Uᵀ * U = 1) (hc : U * (Uᵀ * C) = C) (s : Spectrum (Uᵀ * C))
    (hs : s.b < s.a) : d s.a s.b 0 = nuclearFloor C := by
  have hn : nuclearNorm C = s.a + s.b := by
    simpa only [hc] using (isometry_nuclear U hu (Uᵀ * C)).trans s.nuclear
  rw [d_zero s.nonneg hs,nuclearFloor,hn,energy hu hc s,sub_add_eq_sub_sub]

private theorem lower_of_compression (hu : Uᵀ * U = 1) (hc : U * (Uᵀ * C) = C)
    (s : Spectrum (Uᵀ * C)) (hs : s.b < s.a) (L : Axes m) (P : Axes 2)
    (reduced : ∀ Z : Matrix (Fin 2) (Fin n) ℝ,
      entrySum (P.valᵀ * Z) ≤ entrySum (L.valᵀ * U * Z)) (Q : Axes n) :
    d s.a s.b (gap P s.axes) ≤ entrywiseVarianceFloor (inAxes L C Q) := by
  have low := (oriented_minimum s hs P).2 (Set.mem_range_self Q)
  have h := reduced (Uᵀ * C * Q.val)
  rw [← Matrix.mul_assoc P.valᵀ, ← Matrix.mul_assoc (L.valᵀ * U),
    Matrix.mul_assoc L.valᵀ, hc] at h
  rw [entryFloor_inAxes,energy hu hc s,d,← sub_add_eq_sub_sub]
  exact sub_le_sub (low.trans h) le_rfl

private theorem fee_of_extension (hu : Uᵀ * U = 1) (hc : U * (Uᵀ * C) = C)
    (s : Spectrum (Uᵀ * C)) (hs : s.b < s.a) (L : Axes m) (P : Axes 2)
    (extended : ∀ Z : Matrix (Fin 2) (Fin n) ℝ,
      entrySum (L.valᵀ * (U * P.val) * Z) = entrySum Z) :
    ∃ Q : Axes n, entrywiseVarianceFloor (inAxes L C Q) = d s.a s.b (gap P s.axes) := by
  obtain ⟨Q,hQ⟩ := (oriented_minimum s hs P).1
  have h := extended (inAxes P (Uᵀ * C) Q)
  have he : U * P.val * inAxes P (Uᵀ * C) Q = C * Q.val := by
    simp only [inAxes, Matrix.mul_assoc, ← Matrix.mul_assoc P.val P.valᵀ,
      axes_mul_transpose, Matrix.one_mul]
    rw [← Matrix.mul_assoc Uᵀ, ← Matrix.mul_assoc, hc]
  rw [Matrix.mul_assoc,he, ← Matrix.mul_assoc] at h
  refine ⟨Q,?_⟩
  rw [entryFloor_inAxes,energy hu hc s,d,← sub_add_eq_sub_sub]
  exact congrArg (fun z ↦ z - (s.a^2 + s.b^2)) (h.trans hQ)

variable {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ}

/-- Every actual design admits a *single* compressed output basis improving
the entrywise bounds for both private tasks. -/
theorem compress_policy (f : Frame (A * B) (A * D))
    (s : Spectrum (f.Uᵀ * (A * B))) (t : Spectrum (f.Uᵀ * (A * D)))
    (hs : s.b < s.a) (ht : t.b < t.a) (pol : Policy A B D) :
    ∃ P : Axes 2, d s.a s.b (gap P s.axes) ≤ pol.lossOne ∧
      d t.a t.b (gap P t.axes) ≤ pol.lossTwo := by
  have hi : (pol.output.valᵀ * f.U)ᵀ * (pol.output.valᵀ * f.U) = 1 := by
    simp only [transpose_mul, transpose_transpose, Matrix.mul_assoc,
      ← Matrix.mul_assoc pol.output.val pol.output.valᵀ, axes_mul_transpose, Matrix.one_mul, f.iso]
  obtain ⟨P,hP⟩ := compress_columns _ hi
  exact ⟨P,
    (lower_of_compression f.iso f.first s hs pol.output P hP pol.rightOne).trans
      (entryFloor_le_coupledRisk _ _ _ pol.meanOne),
    (lower_of_compression f.iso f.second t ht pol.output P hP pol.rightTwo).trans
      (entryFloor_le_coupledRisk _ _ _ pol.meanTwo)⟩

/-- Conversely, extend any plane basis through the image of A, optimize
both private bases, and realize the two charges with a common gauge. -/
theorem extend_policy (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (f : Frame (A * B) (A * D))
    (s : Spectrum (f.Uᵀ * (A * B))) (t : Spectrum (f.Uᵀ * (A * D)))
    (hs : s.b < s.a) (ht : t.b < t.a) (P : Axes 2) :
    ∃ pol : Policy A B D, pol.lossOne = d s.a s.b (gap P s.axes) ∧
      pol.lossTwo = d t.a t.b (gap P t.axes) := by
  have hi : (f.U * P.val)ᵀ * (f.U * P.val) = 1 := by
    rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc f.Uᵀ, f.iso, Matrix.one_mul,
      axes_transpose_mul]
  have hspan (E : Matrix (Fin m) (Fin m) ℝ) (e : E * A = A) :
      E * (f.U * P.val) = f.U * P.val := by
    rw [← Matrix.mul_assoc, f.span E (by rw [← Matrix.mul_assoc,e]) (by rw [← Matrix.mul_assoc,e])]
  obtain ⟨L,v,H,hfix,hlift,he⟩ := extend_axes A _ hi hspan
  obtain ⟨Q,hQ⟩ := fee_of_extension f.iso f.first s hs L P he
  obtain ⟨R,hR⟩ := fee_of_extension f.iso f.second t ht L P he
  obtain ⟨pol,_,_,_,l₁,l₂⟩ := realize_entry_floors A B D hB hD L Q R v H hfix hlift
  exact ⟨pol,l₁.trans hQ,l₂.trans hR⟩

end SharedAxes.Plane
