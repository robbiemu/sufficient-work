module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Exact responses of signed templates supported on maximal rank-one rectangles. -/

@[expose] public section
noncomputable section

namespace WalshSigns.FlatTemplates

open Finset Matrix

variable {d : ℕ} {A : Matrix (Fin d) (Fin d) ℝ} {s : Fin d → ℝ}

/-- A sign template restricted to the columns in `C` has squared response norm
`d * C.card`. Only the column Gram identity is required. -/
private theorem energy (hA : Aᵀ * A = (d : ℝ) • 1)
    (hs : ∀ j, |s j| = 1) (C : Finset (Fin d)) :
    ∑ i, (∑ j ∈ C, A i j * s j) ^ 2 = (d : ℝ) * C.card := by
  let v : Fin d → ℝ := fun j => if j ∈ C then s j else 0
  have hv : v ⬝ᵥ v = (C.card : ℝ) := by
    have hsq (j : Fin d) : s j * s j = 1 := by
      rw [← sq, ← sq_abs, hs, one_pow]
    simp [dotProduct, v, hsq]
  have hrow (i : Fin d) : (A *ᵥ v) i = ∑ j ∈ C, A i j * s j := by
    simp [mulVec, dotProduct, v, mul_ite]
  have h := dotProduct_mulVec v Aᵀ (A *ᵥ v)
  rw [mulVec_mulVec, hA, smul_mulVec, one_mulVec, dotProduct_smul, smul_eq_mul,
      hv, vecMul_transpose, dotProduct] at h
  simpa only [hrow, sq] using h.symm

/-- A template giving a constant signed product on each row of a rectangle
of area `d` has zero response everywhere outside that rectangle. -/
theorem rectangle_response (hA : Aᵀ * A = (d : ℝ) • 1)
    (hs : ∀ j, |s j| = 1) (Y C : Finset (Fin d)) (harea : Y.card * C.card = d)
    (phase : Fin d → ℝ) (hphase : ∀ i ∈ Y, |phase i| = 1)
    (hagree : ∀ i ∈ Y, ∀ j ∈ C, A i j * s j = phase i) (i : Fin d) :
    (∑ j ∈ C, A i j * s j) = if i ∈ Y then C.card * phase i else 0 := by
  have inside (p : Fin d) (hp : p ∈ Y) :
      ∑ j ∈ C, A p j * s j = C.card * phase p := by
    rw [sum_congr rfl (hagree p hp), sum_const, nsmul_eq_mul]
  by_cases hi : i ∈ Y
  · rw [ite_eq_left hi, inside i hi]
  rw [ite_eq_right hi]
  have hexact : ∑ p ∈ Y, (∑ j ∈ C, A p j * s j) ^ 2 = (d : ℝ) * C.card := by
    have hterm (p : Fin d) (hp : p ∈ Y) :
        (∑ j ∈ C, A p j * s j) ^ 2 = (C.card : ℝ) ^ 2 := by
      rw [inside p hp, mul_pow, ← sq_abs (phase p), hphase p hp, one_pow, mul_one]
    rw [sum_congr rfl hterm, sum_const, nsmul_eq_mul, sq, ← mul_assoc,
      ← Nat.cast_mul, harea]
  have htotal := energy hA hs C
  rw [← sum_add_sum_compl Y, hexact, add_eq_left] at htotal
  have hzero := (sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _)).mp htotal
  exact sq_eq_zero_iff.mp (hzero i (mem_compl.mpr hi))

variable {ι : Type*}

/-- The mask multiplies its sign template by one orientation per fiber. -/
def orient (block : Fin d → ι) (s : Fin d → ℝ) (w : ι → ℝ) : Fin d → ℝ :=
  fun j => s j * w (block j)

theorem orient_sign (block : Fin d → ι) (hs : ∀ j, |s j| = 1)
    {w : ι → ℝ} (hw : ∀ b, |w b| = 1) (j : Fin d) : |orient block s w j| = 1 := by
  rw [orient, abs_mul, hs, hw, one_mul]

variable [Fintype ι] [DecidableEq ι]

/-- Only the fibers assigned to the current row contribute. Their phases can
be oriented independently. The row sets need not be disjoint. -/
theorem oriented_response (hA : Aᵀ * A = (d : ℝ) • 1) (hs : ∀ j, |s j| = 1)
    (block : Fin d → ι) (Y : ι → Finset (Fin d))
    (harea : ∀ b, (Y b).card * #{j | block j = b} = d)
    (phase : ι → Fin d → ℝ) (hphase : ∀ b, ∀ i ∈ Y b, |phase b i| = 1)
    (hagree : ∀ b, ∀ i ∈ Y b, ∀ j, block j = b → A i j * s j = phase b i)
    (w : ι → ℝ) (i : Fin d) :
    (A *ᵥ orient block s w) i =
      ∑ b, if i ∈ Y b then (#{j | block j = b} : ℝ) * phase b i * w b else 0 := by
  rw [mulVec, dotProduct, ← sum_fiberwise univ block]
  refine sum_congr rfl ?_
  intro b _
  let C : Finset (Fin d) := {j | block j = b}
  have hterm (j : Fin d) (hj : j ∈ C) :
      A i j * orient block s w j = A i j * s j * w b := by
    rw [orient, (mem_filter.mp hj).2, mul_assoc]
  rw [sum_congr rfl hterm, ← sum_mul, rectangle_response hA hs (Y b) C (harea b)
    (phase b) (hphase b) (fun p hp j hj => hagree b p hp j (mem_filter.mp hj).2)]
  simp only [C, ite_mul, zero_mul]

/-- Copy the representative of the assigned row class on each column fiber. -/
def representativeMask (A : Matrix (Fin d) (Fin d) ℝ) (block : Fin d → ι)
    (rep : ι → Fin d) : Fin d → ℝ := fun j => A (rep (block j)) j

/-- For one width-`t` fiber per row class the representative mask is exactly
flat. The product hypothesis says that the class agrees up to sign on its
assigned fiber. No information on the other rectangles is needed. -/
theorem representative_flat (hA : Aᵀ * A = (d : ℝ) • 1)
    (hsign : ∀ i j, |A i j| = 1) (t : ℕ) (block group : Fin d → ι)
    (hwidth : ∀ b, #{j | block j = b} = t)
    (harea : ∀ b, #{i | group i = b} * t = d)
    (rep : ι → Fin d) (phase : Fin d → ℝ) (hphase : ∀ i, |phase i| = 1)
    (hagree : ∀ i j, block j = group i → A i j * A (rep (group i)) j = phase i) :
    (∀ j, |representativeMask A block rep j| = 1) ∧
    ∀ i, |(A *ᵥ representativeMask A block rep) i| = (t : ℝ) := by
  let s := representativeMask A block rep
  have hs : ∀ j, |s j| = 1 := fun j => hsign _ j
  refine ⟨hs, fun i => ?_⟩
  have h := oriented_response hA hs block (fun b => {p | group p = b})
    (fun b => by rw [hwidth, harea]) (fun _ => phase) (fun _ p _ => hphase p)
    (by
      intro b p hp j hj
      have hbj := hj.trans (mem_filter.mp hp).2.symm
      simpa only [s, representativeMask, hbj] using hagree p j hbj)
    (fun _ => 1) i
  have heq : orient block s (fun _ => 1) = s := by
    funext j
    exact mul_one _
  rw [heq] at h
  change |(A *ᵥ s) i| = _
  rw [h]
  simp [hwidth, abs_mul, hphase]

#print axioms rectangle_response
#print axioms orient_sign
#print axioms oriented_response
#print axioms representative_flat

end WalshSigns.FlatTemplates
