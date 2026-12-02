module

public import FixedGridQuantization.Determinant
import Mathlib.LinearAlgebra.Matrix.SchurComplement
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Exact determinant floor for a positive diagonal perturbation of an all-ones matrix. -/

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

noncomputable def twoLevel (δ s : ℝ) : Matrix n n ℝ :=
  δ • (1 : Matrix n n ℝ) + s • Matrix.of (fun _ _ ↦ 1)

omit [Nonempty n] in
/-- Multiplication in the two-dimensional span of the identity and all-ones matrix. -/
theorem twoLevel_mul (a b c d : ℝ) :
    twoLevel (n := n) a b * twoLevel c d =
      twoLevel (a*c) (a*d + b*c + (Fintype.card n : ℝ)*b*d) := by
  let J : Matrix n n ℝ := Matrix.of fun _ _ ↦ 1
  have hJ : J * J = (Fintype.card n : ℝ) • J := by
    ext i j
    simp [J, Matrix.mul_apply]
  change (a • 1 + b • J) * (c • 1 + d • J) = (a*c) • 1 + _ • J
  simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul,
    Matrix.one_mul, Matrix.mul_one, hJ, smul_add, smul_smul]
  ext i j
  simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
  ring

omit [Nonempty n] in
private theorem twoLevel_square (δ s : ℝ) :
    twoLevel (n := n) δ s * twoLevel δ s =
      twoLevel (δ ^ 2) (2 * δ * s + (Fintype.card n : ℝ) * s ^ 2) := by
  rw [twoLevel_mul, sq]
  congr 1
  ring

omit [Nonempty n] in
theorem twoLevel_rowSum (δ s : ℝ) (i : n) :
    ∑ j, twoLevel (n := n) δ s i j = δ + (Fintype.card n : ℝ) * s := by
  simp [twoLevel, Matrix.add_apply, Matrix.one_apply, mul_ite, Finset.sum_add_distrib]

theorem twoLevel_det (δ s : ℝ) (hδ : δ ≠ 0) :
    (twoLevel (n := n) δ s).det = (δ + (Fintype.card n : ℝ) * s) * δ ^ (Fintype.card n - 1) := by
  let C : Matrix n Unit ℝ := Matrix.replicateCol Unit (fun _ ↦ s / δ)
  let R : Matrix Unit n ℝ := Matrix.replicateRow Unit (fun _ ↦ 1)
  have he : twoLevel (n := n) δ s = δ • (1 + C * R) := by
    ext i j
    simp only [twoLevel, Matrix.add_apply, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul,
      mul_one, C, R, Matrix.mul_apply, Matrix.replicateCol_apply, Matrix.replicateRow_apply,
      Fintype.sum_unique]
    field_simp [hδ]
  rw [he, Matrix.det_smul]
  dsimp only [C, R]
  rw [Matrix.det_one_add_replicateCol_mul_replicateRow]
  simp only [dotProduct, one_mul, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  have hc := Fintype.card_pos (α := n)
  have hp : δ ^ Fintype.card n = δ ^ (Fintype.card n - 1) * δ := by
    nth_rw 1 [show Fintype.card n = (Fintype.card n - 1) + 1 by omega]
    rw [pow_succ]
  rw [hp]
  field_simp [hδ]

/-- The common floor for the symmetric two-level family is both a universal bound
and attained by its explicit positive square root. -/
theorem symmetric_exact_floor (δ s : ℝ) (hδ : 0 < δ) (hs : 0 < s)
    (hsize : 2 ≤ Fintype.card n) :
    let k : ℝ := Fintype.card n
    let m := δ + k * s
    let floor := ((√m - √δ) / k) ^ 2
    IsGreatest {t : ℝ | ∃ X Y : Matrix n n ℝ, X * Y = twoLevel δ s ∧
        Above X 0 ∧ Above Y 0 ∧ ∀ i j l, t ≤ X i j * Y j l} floor := by
  dsimp only
  let k : ℝ := Fintype.card n
  let m := δ + k * s
  let h := (√m - √δ) / k
  change IsGreatest _ (h ^ 2)
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hm : 0 < m := add_pos hδ (mul_pos hk hs)
  have hgap : √δ < √m := Real.sqrt_lt_sqrt hδ.le (lt_add_of_pos_right _ (mul_pos hk hs))
  have hh : 0 < h := div_pos (sub_pos.mpr hgap) hk
  refine ⟨?_, ?_⟩
  · let H := twoLevel (n := n) (√δ) h
    have hH (i j : n) : h ≤ H i j := by
      change h ≤ √δ * (1 : Matrix n n ℝ) i j + h * 1
      by_cases he : i = j <;> simp [Matrix.one_apply, he, Real.sqrt_nonneg δ]
    refine ⟨H, H, ?_, fun i j ↦ hh.trans_le (hH i j), fun i j ↦ hh.trans_le (hH i j), ?_⟩
    · change twoLevel (√δ) h * twoLevel (√δ) h = twoLevel δ s
      rw [twoLevel_square, Real.sq_sqrt hδ.le]
      congr 1
      change 2 * √δ * h + k * h ^ 2 = s
      have he : √δ + k * h = √m := by
        dsimp [h]
        field_simp [hk.ne']
        ring
      have hsq : (√δ + k * h) ^ 2 = m := by rw [he, Real.sq_sqrt hm.le]
      have hδsq := Real.sq_sqrt hδ.le
      dsimp only [m] at hsq
      have hfactor : k * (2 * √δ * h + k * h ^ 2) = k * s := by linarith [hsq, hδsq]
      exact mul_left_cancel₀ hk.ne' hfactor
    · intro i j l
      rw [pow_two]
      exact mul_le_mul (hH i j) (hH j l) hh.le (hh.trans_le (hH i j)).le
  · rintro t ⟨X, Y, hXY, hX, hY, hfloor⟩
    by_cases ht : 0 ≤ t
    · have hrows (i : n) : ∑ j, (X * Y) i j = m := by rw [hXY, twoLevel_rowSum]
      obtain ⟨hcap, hdet⟩ := constantRows_det_bound X Y hX hY ht hfloor hrows
      rw [hXY, twoLevel_det δ s hδ.ne'] at hdet
      change |m * δ ^ (Fintype.card n - 1)| ≤ _ at hdet
      rw [abs_of_nonneg (mul_nonneg hm.le (pow_nonneg hδ.le _))] at hdet
      have hpow := le_of_mul_le_mul_left hdet hm
      have hδpow : δ ^ (Fintype.card n - 1) = (√δ) ^ (2 * (Fintype.card n - 1)) := by
        rw [pow_mul, Real.sq_sqrt hδ.le]
      rw [hδpow] at hpow
      have hroot : √δ ≤ √m - k * √t := by
        by_contra! hlt
        have hstrict := pow_lt_pow_left₀ hlt (sub_nonneg.mpr hcap)
          (show 2 * (Fintype.card n - 1) ≠ 0 by omega)
        exact (not_lt_of_ge hpow) hstrict
      have hle : √t ≤ h := by
        apply (le_div_iff₀ hk).mpr
        linarith [mul_comm k (√t)]
      simpa only [Real.sq_sqrt ht] using pow_le_pow_left₀ (Real.sqrt_nonneg _) hle 2
    · exact (le_of_not_ge ht).trans (sq_nonneg h)

end FixedGridQuantization
