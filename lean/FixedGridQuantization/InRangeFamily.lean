module

public import FixedGridQuantization.AlphabetInequality.Deficits
public import FixedGridQuantization.Determinant.Symmetric
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The explicit high-dimensional in-range family and its alphabet margin. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

noncomputable def inRangeFamily : Matrix n n ℝ :=
  let k : ℝ := Fintype.card n
  (1 - 1 / (100 * k)) • twoLevel (- (7 * k / 20)) k

omit [Nonempty n] in
private theorem scaledDeficit_expansion (Z : Matrix n n ℝ) (a d : ℝ) :
    let k : ℝ := Fintype.card n
    let K := a • twoLevel (-d) k
    let D (i j : n) := k - Z i j
    matrixLoss K Z - matrixLoss K (allMaximum n) =
      matrixLoss (allMaximum n) Z -
        2 * k * (1 - a) * (∑ i, ∑ j, D i j) - 2 * a * d * (∑ i, D i i) := by
  let k : ℝ := Fintype.card n
  let K : Matrix n n ℝ := a • twoLevel (-d) k
  let D (i j : n) := k - Z i j
  let I (i j : n) : ℝ := if i = j then 1 else 0
  change matrixLoss K Z - matrixLoss K (allMaximum n) = _
  have hK (i j : n) : K i j = a * (k - d * I i j) := by
    simp only [K, twoLevel, Matrix.add_apply, Matrix.smul_apply, Matrix.of_apply, Matrix.one_apply,
      smul_eq_mul, I, mul_one, neg_mul]
    ring
  have hsingle (i j : n) :
      (K i j - Z i j) ^ 2 - (K i j - k) ^ 2 =
        D i j ^ 2 - 2 * k * (1 - a) * D i j - 2 * a * d * (I i j * D i j) := by
    rw [hK i j]
    dsimp [D]
    ring
  have hId (i : n) : ∑ j, I i j * D i j = D i i := by
    simp [I, ite_mul]
  simp only [matrixLoss, allMaximum, Matrix.of_apply]
  rw [← Finset.sum_sub_distrib]
  calc
    _ = ∑ i, ∑ j, (D i j ^ 2 - 2 * k * (1 - a) * D i j - 2 * a * d * (I i j * D i j)) := by
      refine Finset.sum_congr rfl fun i _ ↦ ?_
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ ↦ hsingle i j
    _ = _ := by
      change _ = (∑ i, ∑ j, D i j ^ 2) - 2 * k * (1 - a) * (∑ i, ∑ j, D i j) -
        2 * a * d * (∑ i, D i i)
      simp_rw [Finset.sum_sub_distrib, ← Finset.mul_sum, hId]

/-- Every alternative symbol has a quantitative gap above the unique nearest alphabet product. -/
theorem inRangeFamily_alphabet_margin (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) (hne : Z ≠ allMaximum n) :
    matrixLoss (inRangeFamily (n := n)) (allMaximum n) + (7 / 150 : ℝ) * Fintype.card n ≤
      matrixLoss inRangeFamily Z := by
  let k : ℝ := Fintype.card n
  let a := 1 - 1 / (100 * k)
  let d := 7 * k / 20
  let D (i j : n) := k - Z i j
  let S := ∑ i, ∑ j, D i j
  let T := ∑ i, D i i
  let E := matrixLoss (allMaximum n) Z
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have htr : 3 / 4 * k * T ≤ E := ternary_product_alphabet_inequality Z hZ
  obtain ⟨U, V, hU, hV, hUV⟩ := hZ
  have hlow : k ≤ E := by
    dsimp [E]
    rw [← hUV]
    exact productDeficit_count U V hU hV (fun h ↦ hne (hUV.symm.trans h))
  have hS : S ≤ E := by
    dsimp [S, D, E]
    rw [← hUV]
    simp only [matrixLoss, allMaximum, Matrix.of_apply]
    exact Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ productDeficit_le_sq U V hU hV i j
  have hT : 0 ≤ T := by
    apply Finset.sum_nonneg
    intro i _
    dsimp [D, k]
    rw [← hUV, productDeficit_eq_sum]
    exact Finset.sum_nonneg fun l _ ↦ ternaryDeficit_nonneg _ _ (fun i ↦ hU i l) (hV l) i i
  have ha : a ≤ 1 := sub_le_self _ (by positivity)
  have hfirst : 2 * k * (1 - a) = 1 / 50 := by
    dsimp [a]
    field_simp [hk.ne']
    ring
  have hsecond : 2 * a * d * T ≤ (14 / 15 : ℝ) * E := by
    have hb := mul_le_mul_of_nonneg_right ha (show 0 ≤ 2 * d * T by dsimp [d]; positivity)
    have hc : (7 / 10 : ℝ) * k * T ≤ (14 / 15 : ℝ) * E := by linarith
    dsimp [d] at hb ⊢
    linarith
  have hdiff := scaledDeficit_expansion Z a d
  change matrixLoss inRangeFamily Z - matrixLoss inRangeFamily (allMaximum n) =
    E - 2 * k * (1 - a) * S - 2 * a * d * T at hdiff
  rw [hfirst] at hdiff
  linarith


theorem inRangeFamily_range (hsize : 2 ≤ Fintype.card n) :
    IsUnit (inRangeFamily (n := n)).det ∧
      (∀ i j : n, 0 < inRangeFamily i j ∧ inRangeFamily i j < Fintype.card n) := by
  let k : ℝ := Fintype.card n
  let a := 1 - 1 / (100 * k)
  let d := 7 * k / 20
  have hk2 : 2 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hk : 0 < k := by linarith
  have ha : 0 < a := sub_pos.mpr ((div_lt_iff₀ (by positivity)).2 (by linarith))
  have ha' : a < 1 := sub_lt_self _ (one_div_pos.mpr (by positivity))
  have hd : 0 < d := by dsimp [d]; positivity
  have hdk : d < k := by dsimp [d]; linarith
  have hrow : 0 < -d + k * k := by
    have hproduct := mul_pos hk (show 0 < k - 7 / 20 by linarith)
    dsimp [d]
    linarith [hproduct]
  refine ⟨?_, ?_⟩
  · change IsUnit (a • twoLevel (-d) k : Matrix n n ℝ).det
    rw [Matrix.det_smul, twoLevel_det _ _ (neg_ne_zero.mpr hd.ne')]
    exact isUnit_iff_ne_zero.mpr
      (mul_ne_zero (pow_ne_zero _ ha.ne') (mul_ne_zero hrow.ne' (pow_ne_zero _ (neg_ne_zero.mpr hd.ne'))))
  · intro i j
    have hakt : a * k < k := by simpa using mul_lt_mul_of_pos_right ha' hk
    by_cases hij : i = j
    · have he : inRangeFamily i j = a * (k - d) := by
        change (a • twoLevel (-d) k : Matrix n n ℝ) i j = _
        simp [twoLevel, Matrix.add_apply, hij, sub_eq_add_neg, add_comm]
      rw [he]
      refine ⟨mul_pos ha (sub_pos.mpr hdk), ?_⟩
      have hlt := mul_lt_mul_of_pos_left (sub_lt_self k hd) ha
      exact hlt.trans hakt
    · have he : inRangeFamily i j = a * k := by
        change (a • twoLevel (-d) k : Matrix n n ℝ) i j = _
        simp [twoLevel, Matrix.add_apply, hij]
      rw [he]
      exact ⟨mul_pos ha hk, hakt⟩

theorem inRangeFamily_alphabet_isLeast :
    IsLeast {z : ℝ | ∃ Z : Matrix n n ℝ, ProductAlphabet (k := n) Z ∧ matrixLoss inRangeFamily Z = z}
      (matrixLoss (inRangeFamily (n := n)) (allMaximum n)) := by
  refine ⟨⟨allMaximum n, allMaximum_inAlphabet, rfl⟩, ?_⟩
  rintro z ⟨Z, hZ, rfl⟩
  by_cases h : Z = allMaximum n
  · rw [h]
  · have hb := inRangeFamily_alphabet_margin Z hZ h
    have hbonus : 0 ≤ (7 / 150 : ℝ) * Fintype.card n := by positivity
    linarith

theorem inRangeFamily_attainable_margin (h : ¬ Attainable (inRangeFamily (n := n)) (allMaximum n))
    (Z : Matrix n n ℝ) (hZ : Attainable inRangeFamily Z) :
    matrixLoss (inRangeFamily (n := n)) (allMaximum n) + (7 / 150 : ℝ) * Fintype.card n ≤
      matrixLoss inRangeFamily Z :=
  inRangeFamily_alphabet_margin Z (attainable_mem_alphabet hZ) (fun eq ↦ h (eq ▸ hZ))

end FixedGridQuantization
