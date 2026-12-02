module

public import FixedGridQuantization.Depressed.Family
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

private noncomputable abbrev delta (k : ℝ) := k/4+1/6
private noncomputable abbrev base (k : ℝ) := k-1/(100*k^2)
private noncomputable abbrev low (k : ℝ) := (3*k+1)/(8*k^2)
private noncomputable abbrev high (k : ℝ) := (4*k+1)/(8*k^2)
private noncomputable abbrev scale (k : ℝ) := 1/2+1/(100*k)

/-- The strict-cell estimates for the two column floors. A single common
left endpoint margin is enough for all channels of the manuscript witness. -/
private theorem cell_bounds {k : ℝ} (hk : 3 ≤ k) :
    0 < low k ∧ low k ≤ high k ∧ 1/2 < scale k ∧ 0 < delta k ∧
      0 < base k - 2*delta k ∧ scale k/2 < low k*base k ∧
      low k*(base k-2*delta k+2*delta k*low k)<scale k/2 ∧
      scale k/2<high k*(base k-2*delta k+2*delta k*high k) := by
  obtain ⟨z,hz,rfl⟩ := exists_nonneg_add_of_le hk
  have hk' : 0 < 3+z := by positivity
  dsimp [low, high, delta, base, scale]
  repeat' apply And.intro
  all_goals try positivity
  all_goals field_simp
  all_goals first | apply sub_pos.mp | apply sub_nonneg.mp
  all_goals ring_nf
  all_goals positivity

/-- The target and one-column drop in the open-region theorem. -/
noncomputable def localTarget : Matrix n n ℝ :=
  let k : ℝ := Fintype.card n
  twoLevel (-(k/4+1/6)) (k-1/(100*k^2))

omit [Nonempty n] in
theorem localTarget_transpose : (localTarget (n := n))ᵀ = localTarget := by
  ext i j
  simp [localTarget,twoLevel,Matrix.add_apply,Matrix.one_apply,eq_comm]

noncomputable def columnDrop (p : n) : Matrix n n ℝ :=
  Matrix.of fun _ j ↦ (Fintype.card n : ℝ) - (if j=p then 1 else 0)

/-- The near-threshold target is invertible and lies strictly inside the
decoded entry range in every dimension covered by the local theorem. -/
theorem localTarget_range (hsize : 3 ≤ Fintype.card n) :
    IsUnit (localTarget (n := n)).det ∧
      ∀ i j : n, localTarget i j ∈ Set.Ioo 0 (Fintype.card n : ℝ) := by
  let k : ℝ := Fintype.card n
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  obtain ⟨_, _, _, hd, hbase, _, _, _⟩ := cell_bounds hk
  have hq : 0 < base k := by linarith
  have hqk : base k < k := sub_lt_self _ (by positivity)
  have hrow : 0 < -(delta k) + k * base k := by
    linarith only [hd, hbase, mul_le_mul_of_nonneg_right (show 1 ≤ k by linarith) hq.le]
  constructor
  · change IsUnit (twoLevel (n := n) (-(delta k)) (base k)).det
    rw [twoLevel_det _ _ (neg_ne_zero.mpr hd.ne')]
    exact isUnit_iff_ne_zero.mpr (mul_ne_zero hrow.ne' (pow_ne_zero _ (neg_ne_zero.mpr hd.ne')))
  · intro i j
    change 0 < -(delta k)*(1 : Matrix n n ℝ) i j+base k*1 ∧
      -(delta k)*(1 : Matrix n n ℝ) i j+base k*1 < k
    by_cases hij : i = j
    · simp only [Matrix.one_apply, ite_eq_left hij, mul_one]
      constructor <;> linarith only [hd, hbase, hqk]
    · simpa only [Matrix.one_apply, ite_eq_right hij, mul_zero, mul_one, zero_add] using And.intro hq hqk

private theorem local_unreachable_aux {k : ℝ} (hk : 3 ≤ k) :
    (base k - delta k - k/4)^2 ≤ (k-1)*delta k := by
  obtain ⟨z,hz,rfl⟩ := exists_nonneg_add_of_le hk
  dsimp [base,delta]
  field_simp
  apply sub_nonneg.mp
  ring_nf
  positivity

theorem localTarget_unreachable (hsize : 3 ≤ Fintype.card n) :
    ¬ Attainable (localTarget (n := n)) (allMaximum n) := by
  let k : ℝ := Fintype.card n
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  obtain ⟨_,_,_,hd,hqd,_,_,_⟩ := cell_bounds hk
  change ¬ Attainable (twoLevel (n := n) (-(delta k)) (base k)) (allMaximum n)
  exact unreachable_of_squared_bound (by omega) hd (by linarith) (local_unreachable_aux hk)


omit [Nonempty n] in
private theorem row_perturbation_factors (u : n → ℝ) (hu : ∑ j, u j = 1/2) (q δ : ℝ) :
    let R : Matrix n n ℝ := Matrix.of fun _ j ↦ u j
    ((1/2 : ℝ) • (1 : Matrix n n ℝ) + R) * (twoLevel (-2*δ) q + (2*δ) • R) =
      twoLevel (-δ) q := by
  let R : Matrix n n ℝ := Matrix.of fun _ j ↦ u j
  let J : Matrix n n ℝ := Matrix.of fun _ _ ↦ 1
  have hRJ : R*J=(1/2 : ℝ) • J := by
    ext i j
    simp [R,J,Matrix.mul_apply,hu]
  have hRR : R*R=(1/2 : ℝ) • R := by
    ext i j
    simp [R,Matrix.mul_apply,← Finset.sum_mul,hu]
  change ((1/2 : ℝ) • 1 + R) * ((-2*δ) • 1 + q • J + (2*δ) • R) = (-δ) • 1 + q • J
  simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul,
    Matrix.one_mul,Matrix.mul_one,hRJ,hRR,smul_add,smul_smul]
  ext i j
  simp only [Matrix.add_apply,Matrix.smul_apply,smul_eq_mul]
  ring

/-- Every choice of the exceptional column has exact factors with open rounding
cells at the target Kε. The strict inequalities can also be used directly
without reasoning about the discontinuities of ternary rounding. -/
theorem localTarget_strict_cells (hsize : 3 ≤ Fintype.card n) (p : n) :
    ∃ X Y : Matrix n n ℝ, X*Y = localTarget ∧ Above X (1/2) ∧
      (0 < Y p p ∧ Y p p < 1/2) ∧ (∀ i j, (i ≠ p ∨ j ≠ p) → 1/2 < Y i j) := by
  let k : ℝ := Fintype.card n
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hkpos : 0 < k := by linarith
  obtain ⟨hl,hlh,hx,hd,hq,hoff,hdiagL,hdiagH⟩ := cell_bounds hk
  let u (i : n) := if i=p then low k else high k
  have up : u p = low k := by simp [u]
  have hlow (i) : low k ≤ u i := by dsimp [u]; split_ifs <;> simp [hlh]
  have hu (i) : 0 < u i := hl.trans_le (hlow i)
  have hsum : ∑ i, u i = 1/2 := by
    have he (i : n) : u i = high k + (if i=p then low k-high k else 0) := by
      dsimp [u]
      split_ifs <;> ring
    simp only [he, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul,
      Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    change k*high k + (low k-high k) = 1/2
    dsimp [high,low]
    field_simp [hkpos.ne']
    ring
  let R : Matrix n n ℝ := Matrix.of fun _ j ↦ u j
  let A := (1/2 : ℝ) • (1 : Matrix n n ℝ) + R
  let C := twoLevel (-(2*delta k)) (base k) + (2*delta k) • R
  have hAC : A*C = localTarget := by
    dsimp only [A,C,R,localTarget]
    simpa only [neg_mul] using row_perturbation_factors u hsum (base k) (delta k)
  let X : Matrix n n ℝ := Matrix.of fun i j ↦ A i j * scale k / u j
  let Y : Matrix n n ℝ := Matrix.of fun i j ↦ u i * C i j / scale k
  have hxpos : 0 < scale k := by linarith
  have ha (i j : n) : u j ≤ A i j := by
    change u j ≤ (1/2 : ℝ)*(1 : Matrix n n ℝ) i j + u j
    by_cases hij : i = j <;> simp [Matrix.one_apply,hij]
  have hcii (i : n) : C i i = base k-2*delta k+2*delta k*u i := by
    change (- (2*delta k)*(1 : Matrix n n ℝ) i i + base k*1) + (2*delta k)*u i = _
    simp
    ring
  have hcoff (i j : n) (h : i ≠ j) : C i j = base k+2*delta k*u j := by
    change (- (2*delta k)*(1 : Matrix n n ℝ) i j + base k*1) + (2*delta k)*u j = _
    simp [h]
  refine ⟨X,Y,?_,?_,?_,?_⟩
  · rw [← hAC]
    ext i l
    apply Finset.sum_congr rfl
    intro j _
    change (A i j * scale k / u j) * (u j * C j l / scale k) = A i j * C j l
    field_simp [(hu j).ne', hxpos.ne']
  · intro i j
    change 1/2 < A i j * scale k / u j
    apply (lt_div_iff₀ (hu j)).mpr
    calc
      1/2 * u j < u j * scale k := by rw [mul_comm]; exact mul_lt_mul_of_pos_left hx (hu j)
      _ ≤ _ := mul_le_mul_of_nonneg_right (ha i j) hxpos.le
  · change 0 < u p * C p p / scale k ∧ u p * C p p / scale k < 1/2
    rw [hcii,up]
    refine ⟨div_pos (mul_pos hl (add_pos hq (by positivity))) hxpos, ?_⟩
    apply (div_lt_iff₀ hxpos).mpr
    linarith only [hdiagL]
  · intro i j hij
    change 1/2 < u i * C i j / scale k
    apply (lt_div_iff₀ hxpos).mpr
    by_cases he : i=j
    · subst j
      have hne : i ≠ p := hij.elim id id
      rw [hcii, show u i=high k from by simp [u,hne]]
      linarith only [hdiagH]
    · rw [hcoff _ _ he]
      have hbase : 0 ≤ base k := by linarith
      have h₁ := mul_le_mul_of_nonneg_right (hlow i) hbase
      have h₂ : u i * base k ≤ u i * (base k + 2*delta k*u j) := mul_le_mul_of_nonneg_left (le_add_of_nonneg_right (show 0 ≤ 2*delta k*u j
        from mul_nonneg (by linarith) (hu j).le)) (hu i).le
      linarith only [hoff,h₁,h₂]

/-- All one-column drops are attainable on the fixed ternary grid. -/
theorem localTarget_columnDrop (hsize : 3 ≤ Fintype.card n) (p : n) :
    Attainable (localTarget (n := n)) (columnDrop p) := by
  obtain ⟨X,Y,hXY,hX,hY,hother⟩ := localTarget_strict_cells hsize p
  refine ⟨X,Y,hXY,?_⟩
  have hZ (i j : n) : ternary (Y i j) = 1 - (if i=p ∧ j=p then 1 else 0) := by
    by_cases he : i=p ∧ j=p
    · obtain ⟨rfl,rfl⟩ := he
      simp only [and_self, ite_true, sub_self, ternary_eq_zero_iff]
      exact ⟨by linarith [hY.1],hY.2.le⟩
    · simp only [he, ite_false,sub_zero,ternary_eq_one_iff]
      exact hother i j (not_and_or.mp he)
  ext i j
  simp only [Matrix.mul_apply, roundMatrix_apply, fun l ↦ (ternary_eq_one_iff _).mpr (hX i l),
    one_mul, hZ, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul,
    mul_one, columnDrop, Matrix.of_apply]
  by_cases hj : j=p <;> simp [hj]

theorem localTarget_rowDrop (hsize : 3 ≤ Fintype.card n) (p : n) :
    Attainable (localTarget (n := n)) (columnDrop p)ᵀ := by
  obtain ⟨X,Y,hXY,hZ⟩ := localTarget_columnDrop hsize p
  refine ⟨Yᵀ,Xᵀ,?_,?_⟩
  · rw [← Matrix.transpose_mul, hXY, localTarget_transpose]
  · change (roundMatrix Y)ᵀ * (roundMatrix X)ᵀ = _
    rw [← Matrix.transpose_mul,hZ]

end FixedGridQuantization.Depressed
