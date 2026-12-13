module

public import KVReads.Halfspace.Geometry.Polytope
public import Mathlib.LinearAlgebra.Matrix.Rank

/-!
# Ternary signs of affine evaluations

For the fanout argument the planes now live in key space. A sign class is
convex even when some entries are zero. Two members distinguished by a new
plane give a member of the same old class on that plane, with one fewer
degree of freedom.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry.Arrangement

def side (x : ℚ) : Ordering :=
  if x < 0 then .lt else if 0 < x then .gt else .eq

@[simp] theorem side_lt {x : ℚ} : side x = .lt ↔ x < 0 := by
  unfold side
  split_ifs <;> simp_all

@[simp] theorem side_gt {x : ℚ} : side x = .gt ↔ 0 < x := by
  unfold side
  split_ifs <;> simp_all
  linarith

@[simp] theorem side_eq {x : ℚ} : side x = .eq ↔ x = 0 := by
  unfold side
  split_ifs <;> simp_all <;> linarith

variable {x y a b : ℚ}

private theorem combo_pos (hx : 0 < x) (hy : 0 < y)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : a + b = 1) : 0 < a * x + b * y := by
  rcases ha.eq_or_lt with rfl | h
  · rw [zero_add] at hs
    simpa [hs] using hy
  · exact add_pos_of_pos_of_nonneg (mul_pos h hx) (mul_nonneg hb hy.le)

/-- Interpolation keeps every old strict or zero sign. -/
theorem side_combo (h : side x = side y) (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : a + b = 1) :
    side (a * x + b * y) = side x := by
  rcases lt_trichotomy x 0 with hx | hx | hx
  · have hy := side_lt.mp (h.symm.trans (side_lt.mpr hx))
    rw [side_lt.mpr hx, side_lt]
    linarith only [combo_pos (neg_pos.mpr hx) (neg_pos.mpr hy) ha hb hs]
  · have hy := side_eq.mp (h.symm.trans (side_eq.mpr hx))
    rw [hx, hy, mul_zero, mul_zero, add_zero]
  · have hy := side_gt.mp (h.symm.trans (side_gt.mpr hx))
    rw [side_gt.mpr hx, side_gt]
    exact combo_pos hx hy ha hb hs

private theorem mix_to_zero (hx : x ≤ 0) (hy : 0 ≤ y) (hne : x ≠ y) :
    ∃ a b : ℚ, 0 ≤ a ∧ 0 ≤ b ∧ a + b = 1 ∧ a * x + b * y = 0 := by
  have hp := sub_pos.mpr ((hx.trans hy).lt_of_ne hne)
  refine ⟨y / (y - x), -x / (y - x), div_nonneg hy hp.le,
    div_nonneg (neg_nonneg.mpr hx) hp.le, ?_, ?_⟩
  · rw [← add_div, ← sub_eq_add_neg, div_self hp.ne']
  · rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
    ring

theorem side_ne_zero_mix (hne : side x ≠ side y) :
    ∃ a b : ℚ, 0 ≤ a ∧ 0 ≤ b ∧ a + b = 1 ∧ a * x + b * y = 0 := by
  have hxy : x ≠ y := fun h => hne (congrArg _ h)
  have hor : x ≤ 0 ∧ 0 ≤ y ∨ y ≤ 0 ∧ 0 ≤ x := by
    rcases lt_trichotomy x 0 with hx | hx | hx
    · exact .inl ⟨hx.le, le_of_not_gt fun hy =>
        hne ((side_lt.mpr hx).trans (side_lt.mpr hy).symm)⟩
    · rcases le_total 0 y with hy | hy
      · exact .inl ⟨hx.le, hy⟩
      · exact .inr ⟨hy, hx.ge⟩
    · exact .inr ⟨le_of_not_gt fun hy =>
        hne ((side_gt.mpr hx).trans (side_gt.mpr hy).symm), hx.le⟩
  rcases hor with ⟨hx, hy⟩ | ⟨hy, hx⟩
  · exact mix_to_zero hx hy hxy
  · obtain ⟨b, a, hb, ha, hs, he⟩ := mix_to_zero hy hx hxy.symm
    exact ⟨a, b, ha, hb, (add_comm _ _).trans hs, (add_comm _ _).trans he⟩

abbrev Space (d : ℕ) := Fin d → ℚ
abbrev Direction (d : ℕ) := Submodule ℚ (Space d)
abbrev Word (v : ℕ) := Fin v → Ordering
abbrev Tests (d v : ℕ) := Fin v → Plane d

variable {d v : ℕ}

def eval (p : Plane d) (u : Space d) := p.a ⬝ᵥ u - p.b

def word (F : Tests d v) (u : Space d) : Word v := fun i => side (eval (F i) u)

theorem eval_combo (p : Plane d) (u w : Space d) (hs : a + b = 1) :
    eval p (a • u + b • w) = a * eval p u + b * eval p w := by
  simp only [eval, dotProduct_add, dotProduct_smul, smul_eq_mul]
  linear_combination p.b * hs

theorem word_combo {F : Tests d v} {u w : Space d} (h : word F u = word F w)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : a + b = 1) :
    word F (a • u + b • w) = word F u := by
  ext i
  unfold word
  rw [eval_combo _ _ _ hs]
  exact side_combo (congrFun h i) ha hb hs

def cut (W : Direction d) (p : Plane d) : Direction d :=
  W ⊓ LinearMap.ker (dotProductBilin ℚ ℚ p.a)

variable {W : Direction d} {o u w : Space d} {p : Plane d}

theorem sub_mem (hu : u - o ∈ W) (hw : w - o ∈ W) : u - w ∈ W := by
  simpa only [sub_sub_sub_cancel_right] using W.sub_mem hu hw

theorem combo_mem (hu : u - o ∈ W) (hw : w - o ∈ W) (hs : a + b = 1) :
    a • u + b • w - o ∈ W := by
  have h := W.add_mem (W.smul_mem a hu) (W.smul_mem b hw)
  rwa [smul_sub, smul_sub, sub_add_sub_comm, ← add_smul, hs, one_smul] at h

theorem cut_mem (hu : u - o ∈ W) (hw : w - o ∈ W)
    (hu0 : eval p u = 0) (hw0 : eval p w = 0) : u - w ∈ cut W p := by
  refine Submodule.mem_inf.mpr ⟨sub_mem hu hw, LinearMap.mem_ker.mpr ?_⟩
  change p.a ⬝ᵥ (u - w) = 0
  unfold eval at hu0 hw0
  rw [dotProduct_sub, sub_eq_zero.mp hu0, sub_eq_zero.mp hw0, sub_self]

theorem cut_lt (hu : u - o ∈ W) (hw : w - o ∈ W)
    (hn : side (eval p u) ≠ side (eval p w)) : cut W p < W := by
  refine lt_of_le_not_ge inf_le_left ?_
  intro h
  have he : p.a ⬝ᵥ (u - w) = 0 :=
    LinearMap.mem_ker.mp (Submodule.mem_inf.mp (h (sub_mem hu hw))).2
  rw [dotProduct_sub] at he
  exact hn (congrArg side (congrArg (· - p.b) (sub_eq_zero.mp he)))

end KVReads.Halfspace.Geometry.Arrangement
