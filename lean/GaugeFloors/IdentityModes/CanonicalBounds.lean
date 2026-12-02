module

public import GaugeFloors.IdentityModes
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Numeric bounds in the two canonical modal inverse configurations. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open Matrix

/-- The four entry perturbation box around the fixed-axis ray. -/
def RayBox (t r : ℝ) (M : Plane ℝ) : Prop := ∀ i j, |M i j - ray t i j| ≤ r

theorem rayBox_constraints {t r : ℝ} {M : Plane ℝ} (hM : RayBox t r M) :
    M 0 0 ∈ Set.Icc (1-t-r) (1-t+r) ∧ M 1 1 ∈ Set.Icc (1-t-r) (1-t+r) ∧
    M 0 1 ∈ Set.Icc (t-r) (t+r) ∧ M 1 0 ∈ Set.Icc (t-r) (t+r) := by
  have split {x y : ℝ} (h : |x-y| ≤ r) : x ∈ Set.Icc (y-r) (y+r) :=
    ⟨by linarith [(abs_le.mp h).1], by linarith [(abs_le.mp h).2]⟩
  exact ⟨split (hM 0 0), split (hM 1 1), split (hM 0 1), split (hM 1 0)⟩

/-- The identity modes give a lower bound on the infinity norm contrast of the product. -/
theorem identity_modal_contrast {t r g h : ℝ} (ht : t ≤ 1/2) (hg : 1/2 < g) (hh : 1/2 < h)
    {X Y : Plane ℝ} (hX : ModalBounds X 1 g) (hY : ModalBounds Y 1 h)
    (hM : RayBox t r (X*Y)) :
    (2*g-1)*(2*h-1) ≤ 1-2*t+2*r := by
  have hx (i : Fin 2) : g ≤ X i i := (hX i i).2.1 (by simp)
  have hyo : 2*h-1 ≤ Y 0 0-Y 0 1 := by
    have h₀ := (hY 0 0).2.1 (by norm_num : (1 : Plane ℤ) 0 0 = 1)
    have h₁ := (abs_le.mp ((hY 0 1).1 (by norm_num : (1 : Plane ℤ) 0 1 = 0))).2
    linarith
  let u (i : Fin 2) := Y i 0 - Y i 1
  have hu₀ : 0 ≤ u 0 := by dsimp [u]; linarith
  obtain ⟨i, hi⟩ := Finite.exists_max (fun i ↦ |u i|)
  have hu : 2*h-1 ≤ |u i| := hyo.trans ((abs_of_nonneg hu₀).symm.trans_le (hi 0))
  have hΔ (i : Fin 2) : |(X*Y) i 0 - (X*Y) i 1| ≤ 1-2*t+2*r := by
    obtain ⟨h00,h11,h01,h10⟩ := rayBox_constraints hM
    fin_cases i
    · change |(X*Y) 0 0-(X*Y) 0 1| ≤ _
      rcases h00 with ⟨h00lo,h00hi⟩
      rcases h01 with ⟨h01lo,h01hi⟩
      exact abs_le.mpr ⟨by linarith, by linarith⟩
    · change |(X*Y) 1 0-(X*Y) 1 1| ≤ _
      rcases h11 with ⟨h11lo,h11hi⟩
      rcases h10 with ⟨h10lo,h10hi⟩
      exact abs_le.mpr ⟨by linarith, by linarith⟩
  have hδ (i j : Fin 2) (hij : i ≠ j) (hmax : |u j| ≤ |u i|)
      (hsplit : (X*Y) i 0 - (X*Y) i 1 = X i i * u i + X i j * u j) :
      (2*g-1)*|u i| ≤ 1-2*t+2*r := by
    have hA : g*|u i| ≤ |X i i*u i| := by
      rw [abs_mul, abs_of_nonneg ((by linarith : 0 ≤ g).trans (hx i))]
      exact mul_le_mul_of_nonneg_right (hx i) (abs_nonneg _)
    have ho := (hX i j).1 (by simp [hij])
    have hb : |X i j*u j| ≤ (1-g)*|u i| := by
      rw [abs_mul]
      exact mul_le_mul ho hmax (abs_nonneg _) ((abs_nonneg _).trans ho)
    have reverse := abs_add_le (X i i*u i + X i j*u j) (-(X i j*u j))
    rw [add_neg_cancel_right, abs_neg, ← hsplit] at reverse
    linarith [hΔ i]
  have hm : (2*g-1)*|u i| ≤ 1-2*t+2*r := by
    fin_cases i
    · apply hδ 0 1 (by decide) (hi 1)
      simp [u, Matrix.mul_apply, Fin.sum_univ_two]
      ring
    · apply hδ 1 0 (by decide) (hi 0)
      simp [u, Matrix.mul_apply, Fin.sum_univ_two]
      ring
  exact (mul_le_mul_of_nonneg_left hu (by linarith)).trans hm

def positiveShear : Plane ℤ := !![1,1;0,1]
def negativeShear : Plane ℤ := !![1,-1;0,1]

/-- A canonical shear mode gives the determinant bound even when nonzero real
entries are clipped. The proof uses the two entries in the first row of the
second factor and keeps the lower-left and off-diagonal perturbations. -/
theorem shear_modal_contrast {t r g h : ℝ} (ht : t < 1/2) (hr : 0 ≤ r)
    (hr' : r < t/2) (hr'' : r < (1-2*t)/2) (hg : 1-t+2*r < g)
    (hh : 1-t+2*r < h) (hg' : g ≤ 1) (hh' : h ≤ 1)
    {X Y : Plane ℝ} (hX : ModalBounds X positiveShear g)
    (hY : ModalBounds Y negativeShear h) (hM : RayBox t r (X*Y)) :
    (2*g-1)*(2*h-1) ≤ 1-2*t+4*r := by
  let a := X 0 0
  let b := X 0 1
  let u := X 1 0
  let d := X 1 1
  let ell := Y 0 0
  let f := -Y 0 1
  let M := X*Y
  have hg0 : 1/2 < g := by linarith
  have hh0 : 1/2 < h := by linarith
  have ha : g ≤ a := (hX 0 0).2.1 (by decide)
  have hb : g ≤ b := (hX 0 1).2.1 (by decide)
  have hd : g ≤ d := (hX 1 1).2.1 (by decide)
  have hu : |u| ≤ 1-g := (hX 1 0).1 (by decide)
  have he : h ≤ ell := (hY 0 0).2.1 (by decide)
  have hf : h ≤ f := by linarith [(hY 0 1).2.2 (by decide)]
  have ha0 : 0 < a := by linarith
  have hb0 : 0 < b := by linarith
  have hd0 : 0 < d := by linarith
  let s := 1-t
  obtain ⟨⟨m00lo,m00hi⟩,⟨m11lo,m11hi⟩,⟨m01lo,m01hi⟩,⟨m10lo,m10hi⟩⟩ :=
    rayBox_constraints hM
  change s-r ≤ M 0 0 at m00lo
  change M 0 0 ≤ s+r at m00hi
  change s-r ≤ M 1 1 at m11lo
  change M 1 1 ≤ s+r at m11hi
  change t-r ≤ M 0 1 at m01lo
  change M 0 1 ≤ t+r at m01hi
  change t-r ≤ M 1 0 at m10lo
  change M 1 0 ≤ t+r at m10hi
  have hm01 : 0 < M 0 1 := by linarith
  have hm10 : 0 < M 1 0 := by linarith
  have hm11 : M 0 1 < M 1 1 := by dsimp [s] at *; linarith
  have haU : u < a := by linarith [(abs_le.mp hu).2]
  let D := a*d-b*u
  have hrow₁ : d*M 0 0-b*M 1 0 = D*ell := by
    simp [M, D, a, b, u, d, ell, Matrix.mul_apply, Fin.sum_univ_two]
    ring
  have hrow₂ : b*M 1 1-d*M 0 1 = D*f := by
    simp [M, D, a, b, u, d, f, Matrix.mul_apply, Fin.sum_univ_two]
    ring
  have hD : 0 < D := by
    by_contra! hn
    have hbd : d < b := by
      by_contra! hn'
      have hlt : b*u < b*a := mul_lt_mul_of_pos_left haU hb0
      have hle : b*a ≤ d*a := mul_le_mul_of_nonneg_right hn' ha0.le
      dsimp [D] at hn
      nlinarith
    have hleft : 0 < b*M 1 1 - d*M 0 1 := by
      have hlt := mul_lt_mul_of_pos_left hm11 hb0
      have hle := mul_le_mul_of_nonneg_right hbd.le hm01.le
      linarith
    rw [hrow₂] at hleft
    exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg hn (by linarith))) hleft
  let η := u/a
  let C := g*h
  have hgη : g*|η| ≤ 1-g := by
    rw [show |η| = |u|/a by simp [η, abs_div, abs_of_pos ha0]]
    exact (calc g*(|u|/a) ≤ a*(|u|/a) :=
                  mul_le_mul_of_nonneg_right ha (div_nonneg (abs_nonneg _) ha0.le)
                _ = |u| := by field_simp).trans hu
  have hCη : C*η ≤ h*(1-g) := by
    have h₁ := mul_le_mul_of_nonneg_left (le_abs_self η) (by positivity : 0 ≤ g)
    have h₂ := mul_le_mul_of_nonneg_right (h₁.trans hgη) (by positivity : 0 ≤ h)
    dsimp [C]
    nlinarith only [h₂]
  have hCg : C ≤ g := by simpa [C] using mul_le_mul_of_nonneg_left hh' (by positivity : 0 ≤ g)
  have hC0 : 0 < C := by dsimp [C]; positivity
  have hη : a*η = u := by dsimp [η]; field_simp
  have hD' : D = a*(d-b*η) := by dsimp [D]; rw [mul_sub, ← mul_assoc, mul_comm a b, mul_assoc, hη]
  have hPos : 0 < d-b*η := by
    have hw : 0 < a*(d-b*η) := hD' ▸ hD
    by_contra! hn
    exact (not_lt_of_ge (mul_nonpos_of_nonneg_of_nonpos ha0.le hn)) hw
  have hcross₁ : b*(M 1 0-C*η) ≤ d*(M 0 0-C) := by
    have hx : C ≤ a*ell := mul_le_mul ha he (by positivity) ha0.le
    have hhx := mul_le_mul_of_nonneg_right hx hPos.le
    rw [hD'] at hrow₁
    nlinarith [hrow₁]
  have hcross₂ : d*(M 0 1+C) ≤ b*(M 1 1+C*η) := by
    have hx : C ≤ a*f := mul_le_mul ha hf (by positivity) ha0.le
    have hhx := mul_le_mul_of_nonneg_right hx hPos.le
    rw [hD'] at hrow₂
    nlinarith [hrow₂]
  have hrhs : 0 < M 1 0-C*η := by
    have htmp := mul_le_mul_of_nonneg_right hh' (show 0 ≤ 1-g by linarith)
    linarith
  have h00 : 0 < M 0 0-C := by
    have hw := (mul_pos hb0 hrhs).trans_le hcross₁
    by_contra! hn
    exact (not_lt_of_ge (mul_nonpos_of_nonneg_of_nonpos hd0.le hn)) hw
  have h01 : 0 < M 0 1+C := add_pos hm01 hC0
  have hdet : C*(M 1 0+M 1 1-η*(M 0 0+M 0 1)) ≤ M 0 0*M 1 1-M 0 1*M 1 0 := by
    have hcomp : b*((M 1 0-C*η)*(M 0 1+C)) ≤ b*((M 1 1+C*η)*(M 0 0-C)) := by
      calc
        _ = (b*(M 1 0-C*η))*(M 0 1+C) := by ring
        _ ≤ (d*(M 0 0-C))*(M 0 1+C) := mul_le_mul_of_nonneg_right hcross₁ h01.le
        _ = (d*(M 0 1+C))*(M 0 0-C) := by ring
        _ ≤ (b*(M 1 1+C*η))*(M 0 0-C) := mul_le_mul_of_nonneg_right hcross₂ h00.le
        _ = _ := by ring
    have heq := le_of_mul_le_mul_left hcomp hb0
    nlinarith only [heq]
  have hlower : h*(2*g-1)-2*r ≤ C*(M 1 0+M 1 1-η*(M 0 0+M 0 1)) := by
    have hB : M 0 0+M 0 1-1 ∈ Set.Icc (-(2*r)) (2*r) := by
      dsimp [s] at m00lo m00hi
      exact ⟨by linarith, by linarith⟩
    have hAbs := abs_le.mpr hB
    have hz : η*(M 0 0+M 0 1-1) ≤ |η| * (2*r) := by
      calc
        _ ≤ |η*(M 0 0+M 0 1-1)| := le_abs_self _
        _ ≤ _ := by rw [abs_mul]; gcongr
    have hcoeff : C*(1+|η|) ≤ 1 := by
      have hv := mul_le_mul_of_nonneg_left (show g*(1+|η|) ≤ 1 by linarith) (by linarith : 0 ≤ h)
      dsimp [C]
      nlinarith only [hv, hh']
    have hj := mul_le_mul_of_nonneg_left hz hC0.le
    have hscale := mul_le_mul_of_nonneg_right hcoeff (show 0 ≤ 2*r by positivity)
    have hrow : 1-2*r ≤ M 1 0+M 1 1 := by dsimp [s] at m11lo; linarith
    have hL := mul_le_mul_of_nonneg_left hrow hC0.le
    dsimp [C] at *
    nlinarith only [hCη, hj, hscale, hL]
  have hupper : M 0 0*M 1 1 - M 0 1*M 1 0 ≤ 1-2*t+2*r := by
    have hs0 : 0 ≤ s-r := by dsimp [s]; linarith
    have hprod1 := mul_le_mul m00hi m11hi (hs0.trans m11lo) (by linarith : 0 ≤ s+r)
    have hprod2 := mul_le_mul m01lo m10lo (by linarith : 0 ≤ t-r) hm01.le
    dsimp [s] at hprod1
    nlinarith only [hprod1, hprod2]
  have hx := (hlower.trans hdet).trans hupper
  have hy := mul_le_mul_of_nonneg_right (show 2*h-1 ≤ h by linarith) (show 0 ≤ 2*g-1 by linarith)
  nlinarith only [hx, hy]

end GaugeFloors.Stochastic
