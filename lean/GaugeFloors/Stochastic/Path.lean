module

public import GaugeFloors.Stochastic.Law
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The large-gauge family with one independent Bernoulli coefficient in each
factor. We quantify the approach to its limiting risk using a positive parameter a. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open FixedGridQuantization Matrix

noncomputable def bernoulli (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) : Law (Fin 2) where
  mass := ![1-p,p]
  nonneg := by intro i; fin_cases i <;> simp [hp,hp']
  total := by simp [Fin.sum_univ_two]

noncomputable def limitRisk (t : ℝ) : ℝ := 4*t^2+2*(1-2*t)*t/(1-t)

namespace LargeGauge

noncomputable def radius (t a : ℝ) := t/a-t
noncomputable def frac (t a : ℝ) := (t+a*(1-t))/(1-t+a*t)
noncomputable def X (t a : ℝ) : Plane ℝ := !![a,-1;-1,radius t a]
noncomputable def Y (t a : ℝ) : Plane ℝ :=
  !![-((radius t a*(1-t)+t)/(1-t+a*t)),-((radius t a*t+1-t)/(1-t+a*t));-1,-frac t a]

def leftCode : Fin 2 → Plane ℤ := ![!![0,-1;-1,1],!![1,-1;-1,1]]
def rightCode : Fin 2 → Plane ℤ := ![!![-1,-1;-1,0],!![-1,-1;-1,-1]]

structure Parameters (t a : ℝ) : Prop where
  tpos : 0 < t
  half : t < 1/2
  apos : 0 < a
  small : a ≤ t/2

variable {t a : ℝ} (h : Parameters t a)
include h

theorem Parameters.a1 : a < 1 := by linarith [h.half,h.small]
theorem Parameters.den : 0 < 1-t+a*t := by nlinarith [h.half,mul_pos h.apos h.tpos]
theorem Parameters.radius_one : 1 ≤ radius t a := by
  unfold radius
  have eq := (le_div_iff₀ h.apos).2 (by linarith [h.small] : 2*a ≤ t)
  linarith [h.half]

theorem Parameters.fraction : 0 < frac t a ∧ frac t a < 1 := by
  have hs : 0 < 1-t := by linarith [h.half]
  constructor
  · exact div_pos (add_pos h.tpos (mul_pos h.apos hs)) h.den
  · apply (div_lt_iff₀ h.den).2
    nlinarith only [mul_pos (sub_pos.mpr h.a1) (by linarith [h.half] : 0 < 1-2*t)]

theorem exactFactors : X t a * Y t a = ray t := by
  have hd : 1-t+t*a ≠ 0 := by simpa [mul_comm] using h.den.ne'
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [X,Y,ray,Matrix.mul_apply,Fin.sum_univ_two,frac,radius] <;>
    field_simp [h.apos.ne',h.den.ne'] <;> ring_nf

theorem saturated :
    (1-t+a*t) ≤ radius t a*(1-t)+t ∧ (1-t+a*t) ≤ radius t a*t+1-t := by
  have hr := h.radius_one
  constructor
  · nlinarith only [mul_nonneg (sub_nonneg.mpr hr) (by linarith [h.half] : 0 ≤ 1-t),
      mul_nonneg (sub_nonneg.mpr h.a1.le) h.tpos.le]
  · nlinarith only [mul_nonneg (by linarith [h.a1] : 0 ≤ radius t a-a) h.tpos.le]

noncomputable def U : Rounding (bernoulli a h.apos.le h.a1.le) (X t a) where
  code := leftCode
  adjacent := by
    intro z i j
    fin_cases z <;> fin_cases i <;> fin_cases j <;>
      norm_num [leftCode,X,Adjacent,h.apos,(show 0 < radius t a by linarith [h.radius_one])]
  marginal := by
    intro i j
    fin_cases i <;> fin_cases j <;>
      simp [leftCode,X,Law.expect,bernoulli,clip,Fin.sum_univ_two,
        max_eq_right (by linarith [h.apos] : -1 ≤ a),min_eq_right h.a1.le,
        max_eq_right (by linarith [h.radius_one] : -1 ≤ radius t a),min_eq_left h.radius_one] <;> ring

noncomputable def V : Rounding (bernoulli (frac t a) h.fraction.1.le h.fraction.2.le) (Y t a) where
  code := rightCode
  adjacent := by
    have he : 1 ≤ (radius t a*(1-t)+t)/(1-t+a*t) :=
      (le_div_iff₀ h.den).2 (by simpa using (saturated h).1)
    have hf : 1 ≤ (radius t a*t+1-t)/(1-t+a*t) :=
      (le_div_iff₀ h.den).2 (by simpa using (saturated h).2)
    intro z i j
    fin_cases z <;> fin_cases i <;> fin_cases j <;>
      norm_num [rightCode,Y,Adjacent,h.fraction.1] <;> linarith
  marginal := by
    have he : 1 ≤ (radius t a*(1-t)+t)/(1-t+a*t) :=
      (le_div_iff₀ h.den).2 (by simpa using (saturated h).1)
    have hf : 1 ≤ (radius t a*t+1-t)/(1-t+a*t) :=
      (le_div_iff₀ h.den).2 (by simpa using (saturated h).2)
    have cl {q : ℝ} (h₁ : 1 ≤ q) : clip (-q) = -1 := by
      simp [clip,max_eq_left (by linarith : -q ≤ -1)]
    have cb : clip (-frac t a) = -frac t a := by
      simp [clip,max_eq_right (by linarith [h.fraction.2] : -1 ≤ -frac t a),
        min_eq_right (by linarith [h.fraction.1] : -frac t a ≤ 1)]
    intro i j
    fin_cases i <;> fin_cases j <;>
      simp [rightCode,Y,Law.expect,bernoulli,Fin.sum_univ_two,cl he,cl hf,cb,
        (show clip (-1) = -1 by norm_num [clip])] <;> ring

omit h in
private theorem matrix_eq_iff (A B : Plane ℤ) : A=B ↔
    A 0 0=B 0 0 ∧ A 0 1=B 0 1 ∧ A 1 0=B 1 0 ∧ A 1 1=B 1 1 := by
  constructor
  · rintro rfl; exact ⟨rfl,rfl,rfl,rfl⟩
  · rintro ⟨a,b,c,d⟩
    ext i j
    fin_cases i <;> fin_cases j <;> assumption

theorem leftIndependent : EntriesIndependent (U h) := by
  intro A
  simp only [Fin.sum_univ_two,Fin.prod_univ_two,matrix_eq_iff]
  simp [U,leftCode,bernoulli]
  simp only [@eq_comm ℤ (-1) (A 0 1),@eq_comm ℤ (-1) (A 1 0),@eq_comm ℤ 1 (A 1 1)]
  by_cases b : A 0 1 = -1 <;> by_cases c : A 1 0 = -1 <;> by_cases d : A 1 1 = 1 <;>
    simp [b,c,d]

theorem rightIndependent : EntriesIndependent (V h) := by
  intro A
  simp only [Fin.sum_univ_two,Fin.prod_univ_two,matrix_eq_iff]
  simp [V,rightCode,bernoulli]
  simp only [@eq_comm ℤ (-1) (A 0 0),@eq_comm ℤ (-1) (A 1 0),@eq_comm ℤ (-1) (A 0 1)]
  by_cases b : A 0 0 = -1 <;> by_cases c : A 1 0 = -1 <;> by_cases d : A 0 1 = -1 <;>
    simp [b,c,d]

theorem risk : independentRisk (ray t) (U h) (V h) =
    4*t^2+2*(1-2*t)*frac t a+2*a*(1-frac t a) := by
  norm_num [independentRisk,Law.expect,cost,matrixLoss,ray,U,V,bernoulli,
    leftCode,rightCode,Matrix.mul_apply,Fin.sum_univ_two]
  ring

theorem risk_lt (ε : ℝ) (he : a ≤ ε/8) :
    independentRisk (ray t) (U h) (V h) < limitRisk t+ε := by
  have hs : 0 < 1-t := by linarith [h.half]
  have htop : 0 ≤ t+a*(1-t) := (add_pos h.tpos (mul_pos h.apos hs)).le
  have hb : frac t a ≤ t/(1-t)+a := by
    calc
      _ ≤ (t+a*(1-t))/(1-t) :=
        div_le_div_of_nonneg_left htop hs (by linarith [mul_pos h.apos h.tpos])
      _ = _ := by field_simp
  have hd : 0 < 1-2*t := by linarith [h.half]
  have hm := mul_le_mul_of_nonneg_left hb hd.le
  have hab := mul_nonneg h.apos.le h.fraction.1.le
  have hδa := mul_nonneg h.apos.le h.tpos.le
  rw [risk,limitRisk]
  rw [show 2*(1-2*t)*t/(1-t)=2*((1-2*t)*(t/(1-t))) by ring]
  nlinarith only [hm,hab,hδa,he,h.apos]

end LargeGauge

/-- The manuscript's limiting value is approached by genuine product laws with
full entry independence in every individual member of the family. -/
theorem approachLimit {t : ℝ} (ht : 0 < t) (ht' : t < 1/2) (full : Bool)
    {ε : ℝ} (he : 0 < ε) :
    ∃ r ∈ IndependentValues (ray t) full, r < limitRisk t+ε := by
  let a := min (t/2) (ε/8)
  have h : LargeGauge.Parameters t a :=
    ⟨ht,ht',lt_min (by positivity) (by positivity), min_le_left _ _⟩
  refine ⟨_,⟨_,_,LargeGauge.exactFactors h,_,_,inferInstance,inferInstance,_,_,
    LargeGauge.U h,LargeGauge.V h,fun _ ↦ ⟨LargeGauge.leftIndependent h,LargeGauge.rightIndependent h⟩,
    rfl⟩,LargeGauge.risk_lt h ε (min_le_right _ _)⟩

end GaugeFloors.Stochastic
