module

public import GaugeFloors.Stochastic.Nested
public import GaugeFloors.Stochastic.General
public import GaugeFloors.Stochastic.Path
public import GaugeFloors.Stochastic.Strict
public import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Fixed-axis independent stochastic rounding on the symmetric two-by-two ray. -/

@[expose] public section

namespace GaugeFloors.Stochastic

/-- The all-gauge, clipped, independent-factor risk bound on the entire open ray. -/
theorem clippedIndependentLower {t : ℝ} (ht : 0 < t) (ht' : t < 1/2)
    {X Y : Plane ℝ} (hXY : X*Y=ray t) {Ω Λ : Type*} [Fintype Ω] [Fintype Λ]
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) :
    1+(1-2*t)^2-(1-2*t)*contrastLimit (1-2*t) ≤ independentRisk (ray t) U V :=
  (certificate_of_rounding hXY U V).general (by linarith) (by linarith)

/-- At each finite exact factorization, even arbitrary coupling within either
factor leaves the risk strictly above the limiting value. -/
theorem finiteGaugeStrict {t : ℝ} (ht : 1/3 ≤ t) (ht' : t ≤ 3/8)
    {X Y : Plane ℝ} (hXY : X*Y=ray t) {Ω Λ : Type*} [Fintype Ω] [Fintype Λ]
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) :
    limitRisk t < independentRisk (ray t) U V := by
  have h := (certificate_of_rounding hXY U V).strict (by linarith) (by linarith)
  have hs : 0 < 1-t := by linarith
  have eq : limitRisk t = 1+(1-2*t)^2-(1-2*t)*(4*(1-2*t)/(1+(1-2*t))) := by
    unfold limitRisk
    rw [show 1+(1-2*t)=2*(1-t) by ring]
    field_simp [hs.ne']
    ring
  exact eq.trans_lt h

/-- The fixed-axis clipped infimum for both independence models, together with
its nonattainment. The set ranges over all real exact factor pairs. -/
theorem clippedIndependentInfimum {t : ℝ} (ht : 1/3 ≤ t) (ht' : t ≤ 3/8) (full : Bool) :
    sInf (IndependentValues (ray t) full) = limitRisk t ∧
      ∀ r ∈ IndependentValues (ray t) full, limitRisk t < r := by
  have strict (r : ℝ) (hr : r ∈ IndependentValues (ray t) full) : limitRisk t < r := by
    obtain ⟨_,_,hXY,_,_,_,_,_,_,U,V,_,rfl⟩ := hr
    exact finiteGaugeStrict ht ht' hXY U V
  have approx := @approachLimit t (by linarith) (by linarith) full
  obtain ⟨r,hr,_⟩ := approx (ε := 1) (by norm_num)
  refine ⟨csInf_eq_of_forall_ge_of_forall_gt_exists_lt ⟨r,hr⟩ (fun a ha ↦ (strict a ha).le) ?_,
    strict⟩
  intro b hb
  obtain ⟨a,ha,ha'⟩ := approx (sub_pos.mpr hb)
  exact ⟨a,ha,by linarith⟩

theorem endpointValues : limitRisk (1/3) = 7/9 ∧ limitRisk (3/8) = 69/80 := by
  norm_num [limitRisk]

end GaugeFloors.Stochastic
