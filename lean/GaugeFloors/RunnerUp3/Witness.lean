module

public import GaugeFloors.RunnerUp3.Block
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Continuity
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A genuine strict-cell witness for the canonical rank-two runner-up. -/

@[expose] public section

noncomputable section

namespace GaugeFloors

open FixedGridQuantization Matrix Set

abbrev M₃ := Matrix (Fin 3) (Fin 3) ℝ

def runnerC : ℝ := 9*(1+3/√17)/4
def runnerE : ℝ := 9/√17
def runnerCutoff : ℝ := (runnerC-3/4)^2

def runnerTarget (δ : ℝ) : M₃ :=
  !![δ+runnerC,runnerC,runnerE;runnerC,δ+runnerC,runnerE;runnerE,runnerE,δ+9-2*runnerC]

def runnerCode : M₃ := !![3,3,1;3,3,1;1,1,3]

theorem runner_constants :
    3 < runnerC ∧ runnerC < 4 ∧ 2 < runnerE ∧ runnerE < 9/4 ∧ runnerCutoff < 10 := by
  have h₀ : 0 < (√17 : ℝ) := Real.sqrt_pos.mpr (by norm_num)
  have hs : (√17 : ℝ)^2 = 17 := Real.sq_sqrt (by norm_num)
  have h₁ : (4 : ℝ) < √17 := by
    by_contra! h
    have := pow_le_pow_left₀ h₀.le h 2
    linarith
  have h₂ : (√17 : ℝ) < 9/2 := by
    by_contra! h
    have := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 9/2) h 2
    linarith
  have h₃ : (√17 : ℝ) > 41/10 := by
    by_contra! h
    have := pow_le_pow_left₀ h₀.le h 2
    linarith
  have hClo : 3 < runnerC := by
    unfold runnerC
    apply (lt_div_iff₀ (by norm_num : (0 : ℝ) < 4)).2
    have hd := (lt_div_iff₀ h₀).mpr (show (1/3 : ℝ)*√17 < 3 by linarith)
    linarith
  have hChi : runnerC < 39/10 := by
    unfold runnerC
    apply (div_lt_iff₀ (by norm_num : (0 : ℝ) < 4)).2
    have hd := (div_lt_iff₀ h₀).mpr (show (3 : ℝ) < (11/15)*√17 by linarith)
    linarith
  refine ⟨hClo,hChi.trans (by norm_num),(lt_div_iff₀ h₀).mpr (by linarith),
    (div_lt_iff₀ h₀).mpr (by linarith),?_⟩
  have hu := pow_lt_pow_left₀ (show runnerC-3/4 < 39/10-3/4 by linarith)
    (show 0 ≤ runnerC-3/4 by linarith) (by decide : (2 : ℕ) ≠ 0)
  unfold runnerCutoff
  exact hu.trans (by norm_num)

/-- The manuscript's symmetric attaining factors have genuinely strict scalar cells. -/
theorem runner3_canonical_attainment {δ : ℝ} (hδ : 6 ≤ δ) (hcut : δ < runnerCutoff) :
    Attainable (runnerTarget δ) runnerCode := by
  obtain ⟨_,hc,he0,he1,hcut'⟩ := runner_constants
  let L := √δ
  have hL0 : 0 ≤ L := Real.sqrt_nonneg _
  have hLsq : L^2 = δ := Real.sq_sqrt (by linarith)
  have hLlo : 12/5 < L := by
    by_contra! h
    have := pow_le_pow_left₀ hL0 h 2
    linarith
  have hLhi : L < 13/4 := by
    by_contra! h
    have := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 13/4) h 2
    linarith
  let f (x : ℝ) := 3*x^2+2*L*x
  have hf : Continuous f := by dsimp [f]; fun_prop
  have hflo : f (1/2) < runnerC := by
    have hroot : L < runnerC-3/4 := by
      by_contra! h
      have hnon : 0 ≤ runnerC-3/4 := by linarith [runner_constants.1]
      have hbad := pow_le_pow_left₀ hnon h 2
      exact (not_le_of_gt hcut) (hLsq ▸ hbad)
    dsimp [f]
    linarith
  have hfhi : runnerC < f (5/8) := by dsimp [f]; linarith
  obtain ⟨x,hx,hxe⟩ := intermediate_value_Icc (by norm_num : (1/2 : ℝ) ≤ 5/8)
    hf.continuousOn (show runnerC ∈ Icc (f (1/2)) (f (5/8)) from ⟨hflo.le,hfhi.le⟩)
  have hxlo : 1/2 < x := lt_of_le_of_ne hx.1 (fun h ↦ hflo.ne (h.symm ▸ hxe))
  have hxhi : x ≤ 5/8 := hx.2
  have hdenlo : 3 < L+2*x := by linarith
  have hdenhi : L+2*x < 9/2 := by linarith
  let rr (s : ℝ) := (runnerE+x*s)/(L+2*x)
  let g (s : ℝ) := 2*(rr s)^2+s^2
  have hgl : g (1/2) < δ+9-2*runnerC := by
    have h₀ : 0 ≤ rr (1/2) := by dsimp [rr]; positivity
    have h₁ : rr (1/2) ≤ 1 := by
      dsimp [rr]
      apply (div_le_iff₀ (by linarith : 0 < L+2*x)).2
      linarith
    have hsq := pow_le_pow_left₀ h₀ h₁ 2
    dsimp [g]
    linarith
  have hgh : δ+9-2*runnerC ≤ g 5 := by
    dsimp [g]
    nlinarith only [sq_nonneg (rr 5), hcut.trans hcut', runner_constants.1]
  have hg : Continuous g := by dsimp [g,rr]; fun_prop
  obtain ⟨s,hs,hse⟩ := intermediate_value_Icc (by norm_num : (1/2 : ℝ) ≤ 5)
    hg.continuousOn (show δ+9-2*runnerC ∈ Icc (g (1/2)) (g 5) from ⟨hgl.le,hgh⟩)
  have hslo : 1/2 < s := lt_of_le_of_ne hs.1 (fun h ↦ hgl.ne (h.symm ▸ hse))
  let r := rr s
  have hre : r*(L+2*x)=runnerE+x*s := div_mul_cancel₀ _ (by linarith)
  have hrlo : 1/2 < r := by
    apply (lt_div_iff₀ (show 0 < L+2*x by linarith)).2
    have hxs := mul_lt_mul_of_pos_left hslo (show 0 < x by linarith)
    linarith
  let X : M₃ := !![L+x,x,x;x,L+x,x;r,r,-s]
  let U : M₃ := !![1,1,1;1,1,1;1,1,-1]
  have hround : roundMatrix X = U := by
    have hdiag : 1/2 < L+x := by linarith
    have hneg : -s < -(1/2) := by linarith
    ext i j
    fin_cases i <;> fin_cases j <;>
      first
      | exact (ternary_eq_one_iff _).2 hdiag
      | exact (ternary_eq_one_iff _).2 hxlo
      | exact (ternary_eq_one_iff _).2 hrlo
      | exact (ternary_eq_neg_one_iff _).2 hneg
  have hroundT : roundMatrix X.transpose = U.transpose := by
    ext i j
    exact congrArg (fun M : M₃ ↦ M j i) hround
  have hcode : U*U.transpose = runnerCode := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num [U, runnerCode, Matrix.mul_apply, Fin.sum_univ_three]
  have hxcore : 3*x^2+2*L*x=runnerC := hxe
  have hscore : 2*r^2+s^2=δ+9-2*runnerC := hse
  have htarget : X*X.transpose = runnerTarget δ := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [X, runnerTarget, Matrix.mul_apply, Fin.sum_univ_three] <;>
      nlinarith only [hLsq,hxcore,hscore,hre]
  exact ⟨X,X.transpose,htarget,by rw [hround,hroundT,hcode]⟩

end GaugeFloors
