module

public import ProbeLimits.Coverage.Flip
import Mathlib.Tactic.FinCases

/-! The five-coordinate real panel. Only the fourth coordinate depends on a sign.
The first coordinate absorbs the remaining squared length of each row. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage.Geometry

open Finset Neighbors FullPanels
open scoped InnerProductSpace

abbrev Five := EuclideanSpace ℝ (Fin 5)
abbrev Two := EuclideanSpace ℝ (Fin 2)

def readout : Fin 2 ↪ Fin 5 := Fin.castLEEmb (by decide)
abbrev reference := exchanged 15 0
abbrev common := insiders.erase (.inl 15)

def R : ℝ := 10^12
def y (i : Id) : ℝ := (65 - number i) / 1000000000
def z (i : Id) : ℝ := if i ∈ reference then 1/1000000 else 0
def b (i : Id) : ℝ := if i ∈ insiders then 1/3 else -1
def a (i : Id) : ℝ :=
  if i ∈ common then (100 + 4 * (1/100)) / 45 else if i = .inr 0 then 100 else 0
def x (i : Id) : ℝ := Real.sqrt (R^2 - y i ^ 2 - z i ^ 2 - b i ^ 2 - a i ^ 2)
def sigma (s : Signs) (i : Id) : ℝ := if i ∈ s then 1 else -1

def queryVec : Five := !₂[0, 1, 1, 0, 0]
def candidate (s : Signs) (i : Id) : Five := !₂[x i, y i, z i, b i * sigma s i, a i]
def instancePanel (s : Signs) : Panel (Fin 5) := ⟨queryVec, candidate s, finSumFinEquiv⟩

theorem number_bounds (i : Id) : 1 ≤ number i ∧ number i ≤ 64 := by
  rcases i with i | i <;> simp only [number, Sum.elim_inl, Sum.elim_inr] <;> omega

theorem y_bounds (i : Id) : 0 < y i ∧ y i ≤ 64/1000000000 := by
  obtain ⟨lo, hi⟩ := number_bounds i
  have h₁ : (1 : ℝ) ≤ number i := by exact_mod_cast lo
  have h₂ : (number i : ℝ) ≤ 64 := by exact_mod_cast hi
  unfold y
  constructor <;> linarith

theorem z_bounds (i : Id) : 0 ≤ z i ∧ z i ≤ 1/1000000 := by
  unfold z
  split <;> norm_num

theorem b_bounds (i : Id) : -1 ≤ b i ∧ b i ≤ 1 := by
  unfold b
  split <;> norm_num

theorem a_bounds (i : Id) : 0 ≤ a i ∧ a i ≤ 100 := by
  unfold a
  split_ifs <;> norm_num

theorem sigma_sq (s : Signs) (i : Id) : sigma s i ^ 2 = 1 := by
  unfold sigma
  split <;> norm_num

theorem abs_sigma (s : Signs) (i : Id) : |sigma s i| = 1 := by
  unfold sigma
  split <;> norm_num

private theorem occupied_sq (i : Id) :
    y i ^ 2 + z i ^ 2 + b i ^ 2 + a i ^ 2 ≤ 10003 := by
  obtain ⟨yp, yl⟩ := y_bounds i
  obtain ⟨zp, zl⟩ := z_bounds i
  obtain ⟨bl, bu⟩ := b_bounds i
  obtain ⟨ap, al⟩ := a_bounds i
  linarith only [sq_le_sq' (by linarith : -(1:ℝ) ≤ y i) (by linarith : y i ≤ 1),
    sq_le_sq' (by linarith : -(1:ℝ) ≤ z i) (by linarith : z i ≤ 1),
    sq_le_sq' bl bu, sq_le_sq' (by linarith : -(100:ℝ) ≤ a i) al]

theorem x_sq (i : Id) : x i ^ 2 = R^2 - y i ^ 2 - z i ^ 2 - b i ^ 2 - a i ^ 2 := by
  apply Real.sq_sqrt
  unfold R
  linarith only [occupied_sq i]

theorem x_bounds (i : Id) : R - 2/100000000 < x i ∧ x i < R := by
  have hx : 0 ≤ x i := Real.sqrt_nonneg _
  have hx2 := x_sq i
  have occ := occupied_sq i
  unfold R at *
  constructor
  · by_contra! h
    have sq := (sq_le_sq₀ hx (by norm_num)).mpr h
    linarith
  · apply (sq_lt_sq₀ hx (by norm_num)).mp
    linarith only [hx2, sq_pos_of_pos (y_bounds i).1, sq_nonneg (z i), sq_nonneg (b i),
      sq_nonneg (a i)]

theorem inner_five (u v : Five) :
    ⟪u, v⟫_ℝ = u 0*v 0 + u 1*v 1 + u 2*v 2 + u 3*v 3 + u 4*v 4 := by
  rw [PiLp.inner_apply, Fin.sum_univ_succ, Fin.sum_univ_four]
  simp only [Real.inner_apply]
  change u 0 * v 0 + (u 1 * v 1 + u 2 * v 2 + u 3 * v 3 + u 4 * v 4) = _
  ring

theorem norm_five_sq (u : Five) :
    ‖u‖^2 = u 0^2 + u 1^2 + u 2^2 + u 3^2 + u 4^2 := by
  rw [← real_inner_self_eq_norm_sq, inner_five]
  simp only [sq]

theorem norm_two_sq (u : Two) : ‖u‖^2 = u 0^2 + u 1^2 := by
  rw [← real_inner_self_eq_norm_sq, PiLp.inner_apply, Fin.sum_univ_two]
  simp only [Real.inner_apply, sq]

theorem equal_length (s : Signs) (i : Id) : ‖(instancePanel s).rows i‖ = R := by
  have h := norm_five_sq (candidate s i)
  change ‖candidate s i‖^2 = x i^2 + y i^2 + z i^2 + (b i * sigma s i)^2 + a i^2 at h
  rw [mul_pow, sigma_sq, mul_one, x_sq] at h
  apply (sq_eq_sq₀ (norm_nonneg _) (by norm_num [R])).mp
  change ‖candidate s i‖^2 = _
  linarith only [h]

theorem project_candidate (s : Signs) (i : Id) :
    project readout ((instancePanel s).rows i) = (!₂[x i, y i] : Two) := by
  ext j
  fin_cases j <;> rfl

theorem project_query : project readout queryVec = (!₂[0, 1] : Two) := by
  ext j
  fin_cases j <;> rfl

theorem public_eq (s t : Signs) :
    (instancePanel s).observations readout = (instancePanel t).observations readout := by
  simp only [Panel.observations, project_candidate, equal_length]
  rfl

theorem locality (s : Signs) (i j : Id) (h : j ≠ i) :
    (instancePanel s).rows j = (instancePanel (flip i s)).rows j := by
  simp only [instancePanel, candidate, sigma, flip_other h]

end ProbeLimits.Coverage.Geometry
