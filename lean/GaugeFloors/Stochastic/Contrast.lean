module

public import GaugeFloors.Stochastic.Moments
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Two rank-one channels and the symmetries that preserve a fixed-axis ray. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open Matrix

structure Channel where
  x₀ : ℝ
  x₁ : ℝ
  y₀ : ℝ
  y₁ : ℝ

namespace Channel

def contrast (c : Channel) := (c.x₀-c.x₁)*(c.y₀-c.y₁)
noncomputable def clipped (c : Channel) : Channel := ⟨clip c.x₀, clip c.x₁, clip c.y₀, clip c.y₁⟩
def neg (c : Channel) : Channel := ⟨-c.x₀,-c.x₁,-c.y₀,-c.y₁⟩
def swap (c : Channel) : Channel := ⟨c.x₁,c.x₀,c.y₁,c.y₀⟩

theorem clip_neg (x : ℝ) : clip (-x) = -clip x := by
  simp only [clip, min_def, max_def]
  split_ifs <;> linarith

@[simp] theorem clipped_neg (c : Channel) : c.neg.clipped = c.clipped.neg := by
  cases c
  simp [neg, clipped, clip_neg]

@[simp] theorem clipped_swap (c : Channel) : c.swap.clipped = c.clipped.swap := rfl
@[simp] theorem contrast_neg (c : Channel) : c.neg.contrast = c.contrast := by
  simp [contrast, neg]
  ring
@[simp] theorem contrast_swap (c : Channel) : c.swap.contrast = c.contrast := by
  simp [contrast, swap]
  ring

theorem clip_diff {x y : ℝ} (h : y ≤ x) :
    0 ≤ clip x-clip y ∧ clip x-clip y ≤ x-y ∧ clip x-clip y ≤ 2 := by
  simp only [clip, min_def, max_def]
  split_ifs <;> exact ⟨by linarith, by constructor <;> linarith⟩

theorem contrast_between (c : Channel) :
    min 0 c.contrast ≤ c.clipped.contrast ∧ c.clipped.contrast ≤ max 0 c.contrast := by
  rcases le_total c.x₁ c.x₀ with hx | hx <;> rcases le_total c.y₁ c.y₀ with hy | hy
  all_goals
    have ⟨hx₀,hx₁,_⟩ := clip_diff hx
    have ⟨hy₀,hy₁,_⟩ := clip_diff hy
    have lo := mul_nonneg hx₀ hy₀
    have hi := mul_le_mul hx₁ hy₁ hy₀ (sub_nonneg.mpr hx)
    unfold contrast clipped
    dsimp only
    rw [min_def, max_def]
    split_ifs <;> constructor <;> linarith

end Channel

/-- Product entries of two raw rank-one channels and the two independent risk
bounds used by the manuscript's strict argument. Both off-diagonals are kept
so the common coordinate swap is an exact symmetry. -/
structure Certificate (δ R : ℝ) (c k : Channel) : Prop where
  diag₀ : c.x₀*c.y₀+k.x₀*k.y₀ = (1+δ)/2
  off₀₁ : c.x₀*c.y₁+k.x₀*k.y₁ = (1-δ)/2
  off₁₀ : c.x₁*c.y₀+k.x₁*k.y₀ = (1-δ)/2
  diag₁ : c.x₁*c.y₁+k.x₁*k.y₁ = (1+δ)/2
  risk : 1+δ^2-δ*(c.clipped.contrast+k.clipped.contrast) ≤ R
  slack₀₁ : 1+δ^2-δ*(c.clipped.contrast+k.clipped.contrast)-
    2*(clip c.x₀*clip c.y₁+clip k.x₀*clip k.y₁) ≤ R
  slack₁₀ : 1+δ^2-δ*(c.clipped.contrast+k.clipped.contrast)-
    2*(clip c.x₁*clip c.y₀+clip k.x₁*clip k.y₀) ≤ R

def channel (X Y : Plane ℝ) (j : Fin 2) : Channel := ⟨X 0 j,X 1 j,Y j 0,Y j 1⟩

theorem certificate_of_rounding {Ω Λ : Type*} [Fintype Ω] [Fintype Λ]
    {μ : Law Ω} {ν : Law Λ} {X Y : Plane ℝ} {t : ℝ} (h : X*Y=ray t)
    (U : Rounding μ X) (V : Rounding ν Y) :
    Certificate (1-2*t) (independentRisk (ray t) U V) (channel X Y 0) (channel X Y 1) := by
  have eq (i j : Fin 2) := congrArg (fun M : Plane ℝ ↦ M i j) h
  obtain ⟨hbase,hslack⟩ := independentLossBounds U V t
  have h₀ := hslack 0 1
  have h₁ := hslack 1 0
  have a := eq 0 0
  have b := eq 0 1
  have c := eq 1 0
  have d := eq 1 1
  simp only [ray, Matrix.mul_apply, Fin.sum_univ_two, Matrix.cons_val', Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val_fin_one, Matrix.of_apply] at a b c d
  simp only [alt, Matrix.mul_apply, Fin.sum_univ_two, Matrix.map_apply] at hbase h₀ h₁
  constructor <;> simp only [channel, Channel.clipped, Channel.contrast] <;> linarith

namespace Certificate

variable {δ R : ℝ} {c k : Channel} (h : Certificate δ R c k)
include h

theorem exchange : Certificate δ R k c := by
  rcases h with ⟨a,b,c',d,e,f,g⟩
  constructor <;> linarith

theorem negLeft : Certificate δ R c.neg k := by
  rcases h with ⟨a,b,c',d,e,f,g⟩
  constructor
  all_goals try simp only [Channel.clipped_neg, Channel.contrast_neg]
  all_goals first | assumption | simp only [Channel.neg, Channel.clip_neg, neg_mul_neg]; assumption

theorem swap : Certificate δ R c.swap k.swap := by
  rcases h with ⟨a,b,c',d,e,f,g⟩
  constructor
  all_goals try simp only [Channel.clipped_swap, Channel.contrast_swap]
  all_goals assumption

theorem contrasts : c.contrast+k.contrast=2*δ := by
  unfold Channel.contrast
  linarith only [h.diag₀,h.diag₁,h.off₀₁,h.off₁₀]

/-- Eliminating the complementary rank-one channel yields the raw determinant identity. -/
theorem determinantIdentity :
    2 * (δ*((c.x₀+c.x₁)/2)*((c.y₀+c.y₁)/2) +
        ((c.x₀-c.x₁)/2)*((c.y₀-c.y₁)/2)) = δ := by
  have h₀ : k.x₀*k.y₀ = (1+δ)/2-c.x₀*c.y₀ := by linarith [h.diag₀]
  have h₁ : k.x₁*k.y₁ = (1+δ)/2-c.x₁*c.y₁ := by linarith [h.diag₁]
  have h₂ : k.x₀*k.y₁ = (1-δ)/2-c.x₀*c.y₁ := by linarith [h.off₀₁]
  have h₃ : k.x₁*k.y₀ = (1-δ)/2-c.x₁*c.y₀ := by linarith [h.off₁₀]
  have hr : (k.x₀*k.y₀)*(k.x₁*k.y₁) = (k.x₀*k.y₁)*(k.x₁*k.y₀) := by ring
  rw [h₀,h₁,h₂,h₃] at hr
  linarith only [hr]

end Certificate
end GaugeFloors.Stochastic
