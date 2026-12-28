module

public import SharedAxes.Plane.Fixed
public import SharedAxes.Plane.Chord
public import SharedAxes.ConditionalModes
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Condition on the supplied mode before rounding. Any law with integrable
conditional losses respects the same supporting line. A Bernoulli law on the
two endpoint designs attains every point of the line. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Matrix Set MeasureTheory

variable {m n k : ℕ}

variable {a b : ℕ}

/-- Two conditional errors, averaged under a common law on modes. -/
def Mixed (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) (r s : ℝ) : Prop :=
  ∃ (Ω : Type) (_ : MeasurableSpace Ω) (μ : Measure Ω) (_ : IsProbabilityMeasure μ)
    (p : Ω → Policy A B D), Integrable (fun i ↦ (p i).lossOne) μ ∧
    Integrable (fun i ↦ (p i).lossTwo) μ ∧
    (∫ i, (p i).lossOne ∂μ) = r ∧ (∫ i, (p i).lossTwo ∂μ) = s

variable {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ}

theorem fixed_mixed {r s : ℝ} (h : Fixed A B D r s) : Mixed A B D r s := by
  obtain ⟨p,rfl,rfl⟩ := h
  exact ⟨Unit,inferInstance,Measure.dirac (),inferInstance,fun _ ↦ p,
    integrable_const _,integrable_const _,by simp,by simp⟩

theorem mixed_lower {r s : ℝ} (h : Mixed A B D r s) :
    nuclearFloor (A * B) ≤ r ∧ nuclearFloor (A * D) ≤ s := by
  obtain ⟨Ω,space,μ,prob,p,hr,hs,rfl,rfl⟩ := h
  exact conditional_mixture_lower_bounds μ p hr hs

/-- False selects the point with the smaller second loss. -/
def coin (t : ℝ) : Measure Bool :=
  ENNReal.ofReal (1-t) • Measure.dirac false + ENNReal.ofReal t • Measure.dirac true

theorem coin_prob {t : ℝ} (ht : t ∈ Icc (0:ℝ) 1) : IsProbabilityMeasure (coin t) := by
  rw [isProbabilityMeasure_iff,coin,_root_.add_apply,_root_.smul_apply,_root_.smul_apply]
  simp only [Measure.dirac_apply_of_mem (mem_univ _),smul_eq_mul,mul_one,
    ← ENNReal.ofReal_add (sub_nonneg.mpr ht.2) ht.1,sub_add_cancel,ENNReal.ofReal_one]

theorem coin_mean {t : ℝ} (ht : t ∈ Icc (0:ℝ) 1) (h : Bool → ℝ) :
    (∫ i, h i ∂coin t) = (1-t)*h false + t*h true := by
  unfold coin
  rw [integral_add_measure (Integrable.of_finite.smul_measure ENNReal.ofReal_ne_top)
    (Integrable.of_finite.smul_measure ENNReal.ofReal_ne_top)]
  rw [integral_smul_measure, integral_smul_measure, integral_dirac, integral_dirac,
    ENNReal.toReal_ofReal ht.1, ENNReal.toReal_ofReal (sub_nonneg.mpr ht.2),
    smul_eq_mul,smul_eq_mul]

variable {f g : ℝ → ℝ} {w : ℝ}

/-- The same two preinstalled policies work at every mixture parameter. -/
theorem two_modes (h : Frontier (Fixed A B D) f g w) :
    ∃ p : Bool → Policy A B D, (p false).lossOne = f w ∧ (p false).lossTwo = g 0 ∧
      (p true).lossOne = f 0 ∧ (p true).lossTwo = g w ∧
      ∀ t ∈ Icc (0:ℝ) 1,
        (∫ i, (p i).lossOne ∂coin t) = line f w (1-t) ∧
        (∫ i, (p i).lossTwo ∂coin t) = line g w t := by
  obtain ⟨u,h₁,h₂⟩ := h.attain 0 (left_mem_Icc.mpr h.width)
  obtain ⟨v,h₃,h₄⟩ := h.attain w (right_mem_Icc.mpr h.width)
  rw [sub_zero] at h₁
  rw [sub_self] at h₃
  let p (i : Bool) := if i then v else u
  refine ⟨p,h₁,h₂,h₃,h₄,?_⟩
  intro t ht
  rw [coin_mean ht, coin_mean ht]
  simp only [p,Bool.false_eq_true, ↓reduceIte,h₁,h₂,h₃,h₄,line]
  constructor <;> ring

/-- The normalized chord bound is linear in the conditional losses. -/
theorem conditional_chord (h : Frontier (Fixed A B D) f g w) (hw : 0 < w)
    (hf : StrictConcaveOn ℝ (Icc 0 w) f) (hg : StrictConcaveOn ℝ (Icc 0 w) g)
    {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (p : Ω → Policy A B D) (hu : Integrable (fun i ↦ (p i).lossOne) μ)
    (hv : Integrable (fun i ↦ (p i).lossTwo) μ) :
    1 ≤ share f w (∫ i, (p i).lossOne ∂μ) + share g w (∫ i, (p i).lossTwo ∂μ) := by
  have u : Integrable (fun i ↦ share f w (p i).lossOne) μ :=
    (hu.sub (integrable_const _)).div_const _
  have v : Integrable (fun i ↦ share g w (p i).lossTwo) μ :=
    (hv.sub (integrable_const _)).div_const _
  have lower := integral_mono (integrable_const _) (u.add v)
    (fun i ↦ chord_bound h hw hf hg ⟨p i,rfl,rfl⟩)
  simp only [Pi.add_apply] at lower
  rw [integral_add u v] at lower
  simp only [share,integral_div, integral_sub hu (integrable_const _),
    integral_sub hv (integrable_const _), integral_const, probReal_univ, one_smul] at lower
  exact lower

theorem mixed_frontier (h : Frontier (Fixed A B D) f g w) (hw : 0 < w)
    (hf : StrictConcaveOn ℝ (Icc 0 w) f) (hg : StrictConcaveOn ℝ (Icc 0 w) g) :
    Frontier (Mixed A B D) (line f w) (line g w) 1 := by
  refine ⟨zero_le_one,(line_increasing hw h.left).strictMonoOn _,
    (line_increasing hw h.right).strictMonoOn _, ?_, ?_, ?_⟩
  · unfold line
    fun_prop
  · intro t ht
    obtain ⟨p,_,_,_,_,hp⟩ := two_modes h
    have := coin_prob ht
    exact ⟨Bool,inferInstance,coin t,inferInstance,p,Integrable.of_finite,Integrable.of_finite,hp t ht⟩
  · rintro _ _ ⟨Ω,space,μ,prob,p,hu,hv,rfl,rfl⟩
    have lower (i : Ω) : f 0 ≤ (p i).lossOne ∧ g 0 ≤ (p i).lossTwo :=
      h.individual ⟨p i,rfl,rfl⟩
    refine segment_dominates h hw ?_ ?_ (conditional_chord h hw hf hg μ p hu hv)
    · simpa using integral_mono (integrable_const _) hu (fun i ↦ (lower i).1)
    · simpa using integral_mono (integrable_const _) hv (fun i ↦ (lower i).2)

end SharedAxes.Plane
