module

public import SharedAxes.Attainment
public import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! One argument reads both the fixed-design curve and the segment of mixtures.
A relation records the jointly attainable losses in the order of the two tasks. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Set

variable {m n k : ℕ}

/-- Pareto efficiency for two quantities to be minimized. -/
def Efficient (R : ℝ → ℝ → Prop) (r s : ℝ) : Prop :=
  R r s ∧ ∀ u v, R u v → u ≤ r → v ≤ s → u = r ∧ v = s

/-- Feasible first errors at the given inclusive second ceiling. -/
def values (R : ℝ → ℝ → Prop) (B : ℝ) : Set ℝ := {r | ∃ s, R r s ∧ s ≤ B}

/-- The split parameter x runs from 0 to w. Increasing x helps the first task
and hurts the second. Every feasible pair lies above some point of the curve. -/
structure Frontier (R : ℝ → ℝ → Prop) (f g : ℝ → ℝ) (w : ℝ) : Prop where
  width : 0 ≤ w
  left : StrictMonoOn f (Icc 0 w)
  right : StrictMonoOn g (Icc 0 w)
  continuous : ContinuousOn g (Icc 0 w)
  attain : ∀ x ∈ Icc 0 w, R (f (w-x)) (g x)
  dominate : ∀ r s, R r s → ∃ x ∈ Icc 0 w, f (w-x) ≤ r ∧ g x ≤ s

theorem other_angle {w x : ℝ} (hx : x ∈ Icc 0 w) : w-x ∈ Icc 0 w :=
  ⟨sub_nonneg.mpr hx.2,sub_le_self _ hx.1⟩

namespace Frontier

variable {R : ℝ → ℝ → Prop} {f g : ℝ → ℝ} {w : ℝ} (h : Frontier R f g w)

include h

theorem individual {r s : ℝ} (hrs : R r s) : f 0 ≤ r ∧ g 0 ≤ s := by
  obtain ⟨x,hx,hr,hs⟩ := h.dominate r s hrs
  have z := left_mem_Icc.mpr h.width
  exact ⟨(h.left.monotoneOn z (other_angle hx) (other_angle hx).1).trans hr,
    (h.right.monotoneOn z hx hx.1).trans hs⟩

theorem efficient_iff (r s : ℝ) :
    Efficient R r s ↔ ∃ x ∈ Icc 0 w, r = f (w-x) ∧ s = g x := by
  constructor
  · rintro ⟨hrs,he⟩
    obtain ⟨x,hx,hr,hs⟩ := h.dominate r s hrs
    obtain ⟨er,es⟩ := he _ _ (h.attain x hx) hr hs
    exact ⟨x,hx,er.symm,es.symm⟩
  · rintro ⟨x,hx,rfl,rfl⟩
    refine ⟨h.attain x hx,?_⟩
    intro u v huv hu hv
    obtain ⟨y,hy,hr,hs⟩ := h.dominate u v huv
    have hxy : x = y := by
      rcases lt_trichotomy x y with l|e|l
      · exact ((h.right hx hy l).not_ge (hs.trans hv)).elim
      · exact e
      · exact ((h.left (other_angle hx) (other_angle hy) (sub_lt_sub_left l w)).not_ge
          (hr.trans hu)).elim
    subst y
    exact ⟨le_antisymm hu hr, le_antisymm hv hs⟩

theorem feasible_iff (B : ℝ) : (values R B).Nonempty ↔ g 0 ≤ B := by
  constructor
  · rintro ⟨r,s,hrs,hb⟩
    exact (h.individual hrs).2.trans hb
  · exact fun hb ↦ ⟨_,_,h.attain 0 (left_mem_Icc.mpr h.width),hb⟩

theorem at_split {x : ℝ} (hx : x ∈ Icc 0 w) :
    IsLeast (values R (g x)) (f (w-x)) := by
  refine ⟨⟨_,h.attain x hx,le_rfl⟩,?_⟩
  rintro r ⟨s,hrs,hs⟩
  obtain ⟨y,hy,hr,hle⟩ := h.dominate r s hrs
  have hyx := le_of_not_gt fun l ↦ (h.right hx hy l).not_ge (hle.trans hs)
  exact (h.left.monotoneOn (other_angle hx) (other_angle hy) (sub_le_sub_left hyx w)).trans hr

theorem interior {B : ℝ} (hb : B ∈ Icc (g 0) (g w)) :
    ∃! x : ℝ, x ∈ Icc 0 w ∧ g x = B ∧ IsLeast (values R B) (f (w-x)) := by
  obtain ⟨x,hx,rfl⟩ := intermediate_value_Icc h.width h.continuous hb
  exact ⟨x,⟨hx,rfl,h.at_split hx⟩,fun _ hy ↦ h.right.injOn hy.1 hx hy.2.1⟩

theorem saturated {B : ℝ} (hb : g w ≤ B) : IsLeast (values R B) (f 0) := by
  have he : R (f 0) (g w) := by simpa using h.attain w (right_mem_Icc.mpr h.width)
  refine ⟨⟨_,he,hb⟩,?_⟩
  rintro r ⟨s,hrs,_⟩
  exact (h.individual hrs).1

end Frontier

end SharedAxes.Plane
