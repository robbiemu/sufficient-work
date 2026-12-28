module

public import SharedAxes.Plane.Mixture
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Theorem 6. Every budget, with and without conditional mixtures, at joint
output rank at most two. Only the supplied factors and their contraction
bounds enter the top-level statement. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Matrix Set Real

variable {m n k : ℕ}

variable {a b : ℕ}

variable {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ}

/-- A complete tradeoff consists of the deterministic curve, the mixed
segment, and a strict separation at every interior deterministic point.
The budget rules are in Frontier.feasible_iff, interior and saturated. -/
structure Tradeoff (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) (f g : ℝ → ℝ) (w : ℝ) : Prop where
  angle : w ∈ Ioc 0 (π/4)
  first : f 0 = nuclearFloor (A * B)
  second : g 0 = nuclearFloor (A * D)
  fixed : Frontier (Fixed A B D) f g w
  mixed : Frontier (Mixed A B D) (line f w) (line g w) 1
  strict : ∀ x ∈ Ioo 0 w, 1 < share f w (f (w-x)) + share g w (g x)

/-- The formula is valid in any orthonormal coordinates on the joint plane
and for any ordered spectral bases of the two restrictions. -/
theorem of_coordinates (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (hn : ¬ Commute (gram (A * B)) (gram (A * D)))
    (f : Frame (A * B) (A * D)) (s : Spectrum (f.Uᵀ * (A * B))) (t : Spectrum (f.Uᵀ * (A * D))) :
    Tradeoff A B D (d s.a s.b) (d t.a t.b) (gap s.axes t.axes) := by
  obtain ⟨hs,ht⟩ := strict_spectra f hn s t
  have fixed := fixed_frontier hB hD f s t hs ht
  have pos := gap_pos hn f s t hs ht fixed
  have upper := (gap_mem s.axes t.axes).2
  have sub : Icc 0 (gap s.axes t.axes) ⊆ Icc 0 (π/4) := Icc_subset_Icc le_rfl upper
  have left := (d_concave s.nonneg hs).subset sub (convex_Icc ..)
  have right := (d_concave t.nonneg ht).subset sub (convex_Icc ..)
  exact ⟨⟨pos,upper⟩,floor f.iso f.first s hs,floor f.iso f.second t ht,fixed,
    mixed_frontier fixed pos left right,fun _ hx ↦ strict_chord fixed pos left right hx⟩

/-- The coincident-minimum case needs no rank hypothesis. -/
theorem common_minimum (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (hc : Commute (gram (A * B)) (gram (A * D))) {budget : ℝ}
    (hb : nuclearFloor (A * D) ≤ budget) :
    IsLeast (budgetValues A B D budget) (nuclearFloor (A * B)) ∧
    IsLeast (values (Mixed A B D) budget) (nuclearFloor (A * B)) := by
  obtain ⟨p,hp,hq⟩ := (simultaneous_floors_iff A B D hB hD).mpr hc
  refine ⟨commuting_budget_minimum A B D hB hD hc hb,⟨_,fixed_mixed ⟨p,hp,hq⟩,hb⟩,?_⟩
  rintro _ ⟨s,h,_⟩
  exact (mixed_lower h).1

/-- The noncommuting case has a plane, two eigenvalue gaps and a positive
axis separation. All three facts follow from the stated hypotheses. -/
theorem plane_tradeoff (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (hr : jointRank (A * B) (A * D) ≤ 2) (hn : ¬ Commute (gram (A * B)) (gram (A * D))) :
    ∃ (f : Frame (A * B) (A * D)) (s : Spectrum (f.Uᵀ * (A * B)))
      (t : Spectrum (f.Uᵀ * (A * D))), s.b < s.a ∧ t.b < t.a ∧
        Tradeoff A B D (d s.a s.b) (d t.a t.b) (gap s.axes t.axes) := by
  have h : jointRank (A * B) (A * D) = 2 := by
    by_contra ne
    exact hn (commute_low _ _ (by omega))
  obtain ⟨f⟩ := frame _ _ h
  obtain ⟨s⟩ := spectrum (f.Uᵀ * (A * B))
  obtain ⟨t⟩ := spectrum (f.Uᵀ * (A * D))
  obtain ⟨hs,ht⟩ := strict_spectra f hn s t
  exact ⟨f,s,t,hs,ht,of_coordinates hB hD hn f s t⟩

theorem Frontier.minimum {R : ℝ → ℝ → Prop} {f g : ℝ → ℝ} {w budget : ℝ}
    (h : Frontier R f g w) (hb : g 0 ≤ budget) : ∃ r, IsLeast (values R budget) r := by
  rcases le_total (g w) budget with h₁|h₁
  · exact ⟨_,h.saturated h₁⟩
  · obtain ⟨x,⟨_,_,hx⟩,_⟩ := h.interior ⟨hb,h₁⟩
    exact ⟨_,hx⟩

/-- For both services the same floor decides feasibility. When feasible,
the infimum is a minimum, including in rank zero and at a tight ceiling. -/
theorem all_budgets (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (hr : jointRank (A * B) (A * D) ≤ 2) (budget : ℝ) :
    ((budgetValues A B D budget).Nonempty ↔ nuclearFloor (A * D) ≤ budget) ∧
    ((values (Mixed A B D) budget).Nonempty ↔ nuclearFloor (A * D) ≤ budget) ∧
    (nuclearFloor (A * D) ≤ budget → (∃ r, IsLeast (budgetValues A B D budget) r) ∧
      ∃ s, IsLeast (values (Mixed A B D) budget) s) := by
  have feasible := budget_feasible_iff A B D hB hD budget
  refine ⟨feasible,⟨?_,?_⟩,?_⟩
  · rintro ⟨_,_,h,hb⟩
    exact (mixed_lower h).2.trans hb
  · intro hb
    obtain ⟨r,p,he,h⟩ := feasible.mpr hb
    exact ⟨r,_,fixed_mixed ⟨p,he,rfl⟩,h⟩
  · intro hb
    by_cases hc : Commute (gram (A * B)) (gram (A * D))
    · obtain ⟨fixed,mixed⟩ := common_minimum hB hD hc hb
      exact ⟨⟨_,fixed⟩,⟨_,mixed⟩⟩
    obtain ⟨f,s,t,_,_,h⟩ := plane_tradeoff hB hD hr hc
    rw [← fixed_values]
    exact ⟨h.fixed.minimum (h.second.trans_le hb),h.mixed.minimum
      (by simpa only [line, zero_mul, add_zero, h.second] using hb)⟩

end SharedAxes.Plane
