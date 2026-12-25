module

public import WordBudget.Randomization
public import WordBudget.Witness

@[expose] public section

open Std Lean.Grind

namespace WordBudget

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem exact_zero (m : Access) : Attains m (costOf m : R) 0 := by
  cases m with
  | separate => exact separate_zero
  | joint => exact joint_zero

theorem exact_cut (m : Access) : Attains m (0 : R) (cutOf m) := by
  cases m with
  | separate => exact separate_cut
  | joint => exact joint_cut

theorem frontier (m : Access) : Answer m (costOf m : R) (cutOf m) := by
  constructor
  · rintro B x ⟨y, ⟨b,h⟩, hy⟩
    have bounds := sums_bounds h
    have := bounds.first
    have := bounds.second
    grind
  · exact ⟨0, exact_zero m, by grind⟩
  · rintro x ⟨y, ⟨b,h⟩, hy⟩
    have bounds := sums_bounds h
    have := bounds.second
    have := bounds.costAtZero (by grind)
    grind
  · exact approach m
  · intro B
    constructor
    · rintro ⟨y, ⟨b,h⟩, hy⟩
      have := (sums_bounds h).cutAtZero (by grind)
      grind
    · intro h
      exact ⟨cutOf m, exact_cut m, h⟩

theorem solution : Challenge R := ⟨frontier .separate, frontier .joint⟩

/-- Nonempty feasible set without a smallest first error. -/
theorem no_minimum {m : Access} {B : R} (hb : 0 < B) (hc : B < cutOf m) :
    (∃ x, Feasible m B x) ∧ (∀ x, Feasible m B x → ∃ y, Feasible m B y ∧ y < x) := by
  have h := frontier (R := R) m
  refine ⟨?_, ?_⟩
  · obtain ⟨x, hx, _⟩ := h.approach hb hb
    exact ⟨x, hx⟩
  · intro x hx
    have := (h.nonneg hx).2
    have hn : x ≠ 0 := by
      intro he
      rw [he] at hx
      have := (h.threshold B).mp hx
      grind
    exact h.approach hb (by grind)

end WordBudget
