module

public import CyclicCover.Proof

/-! Exact thresholds, the five-bit compressed phases, and nonintegral starts. -/

@[expose] public section

namespace CyclicCover.Examples

theorem five_bit :
    (List.range 8).map (design 8 8 3) =
      [(0, 0), (3, 1), (6, 2), (1, 3), (4, 4), (7, 5), (2, 6), (5, 7)] ∧
    Selects 8 8 3 3 (design 8 8 3) (locate 8 8 3) :=
  ⟨rfl, sufficient (by decide) (by decide)⟩

theorem joint : Selects 16 32 3 3 (design 16 32 3) (locate 16 32 3) :=
  sufficient (by decide) (by decide)

/-- At widths 1/3 and 3/8 the area is exactly one, but a fiber fails. -/
theorem area_fails :
    8 * 8 * 9 = 24 * 24 ∧ ¬ ∃ layout, Covers 24 8 8 9 layout := by
  rw [cover_iff _ _ _ _ (by decide)]
  decide

/-- The second width drops from 12/32 to 11/32. The first must reach 16/32. -/
theorem drop :
    Selects 32 8 16 11 (design 32 8 11) (locate 32 8 11) ∧
    ¬ ∃ layout, Covers 32 8 15 11 layout := by
  refine ⟨sufficient (by decide) (by decide), ?_⟩
  rw [cover_iff _ _ _ _ (by decide)]
  decide

theorem rounded_grid :
    (List.range 4).map (design 5 4 3) = [(0, 0), (0, 2), (2, 0), (2, 2)] ∧
    Selects 5 4 3 3 (design 5 4 3) (locate 5 4 3) :=
  ⟨rfl, sufficient (by decide) (by decide)⟩

theorem rounded_step :
    (List.range 5).map (design 7 5 3) = [(0, 0), (4, 1), (1, 2), (5, 4), (2, 5)] ∧
    locate 7 5 3 6 0 = 4 ∧ Selects 7 5 5 3 (design 7 5 3) (locate 7 5 3) :=
  ⟨rfl, rfl, sufficient (by decide) (by decide)⟩

theorem empty : feasible 8 0 8 8 = false ∧ feasible 8 8 8 0 = false :=
  ⟨rfl, rfl⟩

end CyclicCover.Examples
