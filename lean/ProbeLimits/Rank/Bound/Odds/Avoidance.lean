module

public import ProbeLimits.Rank.Bound.Odds.Slots
public import ProbeLimits.Rank.Bound.Odds.Rounding

/-! Bound avoidance in one half. The extremizer uses the lightest forbidden
weights, the heaviest permitted weights, and the smallest admissible draw. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

open Finset

private theorem positive_append {xs ys : List ℕ}
    (hx : ∀ x ∈ xs, 0 < x) (hy : ∀ y ∈ ys, 0 < y) :
    ∀ z ∈ xs ++ ys, 0 < z := fun z hz ↦ (List.mem_append.mp hz).elim (hx z) (hy z)

theorem half_avoid {p : Pool} (h : Inside p) (N : Pool) {s k i : ℕ}
    (hcap : i + p.card ≤ 32) (hdraw : s ≤ k) :
    size (p \ N) k ≤ rate (avoidHalf i (p ∩ N).card s) * size p k := by
  let forbidden := p ∩ N
  let allowed := p \ N
  have hjoin : forbidden ∪ allowed = p := by ext x; simp [forbidden,allowed]
  have dis : Disjoint forbidden allowed :=
    disjoint_left.mpr fun _ hf ha ↦ (mem_sdiff.mp ha).2 (mem_inter.mp hf).2
  have count : forbidden.card + allowed.card = p.card := by
    rw [← card_union_of_disjoint dis,hjoin]
  have hf : Inside forbidden := h.mono inter_subset_left
  have ha : Inside allowed := h.mono sdiff_subset
  by_cases enough : k ≤ allowed.card
  · let lightest := block 0 forbidden.card
    let heaviest := block (i + forbidden.card) (32 - (i + forbidden.card))
    have low : Ordered lightest (weights forbidden) := lower_block hf
    have high : Ordered (weights allowed) heaviest := upper_block ha (by omega)
    have lowDen : es (lightest ++ heaviest) s ≤ es (weights forbidden ++ heaviest) s := by
      simpa only [es_append_comm heaviest lightest,es_append_comm heaviest (weights forbidden)]
        using (low.prefix heaviest).coeff s
    have best : es (weights allowed) s * es (lightest ++ heaviest) s ≤
        es heaviest s * es (weights forbidden ++ weights allowed) s :=
      (Nat.mul_le_mul_left _ lowDen).trans (high.with_forbidden (weights forbidden) le_rfl)
    have den := es_positive (positive_append (weights_positive forbidden) (weights_positive allowed))
      s (by simp only [List.length_append,weights_length hf,weights_length ha]; omega)
    have draw := (larger_draw (weights allowed) (weights forbidden) hdraw).trans_eq (mul_comm ..)
    have raw := cross_trans den draw best
    have optDen : 0 < es (lightest ++ heaviest) s := es_positive
      (positive_append (block_positive 0 forbidden.card)
        (block_positive (i + forbidden.card) (32 - (i + forbidden.card)))) s
      (by simp only [List.length_append,block_length]; omega)
    have both := es_union (hjoin ▸ h : Inside (forbidden ∪ allowed)) dis k
    rw [hjoin] at both
    have grid := round_upper optDen raw
    rw [es_weights ha,both] at grid
    exact grid
  · have zero : size allowed k = 0 := elem_eq_zero wt (by omega)
    change size allowed k ≤ _
    rw [zero]
    exact mul_nonneg (rate_nonneg _) (size_nn _ _)

end ProbeLimits.Rank.Bound.Odds
