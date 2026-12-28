module

public import ProbeLimits.Rank.Bound.Marks.ReplayRows
public import ProbeLimits.Rank.Bound.Marks.ReplayScan
public import ProbeLimits.Rank.Bound.Marks.Rounding
import Mathlib.Tactic.Linarith

/-! Marked-position estimate for the unconditional two-half sampling law. The
threshold follows from transitivity in the original 505-inversion order. The
verified scans and convolution maximize over the positions compatible with it. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

theorem Marks.packedRow_eq {i j : ℕ} (sorted : i ≤ j) (small : i+j ≤ 16) :
    Marks.packedRow i j = Marks.buildRow i j (Marks.entry [] (Marks.profile (j-i)) i)
      (Marks.entry [] (Marks.profile 0) j) := by
  rw [Marks.profile_certified (d := j-i) (by omega),Marks.profile_certified (d := 0) (by decide)]
  exact Marks.packedRow_cached sorted small

theorem marked_symm (i j m : ℕ) : marked i j m = marked j i m := by
  rw [marked,marked,min_comm,max_comm]

theorem marked_le_unit {i j m : ℕ} (h : i+j ≤ 16) (b : m ≤ 505) :
    marked i j m ≤ unit := by
  change Marks.lane (Marks.packedRow (min i j) (max i j)) m ≤ unit
  rw [Marks.packedRow_eq (by omega) (by omega),Marks.lookup_buildRow _ _ _ _ b]
  exact min_le_left ..

private theorem size_value (a : Pool) (ha : Inside a) :
    size a 7 = (Marks.value (Marks.coords a) 7 : ℚ) := by
  rw [Marks.size_coords a ha,Marks.cast_value]

private theorem full_denominator :
    volume left right 7 7 = ((Marks.denominator * Marks.denominator : ℕ) : ℚ) := by
  obtain ha := Marks.coords_half false
  obtain hb := Marks.coords_half true
  change Marks.coords left = _ at ha
  change Marks.coords right = _ at hb
  rw [volume,size_value left (Or.inl (Subset.refl _)),size_value right (Or.inr (Subset.refl _)),
    ha,hb,Marks.denominator_eq,Nat.cast_mul]

attribute [local irreducible] inversions marked

private theorem sorted_marks {σ : Equiv.Perm Row} {a b : Pool} {i j : ℕ}
    (edges : (inversions σ).card = 505) (sides : Sides a b) (hi : i+a.card = 32)
    (hj : j+b.card = 32) (small : i+j ≤ 16) (sorted : i ≤ j) :
    volume a b 7 7 ≤ rate (marked i j (restrict (inversions σ) (a ∪ b)).card) *
      volume left right 7 7 := by
  let m := (restrict (inversions σ) (a ∪ b)).card
  have hm : m ≤ 505 := edges ▸ card_le_card (restrict_subset ..)
  obtain ⟨orientation,ha,hb⟩ : ∃ side, a ⊆ Marks.half side ∧ b ⊆ Marks.half (!side) :=
    sides.elim (fun h ↦ ⟨false,h⟩) (fun h ↦ ⟨true,h⟩)
  have ht := Marks.threshold ha hb hi hj small edges (m := m) rfl
  have hscore : Marks.need i j m ≤
      Marks.score (j-i) (Marks.coords a) 32 + Marks.score 0 (Marks.coords b) 32 := by
    rw [Nat.sub_eq_zero_of_le sorted] at ht
    dsimp only [Marks.need]
    omega
  have hcap : i ≤ Marks.cap (j-i) := by unfold Marks.cap; split <;> omega
  have ha' := sides.inside
  have hb' := sides.symm.inside
  have hva : i+(Marks.coords a).card = 32 := by rwa [Marks.coords_card ha']
  have hvb : j+(Marks.coords b).card = 32 := by rwa [Marks.coords_card hb']
  have hnat := Marks.joint_bound (Marks.coords_subset a) (Marks.coords_subset b)
    hva hvb hcap (by unfold Marks.cap; simp; omega) hm hscore
  rw [← Marks.packedRow_eq sorted small] at hnat
  have hmarked : marked i j m = Marks.lane (Marks.packedRow i j) m := by
    rw [marked,min_eq_left sorted,max_eq_right sorted]
    rfl
  rw [← hmarked] at hnat
  change volume a b 7 7 ≤ rate (marked i j m) * volume left right 7 7
  rw [full_denominator,volume,size_value _ ha',size_value _ hb',rate,div_mul_eq_mul_div,
    le_div_iff₀ (show 0 < (unit : ℚ) by norm_num [unit]),mul_comm _ (unit : ℚ)]
  exact_mod_cast hnat

/-- The completed position certificate works for either order of the two counts
and either physical orientation of the two current pools. -/
theorem marked_bound : MarkBound marked := by
  intro σ a b i j edges sides hi hj small
  rcases le_total i j with h|h
  · exact sorted_marks edges sides hi hj small h
  · rw [volume_symm a b,union_comm a b,marked_symm i j]
    exact sorted_marks edges sides.symm hj hi (by omega) h

end ProbeLimits.Rank.Bound
