module

public import ProbeLimits.Pilot.Boundary
public import ProbeLimits.Pilot.Risk
public import ProbeLimits.Pilot.Computed
public import Mathlib.Probability.UniformOn
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

/-! The 32-row pilot from §5.2. The two total orders are fixed before
one uniform sample. Reusing the sample to choose the proxy would change
the event. This calculation is separate from the sharp 14-probe rule. -/

@[expose] public section

namespace ProbeLimits.Pilot

open Rank

attribute [local irreducible] samples approved B

/-- The executable reads one entry from the packed calculation. -/
def pilotEntry : ℕ :=
  Packed.cell (Packed.lookup (Packed.run 0 (Packed.layer 0) 64) 32) (61*570+505)

theorem pilotEntry_eq : pilotEntry = B 64 505 32 61 := by
  rw [pilotEntry,Packed.run_layer,Nat.zero_add,Packed.lookup_layer _ _ (by decide),
    Packed.row_spec _ (by decide),ite_eq_left (by decide)]

theorem sample_count : (samples 64 32).card = 1832624140942590534 := by
  rw [samples_card,Nat.choose_eq_factorial_div_factorial (by decide : 32 ≤ 64)]
  decide +kernel

/-- A pass carries at least 13 units of the radius-61 hinge. -/
theorem uniform_bound (rank : Equiv.Perm Row) (bad : kendall rank < 1/2) :
    approvalProbability rank ≤ 1185067062696872321 / 23824113832253676942 := by
  have h := risk_le rank bad
  rw [Packed.hinge_value] at h
  have hh : 13 * ((approved rank).card : ℚ) ≤ 1185067062696872321 := by exact_mod_cast h
  rw [approvalProbability,sample_count]
  norm_num
  linarith only [hh]

theorem uniform_pilot (rank : Equiv.Perm Row) :
    (kendall rank = 1 → approvalProbability rank = 1) ∧
    (kendall rank < 1/2 → approvalProbability rank ≤ 1185067062696872321 / 23824113832253676942) ∧
    (1185067062696872321 / 23824113832253676942 : ℚ) < 4975 / 100000 :=
  ⟨perfect_probability rank,uniform_bound rank,by norm_num⟩

section Draw

open Finset MeasureTheory ProbabilityTheory Rank.Bound

@[instance_reducible] def sampleSpace : MeasurableSpace Pool := ⊤
attribute [local instance] sampleSpace

noncomputable def law : Measure Pool := uniformOn (samples 64 32 : Set Pool)

theorem probability : IsProbabilityMeasure law := by
  apply isProbabilityMeasure_uniformOn' (samples 64 32).finite_toSet _ MeasurableSpace.measurableSet_top
  exact card_pos.mp (by rw [sample_count]; decide)

theorem mem_approved (rank : Equiv.Perm Row) (u : Pool) :
    u ∈ approved rank ↔ u.card = 32 ∧ (restrict (inversions rank) u).card ≤ 48 := by
  simp [approved,samples,mem_powersetCard]

theorem uniform_probability (rank : Equiv.Perm Row) :
    law.real (approved rank : Set Pool) = (approvalProbability rank : ℝ) := by
  have sub : approved rank ⊆ samples 64 32 := by unfold approved; exact filter_subset ..
  rw [measureReal_def,law,uniformOn_apply_finset' (s := samples 64 32) (t := approved rank)
      (show MeasurableSet (samples 64 32 : Set Pool) from MeasurableSpace.measurableSet_top)
      (show MeasurableSet (approved rank : Set Pool) from MeasurableSpace.measurableSet_top),
    inter_eq_right.mpr sub]
  simp [approvalProbability]

end Draw

end ProbeLimits.Pilot
