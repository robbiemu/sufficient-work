module

public import KVReads.Li.Reader.Footprint

/-! # How many distinct rows?

The proposed set is a measurable random count under the same coupling
as the output. Repeated attempts change the charge, not these addresses.
The bound with the winners and window added may count a row twice. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

open Finset
open Halfspace (precision lookup)

variable {b B m H : ℕ}

noncomputable def proposalCount (p : Plan B m H) (z : Seeds B m) : ℝ≥0∞ :=
  ∑ j, Marks.count (caps p.summary p.grid m j) (z j)

theorem proposal_integral {p : Plan B m H} (hc : ∀ j, 0 < caps p.summary p.grid m j) :
    (∫⁻ z, proposalCount p z ∂law B m) =
      m * ENNReal.ofReal (∑ j, (caps p.summary p.grid m j:ℝ)) := by
  let c := caps p.summary p.grid m
  have hp (j) := measurePreserving_eval (fun _ : Fin B => Marks.source m) j
  have hu (j) : c j ≤ 1 := Grid.cap_unit ..
  have hm (j) := Marks.count_measurable m (hc j) (hu j)
  have hn (j) (_ : j ∈ univ) : (0:ℝ) ≤ c j := by exact_mod_cast (hc j).le
  unfold proposalCount
  rw [lintegral_finsetSum (f := fun j (z : Seeds B m) => Marks.count (c j) (z j)) univ
    (fun j _ => (hm j).comp (hp j).measurable), ENNReal.ofReal_sum_of_nonneg hn, mul_sum]
  exact sum_congr rfl fun j _ => ((hp j).lintegral_comp (hm j)).trans
    (Marks.expected_count m (hc j) (hu j))

variable [NeZero B] [NeZero m] {s : Scores B m H} {p : Plan B m H} {z : Seeds B m}
  {r : Reports B m H}

theorem Matched.count (hr : Matched s p.summary p.grid z r) :
    proposalCount p z = (proposed r:ℝ≥0∞) := by
  simp only [proposalCount, proposed, Nat.cast_sum, Marks.count]
  refine sum_congr rfl fun j _ => ?_
  let c := caps p.summary p.grid m j
  have he : (lookup r j).proposals = univ.filter fun i => Marks.tape c (z j) i ≤ (c:ℝ) := by
    ext i
    simp [(hr j).proposals, c]
  rw [he, ← sum_boole]
  refine sum_congr rfl fun i _ => ?_
  change (Marks.proposed c i).indicator (fun _ => (1:ℝ≥0∞)) (z j) = _
  by_cases hi : Marks.tape c (z j) i ≤ (c:ℝ) <;> simp [Marks.proposed, Set.indicator, hi]

theorem Matched.key_bound (hr : Matched s p.summary p.grid z r) (R : Window B m) :
    ((keyRows p R r).card : ℝ≥0∞) ≤
      ((B * H + (addresses R).card : ℕ):ℝ≥0∞) + proposalCount p z := by
  rw [hr.count, ← Nat.cast_add]
  exact_mod_cast keyRows_le p R r

variable [NeZero H] {db : Cache b B m} {Q : Queries H}

theorem Ready.expected_proposals (hp : Ready db Q .paid p) :
    (∫⁻ z, proposalCount p z ∂law B m) ≤
      m * ENNReal.ofReal (1 + H * (sampleBudget H:ℝ)) := by
  rw [proposal_integral (fun j => Grid.cap_pos hp.valid hp.sound.positive (precision (B*m)) j)]
  exact mul_le_mul_right (ENNReal.ofReal_le_ofReal hp.budget) _

end KVReads.Li
