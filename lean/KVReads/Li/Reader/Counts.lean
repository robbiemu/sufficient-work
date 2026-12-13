module

public import KVReads.Li.Reader.Measurable
public import KVReads.Li.Reader.Skips

/-! # Expected address counts of the returned receipt

A winner is re-scored from its original key. A hit is an output address
even if it has a very small ordinary weight. Neither count measures the
integer index traffic. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

open Finset
open Halfspace (lookup precision)

variable {B m H b : ℕ} [NeZero B] [NeZero m]
  {db : Cache b B m} {Q : Queries H} {R : Window B m} {V : Values B m} {f : Policy H}

noncomputable section

def queryProposals (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) := incurred db Q R V f (fun out => proposed out.samples)

def queryKeys (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) :=
  incurred db Q R V f (fun out => (keyRows out.plan R out.samples).card)

def queryValues (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) :=
  incurred db Q R V f (fun out => (valueRows R out.samples).card)

def noneProposed (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) (j : Fin B) : Set (Seeds B m) :=
  {z | ∃ out, result db Q R V f z = some out ∧ (lookup out.samples j).proposals = ∅}

variable (done : ∀ᵐ z ∂law B m, ∃ out, Completed db Q R V f z out)

include done in
theorem observed_skip (j : Fin B) :
    law B m (noneProposed db Q R V f j) = law B m (emptyEvent (prepare db Q f) j) := by
  apply measure_congr
  filter_upwards [done] with z hz
  obtain ⟨out,hr⟩ := hz
  simp only [noneProposed, Set.mem_ofPred_eq, hr.returns, Option.some.injEq, hr.skipped]
  exact ⟨fun ⟨_,rfl,h⟩ => h, fun h => ⟨out,rfl,h⟩⟩

include done in
theorem observed_proposals :
    ∫⁻ z, queryProposals db Q R V f z ∂law B m =
      ∫⁻ z, proposalCount (prepare db Q f) z ∂law B m := by
  apply lintegral_congr_ae
  filter_upwards [done] with z hz
  obtain ⟨out,hr⟩ := hz
  rw [queryProposals, incurred_eq hr.returns, hr.access.count]

private theorem plus_fixed {d : Seeds B m → ℝ≥0∞} (n : ℕ)
    (hle : ∀ᵐ z ∂law B m, d z ≤ (n:ℝ≥0∞) + queryProposals db Q R V f z) :
    (∫⁻ z, d z ∂law B m) ≤ (n:ℝ≥0∞) + ∫⁻ z, queryProposals db Q R V f z ∂law B m := by
  refine (lintegral_mono_ae hle).trans_eq ?_
  rw [lintegral_add_left measurable_const, lintegral_const, measure_univ, mul_one]

include done in
theorem observed_keys :
    (∫⁻ z, queryKeys db Q R V f z ∂law B m) ≤
      ((B*H + (addresses R).card:ℕ):ℝ≥0∞) + ∫⁻ z, queryProposals db Q R V f z ∂law B m := by
  apply plus_fixed
  filter_upwards [done] with z hz
  obtain ⟨out,hr⟩ := hz
  rw [queryKeys, queryProposals, incurred_eq hr.returns, incurred_eq hr.returns, ← Nat.cast_add]
  exact Nat.cast_le.mpr (keyRows_le ..)

include done in
theorem observed_values :
    (∫⁻ z, queryValues db Q R V f z ∂law B m) ≤
      ((addresses R).card:ℝ≥0∞) + ∫⁻ z, queryProposals db Q R V f z ∂law B m := by
  apply plus_fixed
  filter_upwards [done] with z hz
  obtain ⟨out,hr⟩ := hz
  rw [queryValues, queryProposals, incurred_eq hr.returns, incurred_eq hr.returns, ← Nat.cast_add]
  exact Nat.cast_le.mpr ((card_le_card hr.access.values).trans
    ((card_union_le ..).trans_eq (congrArg _ (proposals_card _))))

end
end KVReads.Li
