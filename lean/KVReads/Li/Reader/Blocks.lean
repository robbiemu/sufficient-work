module

public import KVReads.Li.Reader.Paid

/-! # Blocks that can require local tests

Project the actual proposal list onto block numbers. Outside that image
there are no local rows on any pass. Every block still buys a maximum
per test, and the window can address a block outside the image. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

open Finset
open Halfspace (lookup)

variable {b B m H : ℕ}

/-- Distinct blocks containing at least one proposed address. -/
def activeBlocks (r : Reports B m H) := (proposals r).image Prod.fst

theorem inactive_iff (r : Reports B m H) (j : Fin B) :
    j ∉ activeBlocks r ↔ (lookup r j).proposals = ∅ := by
  rw [activeBlocks, mem_image, eq_empty_iff_forall_notMem]
  constructor
  · exact fun h i hi => h ⟨(j,i), mem_addresses.mpr hi, rfl⟩
  · rintro h ⟨⟨j',i⟩, hi, rfl⟩
    exact h i (mem_addresses.mp hi)

variable [NeZero B] [NeZero m] {db : Cache b B m} {Q : Queries H} {R : Window B m}
  {V : Values B m} {f : Policy H} {z : Seeds B m} {out : Receipt B m H}

theorem Completed.inactive (h : Completed db Q R V f z out)
    {j : Fin B} (hj : j ∉ activeBlocks out.samples) (attempt : ℕ) :
    let p := prepare db Q f
    Marks.delivered (caps p.summary p.grid m j) (streams z j) attempt = 0 :=
  h.access.empty j ((inactive_iff _ _).mp hj) attempt

noncomputable def queryBlocks (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) :=
  incurred db Q R V f fun out => (activeBlocks out.samples).card

theorem Certified.blocks (c : Certified db Q R V f) :
    (∫⁻ z, queryBlocks db Q R V f z ∂law B m) ≤ expectedProposals db Q R V f := by
  apply lintegral_mono_ae
  filter_upwards [c.done] with z hz
  obtain ⟨r, hr⟩ := hz
  rw [queryBlocks, queryProposals, incurred_eq hr.returns, incurred_eq hr.returns]
  exact Nat.cast_le.mpr (card_image_le.trans_eq (proposals_card r.samples))

/-- With m² blocks and fixed H, the expected number of blocks that
need any local tests is only O(m), independently of the scores. -/
theorem OneLevel.blocks (c : OneLevel db Q R V) :
    (∫⁻ z, queryBlocks db Q R V .paid z ∂law B m) ≤
      m * ENNReal.ofReal (1 + H * (sampleBudget H:ℝ)) :=
  c.toCertified.blocks.trans c.count

end KVReads.Li
