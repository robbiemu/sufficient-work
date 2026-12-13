module

public import KVReads.Li.Reader.Lists

/-! # Joint termination, recall and the discovery bill

The control may inspect any prefix of the completed lists. We price
all blocks and all tests once. No stopped-output estimate enters here. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

open Finset
open Halfspace (precision lookup lookup_ofFn)

variable {B m H : ℕ}

/-- A measurable bound for every charge in the sampling phase. -/
noncomputable def discovery (s : Scores B m H) (v : Summary B H) (g : Grid H)
    (w : ℕ) (z : Seeds B m) : ℝ≥0∞ :=
  ∑ j, Marks.majorant (caps v g m j) w degree (Grid.boxes s v g j) (z j)

noncomputable def expectedDiscovery (m w : ℕ) (v : Summary B H) (g : Grid H) : ℝ :=
  ∑ j, Marks.limit m H w degree (caps v g m j)

/-- Every finite pass pays for its bits and operations, including failed passes. -/
def Covered (s : Scores B m H) (v : Summary B H) (g : Grid H) (w : ℕ) (x : Streams B m) :=
  ∀ j, Marks.Covered (caps v g m j) w degree (Grid.boxes s v g j) (x j)

theorem expectedDiscovery_nonneg (m w : ℕ) (v : Summary B H) (g : Grid H) :
    0 ≤ expectedDiscovery m w v g := by
  refine sum_nonneg fun j _ => ?_
  have hc := Rat.cast_nonneg (K := ℝ) |>.mpr (Grid.cap_nonneg v g (precision (B*m)) j)
  have := Marks.geometric_nonneg degree
  unfold Marks.limit caps
  positivity

variable [NeZero B] [NeZero m] [NeZero H] {s : Scores B m H}
  {v : Summary B H} {g : Grid H} {w : ℕ}

theorem discovery_measurable (hv : Sound s v) (hg : Grid.Valid g) (hw : precision (B*m) ≤ w) :
    Measurable (discovery s v g w) := by
  exact Finset.measurable_sum univ fun j _ =>
    (Marks.majorant_measurable (Grid.valid_boxes hv hg j hw) degree).comp (measurable_pi_apply j)

theorem discovery_expectation (hv : Sound s v) (hg : Grid.Valid g) (hw : precision (B*m) ≤ w) :
    (∫⁻ z, discovery s v g w z ∂law B m) ≤ ENNReal.ofReal (expectedDiscovery m w v g) := by
  have hp (j) := measurePreserving_eval (fun _ : Fin B => Marks.source m) j
  have hm (j) := Marks.majorant_measurable (Grid.valid_boxes hv hg j hw) degree
  have hnn (j : Fin B) (_ : j ∈ univ) : 0 ≤ Marks.limit m H w degree (caps v g m j) := by
    have := Rat.cast_nonneg (K := ℝ) |>.mpr (Grid.cap_nonneg v g (precision (B*m)) j)
    have := Marks.geometric_nonneg degree
    unfold Marks.limit caps
    positivity
  unfold discovery expectedDiscovery
  rw [lintegral_finsetSum (f := fun j (z : Seeds B m) =>
      Marks.majorant (caps v g m j) w degree (Grid.boxes s v g j) (z j)) univ
        (fun j _ => (hm j).comp (hp j).measurable),
    ENNReal.ofReal_sum_of_nonneg hnn]
  refine sum_le_sum fun j _ => ?_
  exact ((hp j).lintegral_comp (hm j)).trans_le
    (Marks.expected_majorant (Grid.valid_boxes hv hg j hw) degree)

theorem retrieval (hv : Sound s v) (hg : Grid.Valid g) (hw : precision (B*m) ≤ w) :
    ∀ᵐ z ∂law B m, Covered s v g w (streams z) ∧
      ∃ f r, (∀ fuel ≥ f, observe s v g w (streams z) fuel = some r) ∧
        Matched s v g z r ∧ (samplingFee r:ℝ≥0∞) ≤ discovery s v g w z := by
  have hr := ae_all_iff.mpr fun j : Fin B =>
    (measurePreserving_eval (fun _ : Fin B => Marks.source m) j).quasiMeasurePreserving.ae
      (Marks.paid_run (Grid.valid_boxes hv hg j hw) (show 4 ≤ degree by decide))
  filter_upwards [hr] with z hz
  refine ⟨fun j => (hz j).1, ?_⟩
  choose f r hok hc hfee using fun j => (hz j).2
  refine ⟨univ.sup f, Vector.ofFn r, ?_, ?_, ?_⟩
  · intro fuel h
    rw [observe_eq]
    exact collect_of_some fun j => hok j fuel ((le_sup (f:=f) (mem_univ j)).trans h)
  · intro j
    rw [lookup_ofFn]
    exact hc j
  · simp only [samplingFee, discovery, lookup_ofFn, Nat.cast_sum]
    exact sum_le_sum fun j _ => hfee j

end KVReads.Li
