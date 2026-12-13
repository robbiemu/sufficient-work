module

public import KVReads.Li.Basic
public import KVReads.Li.Marks.Tape

/-! # One product tape on original row addresses

Each block consumes its own streams. The change of variables below is
performed once per cache, before any projection to a head or a level.
It preserves the full product law. -/

@[expose] public section

open MeasureTheory Set

namespace KVReads.Li

open SharedMarks
open SharedMarks.ChargedAccuracy (tapeLaw)

abbrev Seeds (B m : ℕ) := Fin B → Marks.Seed m
abbrev Streams (B m : ℕ) := Fin B → Marks.Bits m

noncomputable abbrev law (B m : ℕ) : Measure (Seeds B m) :=
  Measure.pi fun _ => Marks.source m

variable {B m : ℕ} {c : Fin B → ℚ}

/-- Read-only random bit sources, indexed by block. -/
noncomputable def streams (z : Seeds B m) : Streams B m := fun j => Marks.digits (z j)

/-- The coordinates of unopened rows exist in this coupling alone. -/
noncomputable def complete (c : Fin B → ℚ) (z : Seeds B m) (a : Address B m) : ℝ :=
  Marks.tape (c a.1) (z a.1) a.2

private theorem rectangle (c : Fin B → ℚ) (s : Address B m → Set ℝ) :
    complete c ⁻¹' univ.pi s = univ.pi fun j =>
      Marks.tape (c j) ⁻¹' univ.pi (fun i => s (j,i)) := by
  ext z
  simp [complete, Prod.forall]

theorem complete_preserving (m : ℕ) (hc : ∀ j, 0 < c j) (hu : ∀ j, c j ≤ 1) :
    MeasurePreserving (complete c) (law B m) (tapeLaw (Address B m)) := by
  have hp (j) := Marks.tape_preserving m (hc j) (hu j)
  have hm : Measurable (complete c (m := m)) := by
    refine Measurable.of_eval fun a => ?_
    exact (measurable_pi_apply a.2).comp ((hp a.1).measurable.comp (measurable_pi_apply a.1))
  refine ⟨hm, Eq.symm (Measure.pi_eq fun s hs => ?_)⟩
  rw [Measure.map_apply hm (MeasurableSet.univ_pi hs), rectangle, Measure.pi_pi,
    Fintype.prod_prod_type]
  refine Finset.prod_congr rfl fun j _ => ?_
  rw [(hp j).measure_preimage (MeasurableSet.univ_pi
    (fun i => hs (j,i))).nullMeasurableSet, Measure.pi_pi]

theorem complete_support (m : ℕ) (hc : ∀ j, 0 < c j) (hu : ∀ j, c j ≤ 1) :
    ∀ᵐ z ∂law B m, ∀ a, complete c z a ∈ Ioc (0:ℝ) 1 := by
  refine ae_all_iff.mpr fun a => ?_
  have he := (measurePreserving_eval (fun _ : Address B m => intervalLaw 0 1) a).comp
    (complete_preserving m hc hu)
  exact he.quasiMeasurePreserving.ae Marks.unit_support

/-- Every prescribed finite joint prefix has exactly the fair-bit probability,
including prescriptions of different lengths for different blocks and slots. -/
theorem fair_prefixes (g : Fin B → Fin (m+1) → ℕ) (l : Fin B → Fin m → ℕ)
    (gb : ∀ j i, Fin (g j i) → Bool) (lb : ∀ j i, Fin (l j i) → Bool) :
    law B m {z | ∀ j,
      (∀ i, (fun b : Fin (g j i) => (streams z j).gap i b.val) = gb j i) ∧
      (∀ i, (fun b : Fin (l j i) => (streams z j).mark i b.val) = lb j i)} =
      ∏ j, ((∏ i, ENNReal.ofReal (1/(2:ℝ)^(g j i))) *
        ∏ i, ENNReal.ofReal (1/(2:ℝ)^(l j i))) := by
  let A (j : Fin B) := {z : Marks.Seed m |
    (∀ i, (fun b : Fin (g j i) => (Marks.digits z).gap i b.val) = gb j i) ∧
    (∀ i, (fun b : Fin (l j i) => (Marks.digits z).mark i b.val) = lb j i)}
  have h := Measure.pi_pi (fun _ => Marks.source m) A
  rw [show univ.pi A = {z : Seeds B m | ∀ j, z j ∈ A j} by ext; simp] at h
  exact h.trans (Finset.prod_congr rfl fun j _ => Marks.fair_prefixes (g j) (l j) (gb j) (lb j))

end KVReads.Li
