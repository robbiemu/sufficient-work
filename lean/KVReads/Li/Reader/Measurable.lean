module

public import KVReads.Li.Reader.Result
public import KVReads.Li.Marks.Measurable

/-! # Measurability of the returned words and the actual bill

Every bounded observation is a function of a countable family of
possible block reports. Take a countable union over observation lengths.
Neither a real-code cost oracle nor a measurable selection is needed. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.Li

variable {b B m H : ℕ}

private theorem joint {α ι Ω : Type} [Countable ι] [Countable (ι → α)]
    [MeasurableSpace Ω] (f : Ω → ι → α)
    (hf : ∀ i a, MeasurableSet {z | f z i = a}) (P : (ι → α) → Prop) :
    MeasurableSet {z | P (f z)} := by
  have he : {z | P (f z)} = ⋃ y : {y // P y}, ⋂ i, {z | f z i = y.val i} := by
    ext z
    simp only [mem_ofPred_eq, mem_iUnion, mem_iInter]
    exact ⟨fun h => ⟨⟨f z,h⟩,fun _ => rfl⟩, fun ⟨y,hy⟩ => (funext hy).symm ▸ y.property⟩
  rw [he]
  exact MeasurableSet.iUnion fun _ => MeasurableSet.iInter fun i => hf i _

theorem reports_measurable (s : Scores B m H) (v : Summary B H) (g : Grid H)
    (w fuel : ℕ) (P : Option (Reports B m H) → Prop) :
    MeasurableSet {z | P (observe s v g w (streams z) fuel)} := by
  simp only [observe_eq]
  let f (z : Seeds B m) (j : Fin B) :=
    Marks.run (caps v g m j) w degree (Grid.boxes s v g j) (streams z j) fuel
  refine joint f (fun j a => ?_) (fun y => P (collect y))
  have hm : Measurable (fun z : Seeds B m => z j) := measurable_pi_apply j
  exact (Marks.run_preimage (caps v g m j) w degree (Grid.boxes s v g j) fuel {a}).preimage hm

variable [NeZero B] [NeZero m]
  (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m) (f : Policy H)

theorem query_measurable (fuel : ℕ) (P : Option (Receipt B m H) → Prop) :
    MeasurableSet {z | P (query db Q R V f (streams z) fuel)} :=
  let p := prepare db Q f
  let s := scores (source db) Q
  let w := tariffBits B m H b f.bits
  reports_measurable s p.summary p.grid w fuel (fun a => P (a.map (finish s R V w p)))

theorem returned_measurable (P : Receipt B m H → Prop) :
    MeasurableSet {z | ∃ out, result db Q R V f z = some out ∧ P out} := by
  have he : {z | ∃ out, result db Q R V f z = some out ∧ P out} =
      ⋃ fuel, {z | ∃ out, query db Q R V f (streams z) fuel = some out ∧ P out} := by
    ext z
    simp only [mem_ofPred_eq, mem_iUnion, result_iff]
    exact ⟨fun ⟨r,⟨k,hk⟩,hp⟩ => ⟨k,r,hk,hp⟩, fun ⟨k,r,hk,hp⟩ => ⟨r,⟨k,hk⟩,hp⟩⟩
  rw [he]
  exact MeasurableSet.iUnion fun k =>
    query_measurable db Q R V f k (fun a => ∃ r, a = some r ∧ P r)

theorem result_measurable (P : Option (Receipt B m H) → Prop) :
    MeasurableSet {z | P (result db Q R V f z)} := by
  by_cases h : P none
  · have he : {z | P (result db Q R V f z)} =
        {z | ∃ out, result db Q R V f z = some out ∧ ¬ P (some out)}ᶜ := by
      ext z
      cases hr : result db Q R V f z <;> simp [hr, h]
    rw [he]
    exact (returned_measurable db Q R V f _).compl
  · have he : {z | P (result db Q R V f z)} =
        {z | ∃ out, result db Q R V f z = some out ∧ P (some out)} := by
      ext z
      cases hr : result db Q R V f z <;> simp [hr, h]
    rw [he]
    exact returned_measurable db Q R V f _

theorem incurred_measurable (g : Receipt B m H → ℕ) :
    Measurable (incurred db Q R V f g) := by
  intro S _
  exact result_measurable db Q R V f fun a =>
    (match a with | none => ⊤ | some r => (g r:ℝ≥0∞)) ∈ S

theorem failure_measurable : MeasurableSet (failure db Q R V) :=
  (returned_measurable db Q R V .paid (fun r => Accurate (scores (source db) Q) V r.answers)).compl

end KVReads.Li
