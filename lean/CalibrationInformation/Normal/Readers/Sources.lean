module

public import CalibrationInformation.Normal.Readers.Recovery

/-! Take the product of independently realized tasks. For distinct inputs in
this finite family, either the tags differ or a single query has no common
valid answer. We need just a finite union of those queries. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

open NormalBankCount

theorem large_family (many : ∀ t, Many t) :
    ∃ (ι : Type) (_ : Fintype ι) (pick : ι → Input),
      singleTaskCount^2 ≤ Fintype.card ι ∧ Function.Injective (record ∘ pick) := by
  classical
  obtain ⟨a,ha,realA⟩ := many false
  obtain ⟨b,hb,realB⟩ := many true
  choose u hu he using fun i : a ↦ realA _ i.property
  choose v hv hf using fun i : b ↦ realB _ i.property
  let pick (p : a × b) : Input :=
    ⟨fun t ↦ if t then v p.2 else u p.1, by rintro (_|_); exact hu _; exact hv _⟩
  have eq (p : a × b) : snapshots (pick p) = (p.1.val,p.2.val) := Prod.ext (he _) (hf _)
  refine ⟨a × b,inferInstance,pick,?_,?_⟩
  · rw [pow_two,Fintype.card_prod,Fintype.card_coe,Fintype.card_coe]
    exact Nat.mul_le_mul ha hb
  · intro x y h
    simp only [Function.comp_apply,← assemble_snapshots,eq] at h
    have e := assemble_injective h
    exact Prod.ext (Subtype.ext (congrArg Prod.fst e)) (Subtype.ext (congrArg Prod.snd e))

namespace Service

variable {ι : Type} [Fintype ι]

private theorem no_common (s : Service) {d e : Table Tile}
    (hd : Value.CountRecovery d) (he : Value.CountRecovery e) (hne : d ≠ e)
    (same : s.tag d = s.tag e) :
    ∃ q, ∀ a, ¬(s.Allows d q a ∧ s.Allows e q a) := by
  by_contra! h
  choose read ok using h
  exact hne (s.unique_with_tag hd he same (read := read) (fun q ↦ (ok q).1) (fun q ↦ (ok q).2))

theorem finite_queries (s : Service) (h : Separated) (pick : ι → Input)
    (distinct : Function.Injective (record ∘ pick)) :
    ∃ qs : Finset s.Query, ∀ x y, x ≠ y → s.tag (record (pick x)) = s.tag (record (pick y)) →
      ∃ q ∈ qs, ∀ a, ¬(s.Allows (record (pick x)) q a ∧ s.Allows (record (pick y)) q a) := by
  classical
  let I := {p : ι × ι // p.1 ≠ p.2 ∧ s.tag (record (pick p.1)) = s.tag (record (pick p.2))}
  have separate (p : I) := s.no_common (recovers h (pick p.val.1)) (recovers h (pick p.val.2))
    (fun eq ↦ p.property.1 (distinct eq)) p.property.2
  choose query fail using separate
  refine ⟨univ.image query,fun x y ne eq ↦ ?_⟩
  let p : I := ⟨(x,y),ne,eq⟩
  exact ⟨query p,mem_image_of_mem _ (mem_univ p),fail p⟩

end Service

end CalibrationInformation.Normal
