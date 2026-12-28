module

public import CalibrationInformation.Normal.Readers.Services

/-! Finite books give a public index and decoder. Only the value reader can
use the sorted second book. The accompanying first vector follows the very
same permutation, including at ties. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

namespace Service

private theorem fixed_of_finite (s : Service) {k : ℕ} {α : Type} [Fintype α]
    (size : Fintype.card α ≤ 2^k) (put : Input → α) (read : α → s.Read)
    (ok : ∀ x, s.Correct (record x) (read (put x))) : s.Fixed k := by
  have : Nonempty α := ⟨put ⟨canonicalBatch,canonical_consistent⟩⟩
  have h : Fintype.card α ≤ Fintype.card (Fin (2^k)) := by simpa only [Fintype.card_fin]
  obtain ⟨e⟩ := Function.Embedding.nonempty_of_card_le h
  refine ⟨e ∘ put,read ∘ Function.invFun e,fun x ↦ ?_⟩
  simpa only [Function.comp_apply, Function.leftInverse_invFun e.injective (put x)] using ok x

private theorem fixed_of_pair (s : Service) {k : ℕ} (u v : Finset Snapshot)
    (size : u.card * v.card ≤ 2^k) (pair : Input → Pair)
    (first : ∀ x, (pair x).1 ∈ u) (second : ∀ x, (pair x).2 ∈ v)
    (transfer : ∀ x read, s.Correct (assemble (pair x)) read → s.Correct (record x) read) :
    s.Fixed k := by
  let put (x : Input) : u × v := (⟨_,first x⟩,⟨_,second x⟩)
  choose read ok using reader_exists s
  have h : Fintype.card (u × v) ≤ 2^k := by
    simpa only [Fintype.card_prod, Fintype.card_coe] using size
  exact fixed_of_finite s h put (fun p ↦ read (assemble (p.1.val,p.2.val)))
    fun x ↦ transfer x _ (ok _)

theorem labelled_fixed (s : Service) (b : Books) : s.Fixed 15928 := by
  refine fixed_of_pair s b.first b.second b.labelled snapshots ?_ ?_ ?_
  · exact fun x ↦ b.coversFirst (x.val false) (x.property false) (Equiv.refl _) (by simp)
  · exact fun x ↦ b.coversSecond (x.val true) (x.property true) (Equiv.refl _) (by simp)
  · intro x read h
    rwa [assemble_snapshots] at h

theorem value_fixed (b : Books) : value.Fixed 15559 := by
  let π (x : Input) := Tuple.sort (gain true (x.val true))
  let pair (x : Input) := (relabel (snapshots x).1 (π x), relabel (snapshots x).2 (π x))
  refine fixed_of_pair value b.first b.ordered b.value pair ?_ ?_ ?_
  · exact fun x ↦ b.coversFirst _ (x.property false) (π x) (by simp)
  · exact fun x ↦ b.coversSorted _ (x.property true) (π x) (fun _ ↦ Tuple.monotone_sort _)
  · intro x read h
    rw [← assemble_snapshots, value_correct]
    exact (relabel_serves (snapshots x) (π x)).serves (value_correct.mp h)

theorem fixed_upper (s : Service) (b : Books) : s.Fixed s.bits := by
  cases s with
  | losses => exact labelled_fixed losses b
  | priced => exact labelled_fixed priced b
  | value => exact value_fixed b

end Service

end CalibrationInformation.Normal
