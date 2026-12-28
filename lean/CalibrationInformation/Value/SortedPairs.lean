module

public import CalibrationInformation.Value.Thresholds
public import CalibrationInformation.ExactReader
public import Mathlib.Data.Fin.Tuple.Sort
public import Mathlib.Order.Interval.Finset.Fin

/-! Sort by price and then by decreasing gain. Each prefix is a lexicographic
minimum of its size, including prefixes within a tie. Subtracting the preceding
prefix recovers the paired change. A simultaneous relabeling preserves all values. -/

@[expose] public section

namespace CalibrationInformation.Value

open Finset

variable {n : ℕ} {d e : Table (Fin n)} {read : Reader}

private theorem sorted_cut_minimum (d : Table (Fin n)) (cut : Finset (Fin n)) (i : Fin n)
    (inside : ∀ j ∈ cut, j ≤ i) (outside : ∀ j ∉ cut, i ≤ j) :
    CountMinimum d (cut.map (Tuple.sort d.change).toEmbedding) := by
  let p := Tuple.sort d.change
  have sorted : Monotone (d.change ∘ p) := Tuple.monotone_sort _
  intro t ht
  apply add_le_add le_rfl
  apply sum_le_of_threshold d.change _ t (d.change (p i)) ht.symm
  · intro j hj
    obtain ⟨k, hk, rfl⟩ := mem_map.mp hj
    exact sorted (inside k hk)
  · intro j hj
    obtain ⟨k, rfl⟩ := p.surjective j
    exact sorted (outside k fun hk ↦ hj (mem_map.mpr ⟨k, hk, rfl⟩))

private theorem sorted_before (d : Table (Fin n)) (i : Fin n) :
    CountMinimum d ((Iio i).map (Tuple.sort d.change).toEmbedding) :=
  sorted_cut_minimum d _ i (fun _ hj ↦ (mem_Iio.mp hj).le)
    (fun _ hj ↦ le_of_not_gt (mt mem_Iio.mpr hj))

private theorem sorted_through (d : Table (Fin n)) (i : Fin n) :
    CountMinimum d ((Iic i).map (Tuple.sort d.change).toEmbedding) :=
  sorted_cut_minimum d _ i (fun _ hj ↦ mem_Iic.mp hj)
    (fun _ hj ↦ le_of_not_ge (mt mem_Iic.mpr hj))

private theorem prefix_step (d : Table (Fin n)) (i : Fin n) :
    d.losses ((Iio i).map (Tuple.sort d.change).toEmbedding) + d.change (Tuple.sort d.change i) =
      d.losses ((Iic i).map (Tuple.sort d.change).toEmbedding) := by
  rw [← insert_Iio, map_insert, Table.losses, Table.losses, sum_insert (by simp)]
  ac_rfl

/-- Shared optimal values determine both baselines and the whole sorted vector of
paired changes. No assumption on a reader's tie choices is needed. -/
theorem identifies_sorted_pairs (hd : CountRecovery d) (he : CountRecovery e)
    (rd : Serves d read) (re : Serves e read) :
    d.base = e.base ∧ ∀ i, d.change (Tuple.sort d.change i) = e.change (Tuple.sort e.change i) := by
  constructor
  · simpa only [Table.losses, sum_empty, add_zero] using
      common_count_minimum hd he rd re (empty_minimum d) (empty_minimum e) rfl
  · intro i
    have before := common_count_minimum hd he rd re (sorted_before d i) (sorted_before e i) (by simp)
    have through := common_count_minimum hd he rd re (sorted_through d i) (sorted_through e i) (by simp)
    have step := (prefix_step d i).trans (through.trans (prefix_step e i).symm)
    rw [before] at step
    exact add_left_cancel step

def Relabelled (d e : Table (Fin n)) : Prop :=
  d.base = e.base ∧ ∃ p : Equiv.Perm (Fin n), ∀ i, d.change i = e.change (p i)

theorem identifies_up_to_relabeling (hd : CountRecovery d) (he : CountRecovery e)
    (rd : Serves d read) (re : Serves e read) : Relabelled d e := by
  obtain ⟨base, changes⟩ := identifies_sorted_pairs hd he rd re
  refine ⟨base, (Tuple.sort d.change).symm.trans (Tuple.sort e.change), ?_⟩
  intro i
  simpa only [Equiv.trans_apply, Equiv.apply_symm_apply] using changes ((Tuple.sort d.change).symm i)

theorem Relabelled.serves (rel : Relabelled d e) (rd : Serves d read) : Serves e read := by
  obtain ⟨base, p, changes⟩ := rel
  let perm : Finset (Fin n) ≃ Finset (Fin n) := p.finsetCongr
  have losses (s : Finset (Fin n)) : d.losses s = e.losses (perm s) := by
    change d.base + _ = e.base + ∑ i ∈ s.map p.toEmbedding, e.change i
    simp only [base, sum_map, Equiv.coe_toEmbedding, changes]
  have second (s) : d.second s = e.second (perm s) := congrArg (fun v : LossPair ↦ (ofLex v).1) (losses s)
  have first (s) : d.first s = e.first (perm s) := congrArg (fun v : LossPair ↦ (ofLex v).2) (losses s)
  intro b
  cases h : read b with
  | none =>
    have noMask : ∀ s, b < d.second s := by simpa only [h] using rd b
    intro t
    obtain ⟨s, rfl⟩ := perm.surjective t
    exact (noMask s).trans_eq (second s)
  | some q =>
    obtain ⟨s, hs⟩ := rd.witness h
    refine ⟨perm s, (second s) ▸ hs.feasible, (first s) ▸ hs.exactPrice, ?_⟩
    intro t ht
    obtain ⟨u, rfl⟩ := perm.surjective t
    exact (hs.best u ((second u).le.trans ht)).trans (first u).le

theorem exists_value_reader (d : Table (Fin n)) : ∃ read, Serves d read := by
  obtain ⟨priced, hp⟩ := exists_priced_reader d
  refine ⟨fun b ↦ (priced b).map Prod.snd, ?_⟩
  intro b
  cases h : priced b with
  | none => simpa only [h, Option.map_none, Admissible] using hp b
  | some pair =>
    obtain ⟨s, q⟩ := pair
    simpa only [h, Option.map_some] using (show ∃ w, Optimal d b w q from ⟨s, hp.reply h⟩)

theorem replies_overlap_iff (hd : CountRecovery d) (he : CountRecovery e) :
    (∃ read, Serves d read ∧ Serves e read) ↔ Relabelled d e := by
  constructor
  · rintro ⟨read, rd, re⟩
    exact identifies_up_to_relabeling hd he rd re
  · intro rel
    obtain ⟨read, rd⟩ := exists_value_reader d
    exact ⟨read, rd, rel.serves rd⟩

end CalibrationInformation.Value
