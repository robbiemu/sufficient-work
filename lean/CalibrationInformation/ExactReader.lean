module

public import CalibrationInformation.Recovery
public import Mathlib.Data.Fintype.Powerset
public import Mathlib.Data.List.MinMax

/-! A table can answer every budget by checking all masks. An arbitrary complete
enumeration suffices. The order decides ties in this particular implementation. -/

@[expose] public section

namespace CalibrationInformation

variable {Tile : Type*}

def scan (d : Table Tile) (masks : List (Finset Tile)) (budget : ℚ) : Option (Finset Tile × ℚ) :=
  let feasible := masks.filter fun t ↦ decide (d.second t ≤ budget)
  (feasible.argmin d.first).map fun w ↦ (w, d.first w)

theorem scan_serves (d : Table Tile) (masks : List (Finset Tile)) (all : ∀ t, t ∈ masks) :
    Serves d (scan d masks) := by
  intro budget
  let feasible := masks.filter fun t ↦ decide (d.second t ≤ budget)
  have mem (t : Finset Tile) : t ∈ feasible ↔ d.second t ≤ budget := by simp [feasible, all t]
  unfold scan
  change match (feasible.argmin d.first).map (fun w ↦ (w, d.first w)) with
    | none => _
    | some (w, f) => _
  cases h : feasible.argmin d.first with
  | none =>
    intro t
    apply lt_of_not_ge
    intro ht
    have hmem := (mem t).mpr ht
    rw [List.argmin_eq_none.mp h] at hmem
    exact List.not_mem_nil hmem
  | some w =>
    exact ⟨(mem w).mp (List.argmin_mem h), rfl,
      fun t ht ↦ List.le_of_mem_argmin ((mem t).mpr ht) h⟩

theorem exists_priced_reader [Fintype Tile] [DecidableEq Tile] (d : Table Tile) :
    ∃ read, Serves d read :=
  ⟨_, scan_serves d (Finset.univ : Finset (Finset Tile)).toList (by simp)⟩

theorem priced_replies_overlap_iff [Fintype Tile] [DecidableEq Tile] {d e : Table Tile}
    (hd : CountSeparated d) (he : CountSeparated e) :
    (∃ read, Serves d read ∧ Serves e read) ↔ d = e := by
  constructor
  · rintro ⟨read, rd, re⟩
    exact pricedWitness_identifies hd he rd re
  · rintro rfl
    obtain ⟨read, hr⟩ := exists_priced_reader d
    exact ⟨read, hr, hr⟩

end CalibrationInformation
