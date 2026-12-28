module

public import CalibrationInformation.Budget
public import CalibrationInformation.OrderedMasks

/-! Recover the tile labels even if the reader returns nonnested masks inside a tie.
The end of each run forces a unique mask. The preceding count gives the marginal
pair of the run. Applying this comparison in both directions proves identification. -/

@[expose] public section

namespace CalibrationInformation

open Finset

variable {Tile : Type*}

theorem empty_minimum (d : Table Tile) : CountMinimum d ∅ := by
  intro t ht
  have ht' : t = ∅ := card_eq_zero.mp (by simpa only [card_empty] using ht)
  simp [ht']

variable [Fintype Tile] [DecidableEq Tile] {d e : Table Tile} {read : Reader Tile}

private theorem change_le_at_run_end (hd : CountSeparated d) (he : CountSeparated e)
    (rd : Serves d read) (re : Serves e read) (i : Tile) : e.change i ≤ d.change i := by
  let s := through d.change i
  have hs : CountMinimum d s := fun t ht ↦
    add_le_add le_rfl (through_minimum d.change i t ht.symm)
  have hprev : CountMinimum d (s.erase i) := fun t ht ↦
    add_le_add le_rfl (erase_through_minimum d.change i t ht.symm)
  obtain ⟨w, _, hcard, hdw, hew, _⟩ := shared_threshold_witness hd he rd re hs
  have hws : w = s := through_unique d.change i w hcard (by simpa [Table.losses] using hdw.le)
  have hend : e.losses s = d.losses s := hws ▸ hew
  have hbefore : d.losses (s.erase i) ≤ e.losses (s.erase i) :=
    shared_threshold_le hd he rd re hprev rfl
  have hdiff (v : Table Tile) : v.losses s - v.losses (s.erase i) = v.change i := by
    have hi : i ∈ s := mem_through.mpr le_rfl
    rw [← v.losses_erase_add hi, add_sub_cancel_left]
  rw [← hdiff e, ← hdiff d, hend]
  exact sub_le_sub le_rfl hbefore

/-- Any one exact priced witness at every rational inclusive ceiling identifies the
entire labelled loss table. There is no shared tie-breaking rule in the hypotheses. -/
theorem pricedWitness_identifies (hd : CountSeparated d) (he : CountSeparated e)
    (rd : Serves d read) (re : Serves e read) : d = e := by
  apply Table.ext
  · have h₁ := shared_threshold_le hd he rd re (empty_minimum d) (t := ∅) rfl
    have h₂ := shared_threshold_le he hd re rd (empty_minimum e) (t := ∅) rfl
    simpa [Table.losses] using le_antisymm h₁ h₂
  · funext i
    exact le_antisymm (change_le_at_run_end he hd re rd i) (change_le_at_run_end hd he rd re i)

end CalibrationInformation
