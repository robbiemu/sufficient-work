module

public import CalibrationInformation.Normal.Readers.Services
import Mathlib.Tactic.Positivity

/-! The public bounds imply count recovery on the whole bank. To recover
labels from a value answer, retain the sorting permutation as a tag in the
counting argument. A priced witness or all-loss answer needs no tag. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

private theorem public_bounds (h : Separated) (x : Input) (t : Bool) :
    Value.PublicBounds (fun i ↦ lossValue (if t then -gain t (x.val t) i else gain t (x.val t) i)) := by
  obtain ⟨lo,hlo,hb⟩ := h t _ (x.property t)
  have hpos : (0 : ℚ) < 2^88 := by positivity
  refine ⟨lossValue lo, (le_div_iff₀ hpos).mpr ?_, ?_⟩
  · exact_mod_cast hlo
  intro i
  obtain ⟨ha,hc⟩ := hb i
  refine ⟨div_le_div_of_nonneg_right (Int.cast_le.mpr ha) hpos.le, ?_⟩
  unfold lossValue
  rw [div_le_iff₀ hpos, add_mul, div_mul_cancel₀ _ hpos.ne']
  exact_mod_cast hc

theorem recovers (h : Separated) (x : Input) : Value.CountRecovery (record x) := by
  apply Value.countRecovery_of_publicBounds (by decide : 0 < 76) le_rfl
  · exact public_bounds h x false
  · simpa only [ite_true, lossValue, Int.cast_neg, neg_div] using public_bounds h x true

namespace Service

abbrev Tag : Service → Type
  | .losses | .priced => Unit
  | .value => Equiv.Perm Tile

instance tags (s : Service) : Fintype s.Tag := by
  cases s <;> simp only [Tag] <;> infer_instance

def tag : (s : Service) → Table Tile → s.Tag
  | .losses, _ | .priced, _ => ()
  | .value, d => Tuple.sort d.change

private theorem losses_unique {d e : Table Tile} {read : losses.Read}
    (hd : losses.Correct d read) (he : losses.Correct e read) : d = e := by
  have eq (s : Finset Tile) : d.losses s = e.losses s :=
    Eq.trans (hd s) (Eq.symm (he s))
  have hb : d.base = e.base := by simpa only [Table.losses,sum_empty,add_zero] using eq ∅
  refine Table.ext hb (funext fun i ↦ ?_)
  simpa only [Table.losses,sum_singleton,hb,add_right_inj] using eq {i}

theorem unique_with_tag (s : Service) {d e : Table Tile}
    (hd : Value.CountRecovery d) (he : Value.CountRecovery e)
    (same : s.tag d = s.tag e) {read : s.Read} (rd : s.Correct d read) (re : s.Correct e read) :
    d = e := by
  cases s with
  | losses => exact losses_unique rd re
  | priced => exact pricedWitness_identifies hd.separated he.separated rd re
  | value =>
    obtain ⟨base,changes⟩ := Value.identifies_sorted_pairs hd he
      (value_correct.mp rd) (value_correct.mp re)
    refine Table.ext base (funext fun i ↦ ?_)
    obtain ⟨j,rfl⟩ := (Tuple.sort d.change).surjective i
    change Tuple.sort d.change = Tuple.sort e.change at same
    simpa only [← same] using changes j

end Service

end CalibrationInformation.Normal
