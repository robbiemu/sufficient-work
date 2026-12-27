module

public import CalibrationInformation.Normal.Service
public import CalibrationInformation.Normal.Bank
public import CalibrationInformation.Value
import Mathlib.Tactic.Positivity

/-! A pair of labelled snapshots contains exactly the information of a table.
Forgetting the labels requires the same permutation on both tasks. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

abbrev Input := {x : Raw // ∀ t, Consistent t (x t)}
abbrev Pair := Snapshot × Snapshot

def record (x : Input) : Table Tile := table x.val
def snapshots (x : Input) : Pair := (snapshot false (x.val false), snapshot true (x.val true))

/-- The snapshot stores the /7 loss and /8 minus /7 gains.
The empty mask reader uses /8 everywhere. -/
def base8 (d : Snapshot) : ℤ := d.1 + ∑ i, d.2 i

def assemble (d : Pair) : Table Tile :=
  Table.ofGainPrice (lossValue (base8 d.1)) (lossValue (base8 d.2))
    (fun i ↦ lossValue (d.1.2 i)) (fun i ↦ -lossValue (d.2.2 i))

theorem base8_snapshot (t : Bool) (x : Batch) :
    base8 (snapshot t x) = ∑ i, tileLoss false t x i := by
  simp only [base8, snapshot, gain, sum_sub_distrib, add_sub_cancel]

theorem assemble_snapshots (x : Input) : assemble (snapshots x) = record x := by
  simp only [assemble, snapshots, base8_snapshot]
  rfl

theorem lossValue_injective : Function.Injective lossValue := by
  intro a b h
  have h' : (a : ℚ) = b := (div_left_inj₀ (by positivity : (2:ℚ)^88 ≠ 0)).mp h
  exact_mod_cast h'

private theorem snapshot_eq {a b : Snapshot} (hb : base8 a = base8 b) (hg : a.2 = b.2) :
    a = b := by
  rw [base8,base8,hg] at hb
  exact Prod.ext (add_right_cancel hb) hg

theorem assemble_injective : Function.Injective assemble := by
  intro a b h
  have hb := congrArg (fun d ↦ ofLex d.base) h
  have hc (i : Tile) := congrArg (fun d ↦ ofLex (d.change i)) h
  simp only [assemble, Table.ofGainPrice, ofLex_toLex, Prod.mk.injEq, neg_inj] at hb hc
  exact Prod.ext
    (snapshot_eq (lossValue_injective hb.2) (funext fun i ↦ lossValue_injective (hc i).2))
    (snapshot_eq (lossValue_injective hb.1) (funext fun i ↦ lossValue_injective (hc i).1))

theorem base8_relabel (d : Snapshot) (π : Equiv.Perm Tile) : base8 (relabel d π) = base8 d := by
  simp only [relabel, base8, Function.comp_apply, Equiv.sum_comp π]

theorem relabel_serves (d : Pair) (π : Equiv.Perm Tile) :
    Value.Relabelled (assemble (relabel d.1 π, relabel d.2 π)) (assemble d) := by
  refine ⟨?_, π, fun _ ↦ rfl⟩
  simp only [assemble, Table.ofGainPrice, base8_relabel]

/-- This is a representation of precisely the declared BF16 input domain. -/
theorem represents_iff (y : Bool → RationalBatch) :
    (∀ t, RationalConsistent t (y t)) ↔ ∃ x : Input, ∀ t, represented (x.val t) = y t := by
  constructor
  · intro h
    choose x hc he using fun t ↦ (rational_consistent_iff t (y t)).mp (h t)
    exact ⟨⟨x,hc⟩,he⟩
  · rintro ⟨x,h⟩ t
    exact (rational_consistent_iff t (y t)).mpr ⟨x.val t,x.property t,h t⟩

theorem record_losses (x : Input) (s : Finset Tile) :
    (record x).losses s = toLex (frobeniusLoss (represented (x.val true)) s,
      frobeniusLoss (represented (x.val false)) s) := table_physical_losses _ x.property _

end CalibrationInformation.Normal
