module

public import CalibrationInformation.Normal.Bank.Data
public import CalibrationInformation.NormalBankCount

/-! Interfaces between the physical bank, the two finite counts and the readers.
All integers are in units of 2⁻⁸⁸. In these units only the all /7 baseline is
needed alongside the vector of /8 minus /7 changes. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

abbrev Snapshot := ℤ × (Tile → ℤ)

def snapshot (t : Bool) (x : Batch) : Snapshot := (∑ i, tileLoss true t x i, gain t x)

def relabel (d : Snapshot) (π : Equiv.Perm Tile) : Snapshot := (d.1, d.2 ∘ π)

/-- The public cells bound the signed gain within each source, before sorting. -/
def Separated : Prop :=
  ∀ (t : Bool) (x : Batch), Consistent t x →
    ∃ lo : ℤ, 80192465 * 2^88 ≤ lo ∧
      ∀ i, lo ≤ (if t then -gain t x i else gain t x i) ∧
        (if t then -gain t x i else gain t x i) ≤ lo + 1277318 * 2^88

/-- One task's actual source cells supply this many distinct labelled snapshots. -/
def Many (t : Bool) : Prop :=
  ∃ s : Finset Snapshot, NormalBankCount.singleTaskCount ≤ s.card ∧
    ∀ d ∈ s, ∃ x : Batch, Consistent t x ∧ snapshot t x = d

/-- The second book for the value reader need only cover sorted gain vectors.
The same tile permutation is used on the first task, so every relabeling must
fit its labelled book. -/
def Covers (t sorted : Bool) (book : Finset Snapshot) : Prop :=
  ∀ x : Batch, Consistent t x → ∀ π : Equiv.Perm Tile,
    (sorted = true → Monotone (gain t x ∘ π)) → relabel (snapshot t x) π ∈ book

structure Books where
  first : Finset Snapshot
  second : Finset Snapshot
  ordered : Finset Snapshot
  coversFirst : Covers false false first
  coversSecond : Covers true false second
  coversSorted : Covers true true ordered
  labelled : first.card * second.card ≤ 2^15928
  value : first.card * ordered.card ≤ 2^15559

end CalibrationInformation.Normal
