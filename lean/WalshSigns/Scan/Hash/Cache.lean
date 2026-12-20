module

public import WalshSigns.Scan.Setup
public import WalshSigns.Scan.Padding
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.GCongr

/-! # Materializing a level of bin addresses

Compute each assignment once, when the descent enters a level. The
finite addresses of the slots and their inverses come from the shared
enumeration in Padding. Cycles of the rough walk reuse this table.
-/

@[expose] public section

namespace WalshSigns.Scan.Hash

open CappedEnergy (Slots)
open Padding (slotsEquiv height)
open Setup (q)

def cache {q i : ℕ} (h : Rough.Maps q (Slots i)) : Rough.Maps q (Slots i) :=
  let e := slotsEquiv i
  let rows := Vector.ofFn fun t => Vector.ofFn fun j => h t (e.symm j)
  fun t j => (rows[t.val])[(e j).val]

theorem cache_eq {q i : ℕ} (h : Rough.Maps q (Slots i)) : cache h = h := by
  funext t j
  simp [cache]

noncomputable section

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

def levels : Blocks.Maps (q m d) := fun i => cache (Setup.maps hm hd i)

theorem levels_eq : levels hm hd = Setup.maps hm hd := by
  funext i
  apply cache_eq

/-- Include initialization and loop control as well as all q·2^i entries. -/
def buildWork (q n : ℕ) :=
  ∑ i ∈ Finset.range n, (q+1) * (2^i+1) * (cost q i + 16)

theorem buildWork_le (q n : ℕ) :
    buildWork q n ≤ n * ((q+1) * (2^n+1) * (8 + n * (16*(q+1)) + 16)) := by
  unfold buildWork
  calc
    _ ≤ ∑ _i ∈ Finset.range n, (q+1) * (2^n+1) * (8 + n * (16*(q+1)) + 16) := by
      apply Finset.sum_le_sum
      intro i hi
      have hn := (Finset.mem_range.mp hi).le
      rw [cost_eq]
      gcongr
    _ = _ := by simp

end

end WalshSigns.Scan.Hash
