module

public import KVReads.Li.Reader.Publication

/-!
# A fixed aligned slot for each published block

The rational source goes first, followed by the integer directory.
Both starting positions can be computed from the dimensions and the
block number. The directory has its own charged width header. No table
of pointers or lengths, or second copy of the keys, is needed.
-/

@[expose] public section

namespace KVReads.Li

open Halfspace.Wire (fixedBits wordBits margin)

variable {B m b : ℕ}

def publicationWidth (B m b : ℕ) := b + B.size + m.size

noncomputable section

/-- Use only complete 128-byte lines within the storage allowance. -/
def slotBits (m b : ℕ) := 1024 * (Index.storageLimit m b / 1024)

def slotBase (m b : ℕ) (j : Fin B) := j.val * slotBits m b

def directoryBase (m b : ℕ) (j : Fin B) :=
  slotBase m b j + m * fixedBits (Index.frame b m)

private theorem aligned_fits {n : ℕ} (aligned : 1024 ∣ n) (hn : n ≤ Index.storageLimit m b) :
    n ≤ slotBits m b := by
  obtain ⟨k,rfl⟩ := aligned
  apply Nat.mul_le_mul_left
  rw [Nat.le_div_iff_mul_le (by decide), Nat.mul_comm]
  exact hn

theorem slotBits_le (m b : ℕ) : slotBits m b ≤ Index.storageLimit m b := by
  rw [slotBits, Nat.mul_comm]
  exact Nat.div_mul_le_self ..

/- The fixed dimension constant includes the integer geometry packets. -/
set_option exponentiation.threshold 5012 in
set_option maxRecDepth 4096 in
private theorem storage_constant : Index.storageConstant ≤ 2^5012 := by decide

/- In the smallest nonempty block, using the storage bound itself as
a stride would place the next slot half a line off the boundary. -/
set_option exponentiation.threshold 5012 in
set_option maxRecDepth 4096 in
example : Index.storageLimit 1 0 = slotBits 1 0 + 512 := by decide

/-- Even a flat global bit offset to the end of the reserved store fits
a signed working word. Inside a selected slot the local bounds apply. -/
theorem publication_extent (B m b : ℕ) :
    B * Index.storageLimit m b < 2^(wordBits (publicationWidth B m b) - 2) := by
  have hw : b + m.size + 1 ≤ 2^(b+m.size+1) := Nat.lt_two_pow_self.le
  refine (Nat.mul_le_mul (Nat.lt_size_self B).le
    (Nat.mul_le_mul (Nat.mul_le_mul storage_constant (Nat.lt_size_self m).le) hw)).trans_lt ?_
  rw [← pow_add, ← pow_add, ← pow_add]
  exact Nat.pow_lt_pow_right (by decide) (by unfold publicationWidth wordBits margin; omega)

/-- A `Slot` names the original keys as an index parameter. Their values
can all be recovered by looking up the stored source records. -/
theorem slot_keys (db : Cache b B m) (j : Fin B) :
    (slot db j).keys = fun i => source db (j,i) := by
  funext i
  exact ((slot db j).index.original i).symm

structure Placement (db : Cache b B m) : Prop where
  aligned : 1024 ∣ slotBits m b
  bases : ∀ j : Fin B, 1024 ∣ slotBase m b j ∧ 1024 ∣ directoryBase m b j
  fits : ∀ j, (slot db j).index.storage ≤ slotBits m b
  ends : ∀ j, directoryBase m b j + (slot db j).index.directory.storage ≤
    (j.val+1) * slotBits m b
  disjoint : ∀ j k : Fin B, j < k → (j.val+1) * slotBits m b ≤ slotBase m b k
  allocated : storage db ≤ B * slotBits m b ∧ B * slotBits m b ≤ B * Index.storageLimit m b
  offsets : B * Index.storageLimit m b < 2^(wordBits (publicationWidth B m b) - 2)
  source : ∀ j, (slot db j).keys = fun i => Li.source db (j,i)

theorem Maintained.placement {K : Keys B m} (ok : Maintained b K) (x : Writer B m) :
    Placement (publish b K x) := by
  have ha : 1024 ∣ slotBits m b := dvd_mul_right ..
  have fits (j : Fin B) : (slot (publish b K x) j).index.storage ≤ slotBits m b := by
    rw [publish, slot_ofFn, storedSlot_eq]
    exact aligned_fits ((ok.blocks j).aligned (x j)) ((ok.blocks j).storage (x j))
  refine ⟨ha, ?_, fits, ?_, fun j k hj => Nat.mul_le_mul_right _ hj,
    ⟨?_, Nat.mul_le_mul_left _ (slotBits_le m b)⟩, publication_extent .., slot_keys _⟩
  · intro j
    have h : 1024 ∣ slotBase m b j := dvd_mul_of_dvd_right ha _
    exact ⟨h, Nat.dvd_add h (dvd_mul_of_dvd_right (Index.frame_layout b m).2.1 _)⟩
  · intro j
    rw [directoryBase, Nat.add_assoc, Nat.add_comm (m * _), Nat.succ_mul]
    exact Nat.add_le_add_left (fits j) _
  · simpa [storage] using Finset.sum_le_sum (s := Finset.univ) (fun j _ => fits j)

/-- The absolute address of a selected local offset, including the
sentinel one bit past the published block. -/
theorem Placement.address {db : Cache b B m} (ok : Placement db)
    (j : Fin B) (i : ℕ) (hi : i ≤ (slot db j).index.storage) :
    slotBase m b j + i ≤ B * slotBits m b ∧
      slotBase m b j + i < 2^(wordBits (publicationWidth B m b) - 2) := by
  have h : slotBase m b j + i ≤ B * slotBits m b := calc
    _ ≤ j.val * slotBits m b + slotBits m b := Nat.add_le_add_left (hi.trans (ok.fits j)) _
    _ = (j.val+1) * slotBits m b := (Nat.succ_mul ..).symm
    _ ≤ B * slotBits m b := Nat.mul_le_mul_right _ j.isLt
  exact ⟨h, (h.trans ok.allocated.2).trans_lt ok.offsets⟩

end
end KVReads.Li
