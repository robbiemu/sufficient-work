module

public import KVReads.Halfspace.History
public import KVReads.Halfspace.Tree.RangeCost

/-!
# Directory storage and long addresses

The field at the front stores the current key bit length. Every occupied
or vacant slot is priced at a common width. Even an offset to the end of
the complete published store fits one of its scalar slots. This bound also
permits using narrower block-relative offsets in immutable older trees.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d B : ℕ} {K V : Fin n → Fin d → ℤ}

noncomputable section

def Directory.storage (db : Directory K V) : ℕ :=
  db.forest.space + Wire.fixedBits (max n.size db.bits)

def indexConstant := spaceConstant + 1024 * Wire.margin

theorem prefix_fits (hk : keyWidth K ≤ B) :
    n ≤ 2^(B+n.size) ∧ ∀ i j, (K i j).natAbs ≤ 2^(B+n.size) := by
  exact ⟨(Nat.lt_size_self n).le.trans (Nat.pow_le_pow_right (by decide) (by omega)),
    fun i j => (keyWidth_covers K i j).le.trans (Nat.pow_le_pow_right (by decide) (by omega))⟩

theorem space_le (db : Directory K V) (ok : db.forest.Published) (hn : 0 < n) (hd : d ≤ 128)
    (hk : keyWidth K ≤ B) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    db.storage ≤ n * indexConstant * (B + n.size + 1) := by
  obtain ⟨hw, hm⟩ := prefix_fits hk
  have hh : max n.size db.bits ≤ B+n.size := by rw [db.published]; omega
  have h := (Wire.fixedBits_le hh).trans (Nat.mul_le_mul_right _
    (Nat.le_mul_of_pos_left _ hn))
  refine (Nat.add_le_add (Forest.space_bound ok hd hw hm hv) h).trans_eq ?_
  rw [← Nat.add_mul, ← Nat.mul_add]
  rfl

/-- The bit-length header itself can grow without a bound at a fixed
prefix length. Account for it in the common width before placing the
directory, even if the particular query has small coordinates. -/
theorem Directory.header_le (db : Directory K V) :
    max n.size db.bits ≤ db.forest.backingWidth + 1 := by
  rw [db.published, Forest.backingWidth, Forest.key_bits, full_intervalRows]
  apply max_le
  · exact Nat.size_le.mpr (Nat.lt_log2_self.trans_le (Nat.pow_le_pow_right (by decide)
      (Nat.add_le_add_right (le_max_left ..) 1)))
  · refine Finset.sup_le fun i _ => Finset.sup_le fun j _ => Nat.size_le.mpr ?_
    have h : (K i j).natAbs.log2 ≤
        Finset.univ.sup (fun i => Geometry.keyHeight (K i)) :=
      Finset.le_sup_of_le (Finset.mem_univ i)
        (Finset.le_sup (f := fun j => (K i j).natAbs.log2) (Finset.mem_univ j))
    exact Nat.lt_log2_self.trans_le (Nat.pow_le_pow_right (by decide)
      (Nat.add_le_add_right (le_max_of_le_right h) 1))

/- Small fixed calculation on the manuscript's dimension-only storage
constant, including the 130! bound for rational vertices. -/
set_option exponentiation.threshold 5000 in
set_option maxRecDepth 4096 in
private theorem index_factor : indexConstant ≤ 2^5000 := by decide

private theorem extent {w t : ℕ} (hn : n ≤ 2^(w+1)) (ht : t ≤ 2*w+3) :
    n * indexConstant * t < 2^(Wire.wordBits w - 2) := by
  have h : t ≤ 2^(w+3) := by
    rw [pow_succ, mul_two]
    have h' : w+2 ≤ 2^(w+2) := Nat.lt_two_pow_self.le
    omega
  refine (Nat.mul_le_mul (Nat.mul_le_mul hn index_factor) h).trans_lt ?_
  rw [← pow_add, ← pow_add]
  exact Nat.pow_lt_pow_right (by decide) (by unfold Wire.wordBits Wire.margin; omega)

/-- A bit offset, including the one-past-end sentinel. Two bits remain
available for signs or tags. Child pointers and 128-byte line addresses
need no more space than this. -/
theorem Directory.address_lt (db : Directory K V) (ok : db.forest.Published)
    (hn : 0 < n) (hd : d ≤ 128) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    {i : ℕ} (hi : i ≤ db.storage) :
    i < 2^(Wire.wordBits db.forest.backingWidth - 2) := by
  obtain ⟨hs, hk⟩ := max_le_iff.mp db.header_le
  rw [db.published] at hk
  have bound := space_le db ok hn hd hk hv
  have hw : n ≤ 2^(db.forest.backingWidth + 1) :=
    (Nat.lt_size_self n).le.trans (Nat.pow_le_pow_right (by decide) hs)
  exact (hi.trans bound).trans_lt (extent hw (by omega))

end
end KVReads.Halfspace
