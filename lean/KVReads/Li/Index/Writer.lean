module

public import KVReads.Li.Index.Query

/-!
# Storage and expected work of a chronological block

Two passes may each read an incoming key. One stores the rational
source, the other writes the tagged integer key. Charge all four fixed
packets. The integer forest then pays for every append, carry and reread
of this integer array. Its tape is the only source of writer randomness.
The published storage below includes the retained rational source.
-/

@[expose] public section

namespace KVReads.Li.Index

open Halfspace.Wire (fixedBits fixedCost fixedConstant margin wordBits)
open scoped BigOperators KVReads.Halfspace.Sampling KVReads.Halfspace.Tree

variable {m b : ℕ} {K : Fin m → Fin 128 → ℚ}

noncomputable section

def Block.storage (db : Block b K) : ℕ :=
  db.directory.storage + m * fixedBits (frame b m)

def storageConstant : ℕ := (Halfspace.indexConstant + 1024 * margin) * 1600

def storageLimit (m b : ℕ) : ℕ := storageConstant * m * (b + m.size + 1)

def writerWork (b : ℕ) (K : Fin m → Fin 128 → ℚ) (s : Halfspace.Tree.Tapes m) : ℕ :=
  (Halfspace.construct (keys b K) (zeros m) le_rfl s).writerWork +
    m * (4 * fixedCost (frame b m))

def expectedWork (b : ℕ) (K : Fin m → Fin 128 → ℚ) : ℝ :=
  𝔼 s : Halfspace.Tree.Tapes m, (writerWork b K s : ℝ)

def writerConstant : ℝ :=
  ((Halfspace.buildConstant:ℝ) + (4*fixedConstant : ℕ)) * 1600^8

def writerLimit (m b : ℕ) : ℝ :=
  writerConstant * m * ((b + m.size + 1 : ℕ):ℝ)^8

theorem writerConstant_nonneg : 0 ≤ writerConstant := by
  unfold writerConstant
  positivity

theorem expectedWork_eq (b : ℕ) (K : Fin m → Fin 128 → ℚ) :
    expectedWork b K = Halfspace.expectedWork (keys b K) (zeros m) le_rfl +
      ((m * (4 * fixedCost (frame b m)) : ℕ):ℝ) := by
  unfold expectedWork writerWork Halfspace.expectedWork
  simp only [Nat.cast_add, Finset.expect_add_distrib, Finset.expect_const Finset.univ_nonempty]

private theorem expected_bound (ok : Halfspace.Maintained (keys b K) (zeros m)
    le_rfl (packedWidth b m)) : expectedWork b K ≤ writerLimit m b := by
  have h := Nat.mul_le_mul_left m (Nat.mul_le_mul_left 4
    (packet_work (e := 8) (by decide) b m))
  rw [← Nat.mul_assoc 4] at h
  have extra : ((m * (4 * fixedCost (frame b m)) : ℕ):ℝ) ≤
      m * (((4 * fixedConstant : ℕ):ℝ) * ((frame b m + 1 : ℕ):ℝ)^8) := by
    exact_mod_cast h
  rw [expectedWork_eq]
  refine (add_le_add ok.total extra).trans ?_
  unfold Halfspace.appendLimit frame
  rw [← mul_add, ← add_mul, ← mul_assoc]
  refine (mul_le_mul_of_nonneg_left (frame_power b m 8) (by positivity)).trans_eq ?_
  unfold writerLimit writerConstant
  ring

private theorem storage_bound (ok : Halfspace.Maintained (keys b K) (zeros m)
    le_rfl (packedWidth b m)) (s : Halfspace.Tree.Tapes m) :
    (block b K s).storage ≤ storageLimit m b := by
  have hs := Nat.mul_le_mul_left m (Halfspace.Wire.fixedBits_le (le_refl (frame b m)))
  rw [← Nat.mul_assoc] at hs
  calc
    _ ≤ m * Halfspace.indexConstant * (frame b m + 1) +
        m * (1024 * margin) * (frame b m + 1) := Nat.add_le_add (ok.storage s) hs
    _ = m * (Halfspace.indexConstant + 1024 * margin) * (frame b m + 1) := by
      rw [← Nat.add_mul, ← Nat.mul_add]
    _ ≤ m * (Halfspace.indexConstant + 1024 * margin) * (1600 * (b + m.size + 1)) :=
      Nat.mul_le_mul_left _ (frame_le b m)
    _ = _ := by unfold storageLimit storageConstant; ring

theorem Block.aligned (db : Block b K) : 1024 ∣ db.storage :=
  Nat.dvd_add (Halfspace.Transfer.directory db.directory (fun _ => 0) 0).1
    (dvd_mul_of_dvd_right (frame_layout b m).2.1 _)

/-- The source and the complete directory fit together, even allowing a
single flat bit offset into their concatenation. -/
theorem Block.offsets (db : Block b K) (hm : 0 < m) (hk : ∀ i, Fits b (K i))
    (i : ℕ) (hi : i ≤ db.storage) :
    i < 2^(wordBits (frame b m) - 1) := by
  obtain ⟨hm', hk'⟩ := Halfspace.prefix_fits (keys_width hk)
  have hw : db.directory.forest.backingWidth ≤ frame b m :=
    db.directory.forest.backingWidth_le hm' hk'
  have hd := db.directory.address_lt db.published hm le_rfl (zeros_bound m)
    (le_refl db.directory.storage)
  have hd' : db.directory.storage < 2^(wordBits (frame b m) - 2) :=
    hd.trans_le (Nat.pow_le_pow_right (by decide) (by unfold wordBits; omega))
  have h : wordBits (frame b m) - 1 = (wordBits (frame b m) - 2) + 1 := by
    unfold wordBits margin
    omega
  rw [h, pow_succ, mul_two]
  exact hi.trans_lt (Nat.add_lt_add hd' (source_extent b m))

/-- K's detailed writer theorem remains available via the integer field.
The rational layer adds a tape-independent local charge. -/
structure Maintained (b : ℕ) (K : Fin m → Fin 128 → ℚ) : Prop where
  integer : Halfspace.Maintained (keys b K) (zeros m) le_rfl (packedWidth b m)
  rounded : ∀ i j, (Index.rounded b (K i) j).natAbs ≤ 2^(514*b+10) + 1
  encoded : ∀ i j, (keys b K i j).natAbs < 2^packedWidth b m
  storage : ∀ s, (block b K s).storage ≤ storageLimit m b
  aligned : ∀ s, 1024 ∣ (block b K s).storage
  offsets : ∀ s, ∀ i ≤ (block b K s).storage, i < 2^(wordBits (frame b m) - 1)
  total : expectedWork b K ≤ writerLimit m b

theorem maintained (K : Fin m → Fin 128 → ℚ) (hm : 0 < m) (hk : ∀ i, Fits b (K i)) :
    Maintained b K := by
  have hw := Halfspace.maintained (keys b K) (zeros m) le_rfl hm (keys_width hk) (zeros_bound m)
  refine ⟨hw, fun i => rounded_bound (hk i), fun i j => ?_, storage_bound hw,
    fun s => (block b K s).aligned, fun s => (block b K s).offsets hm hk, expected_bound hw⟩
  rw [keys_eq]
  exact key_lt (hk i) i j

end
end KVReads.Li.Index
