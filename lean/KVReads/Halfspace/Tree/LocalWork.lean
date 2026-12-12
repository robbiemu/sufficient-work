module

public import KVReads.Halfspace.Tree.SampleWork
public import KVReads.Halfspace.Tree.GroupWork
import Mathlib.Tactic.Ring

/-!
# Pricing a complete writer node

Sixteen fixed passes cover interval formation, the live-width scan, choice
of representative, the constant-key test, the mask, endpoint extraction
and per-node setup. The slot tariff already includes a full coordinate
scan and list indexing in dimension at most 128. Three sorts pay for the
short prefix, the sampler's ordered ID table and the initial label pass.
Two additional walks per sample slot pay for gathering the winning IDs
and materializing the keys again for publication. The grouping charge
includes a separate price for each classification and label comparison.

The sampling meter is added only when reached. None of these analytical
charges is computed by querying the index or by running a second writer.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

variable {n d B N : ℕ} {K : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

theorem sampleSize_le_fanout : Sampling.sampleSize ≤ fanout := by
  have mono : ∀ k : ℕ, 27 ≤ k → Sampling.sampleSize ≤ 2^k :=
    fun _ hk => Nat.pow_le_pow_right (by decide : 0 < 2) hk
  exact mono 463000 (by decide)

private theorem pass_arithmetic {m visits sorts slots limit : ℕ}
    (groups : visits ≤ 18 * limit * (m * (B+1))) (ordered : sorts ≤ m * (B+1))
    (small : slots ≤ limit) :
    16*m + 3*sorts + 2*slots*m + visits ≤ 32 * (limit+1) * (m * (B+1)) := by
  have size := Nat.le_mul_of_pos_right m (Nat.succ_pos B)
  calc
    _ ≤ 16*(m*(B+1)) + 3*(m*(B+1)) + 2*limit*(m*(B+1)) + 18*limit*(m*(B+1)) :=
      Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.mul_le_mul_left _ size)
        (Nat.mul_le_mul_left _ ordered)) (Nat.mul_le_mul (Nat.mul_le_mul_left _ small) size))
        groups
    _ = (19 + 20*limit) * (m*(B+1)) := by ring
    _ ≤ _ := Nat.mul_le_mul_right _ (by omega)

private theorem base_arithmetic (limit m fixed geo B : ℕ) :
    32*(limit+1)*(m*(B+1)) * (fixed*(B+1)^3) +
      (m*(geo*(B+1)^3) + m*(geo*(B+1)^3)) + m*(geo*(B+1)^3) +
      (limit+1)*m*(geo*(B+1)^3) ≤
      64*(limit+1)*(fixed+geo+1)*(B+1)^4*m := by
  calc
    _ = 32*(limit+1)*fixed*(B+1)^4*m + (limit+4)*geo*(B+1)^3*m := by ring
    _ ≤ 32*(limit+1)*fixed*(B+1)^4*m + 32*(limit+1)*geo*(B+1)^4*m :=
      Nat.add_le_add le_rfl (Nat.mul_le_mul_right _ (Nat.mul_le_mul
        (Nat.mul_le_mul_right _ (by omega)) (Nat.pow_le_pow_right (Nat.succ_pos _) (by decide))))
    _ = 32*(limit+1)*(fixed+geo)*(B+1)^4*m := by ring
    _ ≤ _ := Nat.mul_le_mul_right _ (Nat.mul_le_mul_right _
      (Nat.mul_le_mul (Nat.mul_le_mul_right _ (by decide)) (Nat.le_succ _)))

def terminalWork (B m : ℕ) : ℕ := 16*m * Wire.fixedCost B

theorem terminalWork_le (B m : ℕ) : terminalWork B m ≤ rates.base B * m := by
  have passes : 16*m ≤ 32*(fanout+1)*(m*(B+1)) :=
    Nat.mul_le_mul (by omega) (Nat.le_mul_of_pos_right _ (Nat.succ_pos _))
  apply le_trans _ (base_arithmetic fanout m Wire.fixedConstant Geometry.costConstant B)
  exact (Nat.mul_le_mul passes (Wire.fixedCost_le le_rfl)).trans
    (((Nat.le_add_right ..).trans (Nat.le_add_right ..)).trans (Nat.le_add_right ..))

namespace Advice

def passes (a : Advice K rows) : ℕ :=
  16*rows.card + 3*Grouping.sortVisits rows.card + 2*Sampling.sampleSize*rows.card +
    Grouping.groupVisits rows a.sign a.entries.length

theorem passes_le (a : Advice K rows) (live : Live K N B rows) (large : 2 ≤ rows.card) :
    a.passes ≤ 32 * (fanout+1) * (rows.card * (B+1)) := by
  have size := live.size.trans live.endpoint
  apply pass_arithmetic _ (Grouping.sortVisits_le size) sampleSize_le_fanout
  rw [a.grouped]
  exact Grouping.groupVisits_le size large a.bounded

/-- Price the actual two test inputs, the accepted header and the
signatures of the actual projected keys. -/
def baseWork (a : Advice K rows) (hm : 0 < rows.card) (B : ℕ) : ℕ :=
  a.passes * Wire.fixedCost B + shortWork a.projected rows hm +
    Geometry.writerPrice a.projected rows a.header.sample +
    Grouping.signatureSteps rows a.sign * a.signRate

theorem baseWork_le (a : Advice K rows) (live : Live K N B rows)
    (hm : 0 < rows.card) (large : 2 ≤ rows.card) (hd : d ≤ 128) :
    a.baseWork hm B ≤ rates.base B * rows.card := by
  apply le_trans _ (base_arithmetic fanout rows.card Wire.fixedConstant Geometry.costConstant B)
  exact Nat.add_le_add (Nat.add_le_add (Nat.add_le_add
    (Nat.mul_le_mul (a.passes_le live large) (Wire.fixedCost_le le_rfl))
    (shortWork_le (live.project a.mask) hm (a.valid.width_le.trans hd)))
    (a.publication live hm hd))
    (Nat.mul_le_mul (Grouping.signatureSteps_le a.bounded) (a.signRate_le live hd))

end Advice

def supplyAt (K : Fin n → Fin d → ℤ) (hd : d ≤ 128) (N B : ℕ) :
    Supply K (LevelTape n) :=
  pageSupply K hd (Sampling.samplerRate N + rates.geometric B)

/-- A branch's nonrecursive charge. Use its own projected keys, row
indices, actual shape and tape. -/
def branchWork (K : Fin n → Fin d → ℤ) (hd : d ≤ 128) (N B : ℕ) (t : LevelTape n)
    (rows : Finset (Fin n)) (hm : 0 < rows.card) : ℕ :=
  let a := supplyAt K hd N B t rows hm
  a.baseWork hm B + sampleWork a.projected rows hm N (localTape t rows hm)

theorem branchWork_le (live : Live K N B rows) (hd : d ≤ 128) (t : LevelTape n)
    (hm : 0 < rows.card) (large : 2 ≤ rows.card) :
    branchWork K hd N B t rows hm ≤
      rates.base B * rows.card + (supplyAt K hd N B t rows hm).price := by
  let a := supplyAt K hd N B t rows hm
  exact Nat.add_le_add (a.baseWork_le live hm large hd)
    (sampleWork_le (live.project a.mask) hm (a.valid.width_le.trans hd) (localTape t rows hm))

end KVReads.Halfspace.Tree
