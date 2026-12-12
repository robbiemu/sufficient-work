module

public import KVReads.Halfspace.Tree.RangeCost
public import KVReads.Halfspace.Tree.AppendCost

/-!
# From the structural receipt to a bit charge

The geometric plan records its own price. The remaining writer work
uses the exact counts of static pages, child entries, source rereads
and carry steps, plus one native append per original row. We charge a
directory read and write per build, even for an immediate carry. These
structural counters use the maximum width of the prefix just constructed,
which also covers all its earlier, narrower records. No later row is used.
-/

@[expose] public section

namespace KVReads.Halfspace

open Finset

variable {n d e m B : ℕ} {K V : Fin n → Fin d → ℤ}

/-- A writer record allows the fixed work and an aligned geometric
packet. The factor two permits rounding a magnitude log up by one. -/
def writerRecord : ℕ := Wire.fixedConstant + 2 * packetConstant

namespace Forest

/-- Accounting width, computed from live directory metadata. -/
def Built.width (history : Built K V e m) : ℕ :=
  history.state.backingWidth

theorem Built.width_le (history : Built K V e m) (hm : m ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) : history.width ≤ B := by
  exact history.state.backingWidth_le hm hk

theorem Built.width_covers (history : Built K V e m) :
    m ≤ 2^(history.width + 1) ∧
    ∀ i ∈ intervalRows n 0 m, ∀ j, (K i j).natAbs ≤ 2^(history.width + 1) := by
  constructor
  · exact Wire.size_of_width (le_max_left ..)
  · intro i hi j
    apply Geometry.key_of_height _ j
    rw [width, backingWidth, key_bits]
    exact (le_sup (f := fun i => Geometry.keyHeight (K i)) hi).trans (le_max_right ..)

def Charges.units (c : Charges) (m : ℕ) : ℕ :=
  c.sourceReads + c.pages + c.entries + 2*c.builds + m

theorem Charges.units_le {c : Charges} (hm : m ≤ 2^B)
    (rowCost : c.rows ≤ (Nat.clog 2 m + 1) * m) (ok : c.Within m) :
    c.units m ≤ 9 * (B+1)^2 * m := by
  have depth : Nat.clog 2 m ≤ B := Nat.clog_le_of_le_pow hm
  have reads := ok.reads.trans (Nat.mul_le_mul_right _ (Nat.add_le_add_right depth 2))
  have pages := ok.pages
  have entries := ok.entries
  have directory := ok.directory
  calc
    _ ≤ (B+8)*c.rows + m := by
      unfold units
      rw [Nat.add_mul B 8]
      rw [Nat.add_mul B 2] at reads
      omega
    _ ≤ 8*(B+1)*((B+1)*m) + (B+1)^2*m := by
      exact Nat.add_le_add (Nat.mul_le_mul (by omega)
        (rowCost.trans (Nat.mul_le_mul_right _ (Nat.add_le_add_right depth 1))))
        (Nat.le_mul_of_pos_left _ (Nat.pow_pos (Nat.succ_pos _)))
    _ = _ := by ring

noncomputable section

/-- Structural bit work and aligned transfers, including the source. -/
def Built.structural (history : Built K V e m) : ℕ :=
  history.paid.units m * (writerRecord * (history.width + 1)^3)

/-- The billed plan and all structural work through the prefix. -/
def Built.writerWork (history : Built K V e m) : ℕ :=
  history.paid.preparation + history.structural

end

private theorem structural_arithmetic {units rate width : ℕ}
    (hu : units ≤ 9 * (B+1)^2 * m) (hw : width ≤ B) :
    units * (rate * (width+1)^3) ≤ m * (9*rate) * (B+1)^8 := by
  calc
    _ ≤ 9 * (B+1)^2 * m * (rate * (B+1)^3) :=
      Nat.mul_le_mul hu (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left
        (Nat.add_le_add_right hw 1) _))
    _ = m * (9*rate) * (B+1)^5 := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (Nat.succ_pos _) (by decide))

theorem structural_bound (build : Builder K V) (room : m ≤ n) (hm : m ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) :
    (grow build m room).structural ≤ m * (9*writerRecord) * (B+1)^8 := by
  obtain ⟨rows, ok⟩ := construction build m room
  exact structural_arithmetic (Charges.units_le hm rows ok)
    ((grow build m room).width_le hm hk)

end Forest

end KVReads.Halfspace
