module

public import KVReads.Halfspace.Tree.Widths
import Mathlib.Tactic.Ring

/-!
# Aligned range charges

The model uses aligned, independently addressable fixed records and
geometry packets. Each transfer is charged before staging. A field can
span any number of 128-byte lines. Logical pointers are page and entry
indices. The geometry packets have their own internal offset accounting.

At width `w`, a fixed record reserves 512 signed slots of `2*(w+4096)`
bits each. A leaf stores a key and an aggregate. A branch stores a mask,
common values and references. A child entry stores a signed aggregate and
a reference. A directory slot holds lengths, offsets, width and a tag.
Each record uses at most two full vectors and 16 scalar slots. At 128
coordinates there is ample room. The signed totals use `w+262` magnitude
bits plus a possible endpoint bit. Dots use at most `2*w+9` as the
magnitude exponent. Counts, offsets and read counters fit as well.

The bit-work tariff reserves 256 elementary operations for each position
of a 129 by 129 array per record. This covers scalar addressing, a mask
or vector scan even with list indexing, a dot or subtraction, comparisons,
materialization, counter updates and signed additions. A signed operation
costs 128 times the cube of the slot width. The geometry algorithm and its
variable-length packets are charged on top of this allowance. This is an
explicit bit model, independent of implementation timing.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d m w B e : ℕ} {H L : Type} {K V : Fin n → Fin d → ℤ}
  {rows : Finset (Fin n)}

namespace Wire

def aligned (bits : ℕ) : ℕ := (bits + 1023) / 1024 * 1024

theorem aligned_spec (bits : ℕ) :
    bits ≤ aligned bits ∧ aligned bits < bits + 1024 ∧ 1024 ∣ aligned bits := by
  unfold aligned
  exact ⟨by omega, by omega, dvd_mul_left ..⟩

/-- Includes the dimension-only part of a global backing-store offset. -/
def margin : ℕ := 4096

def wordBits (w : ℕ) : ℕ := 2 * (w + margin)

def fixedBits (w : ℕ) : ℕ := 1024 * (w + margin)

theorem fixed_layout (hd : d ≤ 128) (w : ℕ) :
    (2*d+16) * wordBits w ≤ fixedBits w ∧ 1024 ∣ fixedBits w := by
  refine ⟨?_, dvd_mul_right ..⟩
  rw [wordBits, ← Nat.mul_assoc]
  exact Nat.mul_le_mul_right _ (by omega)

theorem magnitude_room (w : ℕ) :
    w + 262 + 2 ≤ wordBits w ∧ w + w + 9 + 3 ≤ wordBits w := by
  unfold wordBits margin
  omega

def fixedSteps : ℕ := 256 * 129^2

def fixedCost (w : ℕ) : ℕ :=
  fixedBits w + fixedSteps * 128 * (wordBits w)^3

def fixedConstant : ℕ := 1024 * margin + fixedSteps * 128 * (2*margin)^3

theorem fixedBits_le (hw : w ≤ B) : fixedBits w ≤ 1024 * margin * (B+1) := by
  unfold fixedBits margin
  omega

theorem fixedCost_le (hw : w ≤ B) : fixedCost w ≤ fixedConstant * (B+1)^3 := by
  unfold fixedCost fixedConstant
  rw [Nat.add_mul (1024 * margin) (fixedSteps * 128 * (2*margin)^3)]
  refine Nat.add_le_add ((fixedBits_le hw).trans
    (Nat.mul_le_mul_left _ (Nat.le_self_pow (by decide : 3 ≠ 0) _))) ?_
  rw [Nat.mul_assoc (fixedSteps * 128), ← Nat.mul_pow]
  apply Nat.mul_le_mul_left
  exact Nat.pow_le_pow_left (by unfold wordBits margin; omega) _

end Wire

/-! The following functions are mathematical charges on the very same
page structure and branch decisions as `read`. They do not execute a
second range call. -/

noncomputable section

namespace Tree

def charge (choose : Choose d H L) (fees : Fees d H L) (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) :
    Tree d H L → ℕ
  | .leaf _ _ => Wire.fixedCost w
  | .branch h tags _ child =>
    let route := choose h Q T
    Wire.fixedCost w + Wire.aligned (fees.headerBits h) + fees.header h Q T +
      ∑ c, (Wire.fixedCost w + Wire.aligned (fees.labelBits (lookup tags c)) +
        fees.label h (lookup tags c) +
        if route.act (lookup tags c) = .recurse then charge choose fees w Q T (child c) else 0)

def stored (fees : Fees d H L) (w : ℕ) : Tree d H L → ℕ
  | .leaf _ _ => Wire.fixedBits w
  | .branch h tags _ child =>
    Wire.fixedBits w + Wire.aligned (fees.headerBits h) +
      ∑ c, (Wire.fixedBits w + Wire.aligned (fees.labelBits (lookup tags c)) +
        stored fees w (child c))

end Tree

def Block.chargeAt (b : Block K V rows) (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) : ℕ :=
  b.inventory.root.charge b.choose b.fees (max w b.inventory.keyBits) Q T

def Block.storedAt (b : Block K V rows) (w : ℕ) : ℕ :=
  b.inventory.root.stored b.fees (max w b.inventory.keyBits)

namespace Forest

def chargeAt (w : ℕ) (Q : Fin d → ℤ) (T : ℤ) : {e m : ℕ} → Forest K V e m → ℕ
  | _, _, .empty => 0
  | _, _, .skip _ older => Wire.fixedCost w + chargeAt w Q T older
  | _, _, .slot _ older b => Wire.fixedCost w + b.chargeAt w Q T + chargeAt w Q T older

/-- Unstaged bit work and aligned transfer bits for this range call. -/
def charge (f : Forest K V e m) (Q : Fin d → ℤ) (T : ℤ) : ℕ :=
  f.chargeAt (max f.backingWidth (Wire.queryWidth m Q T)) Q T

def storedAt (w : ℕ) : {e m : ℕ} → Forest K V e m → ℕ
  | _, _, .empty => 0
  | _, _, .skip _ older => Wire.fixedBits w + storedAt w older
  | _, _, .slot _ older b => Wire.fixedBits w + b.storedAt w + storedAt w older

/-- Space including directory, every page and every child entry. -/
def space (f : Forest K V e m) : ℕ := f.storedAt f.backingWidth

end Forest

end

end KVReads.Halfspace
