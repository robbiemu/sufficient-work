module

public import KVReads.Li.Grid.Boxes

/-! # Freezing the paid plan

The published maxima, upper bounds and thresholds are fixed before the
first bit is requested. Both policies use the same cap and box code.
The supplied policy can repeat a query at any finite list of levels. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (precision lookup lookup_ofFn lookup_ofFn_eq)

inductive Policy (H : ℕ) where
  | supplied (t : Fin H → ℚ)
  | paid

variable {B m H : ℕ}

def Policy.Valid : Policy H → Prop
  | .supplied t => ∀ h, 0 < t h
  | .paid => True

def Policy.bits : Policy H → ℕ
  | .supplied t => univ.sup fun h => max (t h).num.natAbs.size (t h).den.size
  | .paid => 0

/-- The grid is a materialized array, so selecting a threshold never
repeats the sum over the blocks. -/
def levelArray (m : ℕ) (v : Summary B H) : Policy H → Vector Level H
  | .supplied t => Vector.ofFn fun h => Level.encode (precision (B*m)) (t h)
  | .paid => Vector.ofFn (paidLevel v)

/-- An extensional view for the specification. The program stores levelArray. -/
def freeze (m : ℕ) (v : Summary B H) (f : Policy H) : Grid H :=
  lookup (levelArray m v f)

@[simp] theorem freeze_paid (m : ℕ) (v : Summary B H) :
    freeze m v .paid = paidLevel v := by rw [freeze, levelArray, lookup_ofFn_eq]

@[simp] theorem freeze_supplied (m : ℕ) (v : Summary B H) (t : Fin H → ℚ) (h : Fin H) :
    freeze m v (.supplied t) h = Level.encode (precision (B*m)) (t h) := by
  rw [freeze, levelArray, lookup_ofFn]

theorem supplied_value (v : Summary B H) (m : ℕ) {t : Fin H → ℚ} (ht : ∀ h, 0 < t h)
    (h : Fin H) :
    (freeze m v (.supplied t) h).threshold (precision (B*m)) = t h := by
  rw [freeze_supplied]
  exact (Level.encode_spec (ht h) _).2

theorem freeze_valid [NeZero B] [NeZero m] {v : Summary B H} {s : Scores B m H}
    (hv : Sound s v) {f : Policy H} (hf : f.Valid) : Grid.Valid (freeze m v f) := by
  intro h
  cases f with
  | paid => rw [freeze_paid]; exact hv.paid_valid h
  | supplied t => rw [freeze_supplied]; exact (Level.encode_spec (hf h) _).1

/-- One explicit scale controls addresses, grid operands and the input widths. -/
def operandBits (B m H b e : ℕ) := b + (B*m).size + B.size + m.size + H + e + 1024

def tariffBits (B m H b e : ℕ) := 4096 * operandBits B m H b e

/-- The extra power pays the polynomial weight evaluator and the fixed
number of arithmetic operations on a row. -/
def degree : ℕ := 10

theorem precision_le (B m H b e : ℕ) : precision (B*m) ≤ tariffBits B m H b e := by
  unfold precision tariffBits operandBits
  omega

private theorem supplied_size (t : Fin H → ℚ) (h : Fin H) :
    (t h).num.natAbs.size ≤ (Policy.supplied t).bits ∧ (t h).den.size ≤ (Policy.supplied t).bits :=
  max_le_iff.mp (le_sup (f := fun h => max (t h).num.natAbs.size (t h).den.size) (mem_univ h))

theorem grid_bounds [NeZero B] [NeZero m] {v : Summary B H} {s : Scores B m H}
    (hv : Sound s v) (f : Policy H) (b : ℕ) (h : Fin H) :
    let l := freeze m v f h
    let w := operandBits B m H b f.bits
    l.s ≤ 2^w ∧ l.k ≤ 2^w := by
  cases f with
  | supplied t =>
    obtain ⟨hn,hd⟩ := supplied_size t h
    simp only [freeze_supplied, Level.encode]
    constructor
    · refine (Nat.mul_le_mul_right _ (Nat.size_le.mp hn).le).trans ?_
      rw [← pow_add]
      exact Nat.pow_le_pow_right (by decide) (by unfold operandBits precision; omega)
    · exact (Nat.size_le.mp hd).le.trans
        (Nat.pow_le_pow_right (by decide) (by unfold operandBits; omega))
  | paid =>
    simp only [freeze_paid, paidLevel, sampleBudget]
    constructor
    · apply le_trans (v.total_le _ hv.bounded h)
      have hT : 2^precision (B*m) + 2 ≤ 2^(precision (B*m) + 2) := by
        rw [pow_add]
        have : 0 < 2^precision (B*m) := by positivity
        omega
      refine (Nat.mul_le_mul (Nat.lt_size_self B).le hT).trans ?_
      rw [← pow_add]
      exact Nat.pow_le_pow_right (by decide) (by unfold operandBits precision; omega)
    · refine (Nat.mul_le_mul_right _ Nat.lt_two_pow_self.le).trans ?_
      rw [← pow_add]
      exact Nat.pow_le_pow_right (by decide) (by unfold operandBits; omega)

end KVReads.Li
