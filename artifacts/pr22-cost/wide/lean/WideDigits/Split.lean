module

public import WideDigits.Reduction

/-! The executable activation guard, with one cut for every coordinate of a row. -/

@[expose] public section

namespace WideDigits

inductive Digit where
  | high | low
  deriving DecidableEq, Repr

def radix (shift : Nat) : Int := (2^shift : Nat)

def Digit.read (d : Digit) (shift : Nat) (z : Int) : Int :=
  match d with
  | .high => z.tdiv (radix shift)
  | .low  => z.tmod (radix shift)

theorem split_eq (shift : Nat) (z : Int) :
    Digit.high.read shift z * radix shift + Digit.low.read shift z = z :=
  Int.tdiv_mul_add_tmod z (radix shift)

def digitFits (xs : List Int) (shift : Nat) (d : Digit) : Bool :=
  xs.all (fun z => (d.read shift z).natAbs < 2^26) &&
    decide (mass xs (d.read shift) * (2^19 - 1) < 2^53)

def checkShift (xs : List Int) (shift : Nat) : Bool :=
  decide (shift ≤ 26) && (digitFits xs shift .high && digitFits xs shift .low)

def firstShift (xs : List Int) : Option Nat := (List.range 27).find? (checkShift xs)

theorem firstShift_sound {xs : List Int} {shift : Nat} (selected : firstShift xs = some shift) :
    checkShift xs shift = true := List.find?_some selected

theorem firstShift_none (xs : List Int) :
    firstShift xs = none ↔ ∀ s < 27, checkShift xs s = false := by simp [firstShift]

theorem standardShift_accepted {xs : List Int} {s : Nat} (width : xs.length ≤ 18944) (shift : s ≤ 19)
    (parts : ∀ d : Digit, ∀ z ∈ xs, (d.read s z).natAbs < 2^19) :
    checkShift xs s = true := by
  have fits (d : Digit) : digitFits xs s d = true := by
    simp only [digitFits, Bool.and_eq_true, List.all_eq_true, decide_eq_true_eq]
    constructor
    · intro z hz
      have := parts d z hz
      omega
    · have hm := mass_le_length xs (d.read s) (2^19 - 1) (fun z hz => by have := parts d z hz; omega)
      have := Nat.mul_le_mul_right (2^19 - 1) hm
      omega
  simp [checkShift, fits, (show s ≤ 26 by omega)]

theorem digitCertificate {xs : List Int} {shift : Nat} (ok : checkShift xs shift = true) (d : Digit) :
    (∀ z ∈ xs, (d.read shift z).natAbs < 2^26) ∧ mass xs (d.read shift) * (2^19 - 1) < 2^53 := by
  have both : shift ≤ 26 ∧ digitFits xs shift .high = true ∧ digitFits xs shift .low = true := by
    simpa [checkShift] using ok
  have fits : digitFits xs shift d = true := by
    cases d with
    | high => exact both.2.1
    | low => exact both.2.2
  simpa [digitFits] using fits

structure Entry where
  weight : Int
  activation : Int
  deriving Repr

def WeightOK (row : List Entry) (shift : Nat) : Prop :=
  shift ≤ 19 ∧ ∀ p ∈ row, ∀ d : Digit, (d.read shift p.weight).natAbs < 2^19

def digitProduct (sw sx : Nat) (dw dx : Digit) (p : Entry) : Int :=
  dw.read sw p.weight * dx.read sx p.activation

def digitDot (row : List Entry) (sw sx : Nat) (dw dx : Digit) : Int :=
  total row (digitProduct sw sx dw dx)

theorem digitMass_lt {row : List Entry} {sw sx : Nat}
    (weights : WeightOK row sw) (accepted : checkShift (row.map Entry.activation) sx = true)
    (dw dx : Digit) : mass row (digitProduct sw sx dw dx) < 2^53 := by
  have bound := product_mass_le row (fun p => dw.read sw p.weight) (fun p => dx.read sx p.activation)
    (2^19 - 1) (fun p hp => by have h := weights.2 p hp dw; omega)
  apply Nat.lt_of_le_of_lt bound
  simpa [mass, Function.comp_def] using (digitCertificate accepted dx).2

/-- Includes a single product, the full digit dot, and a subtree of any shape
    or order, for any one of the four high/low pairings. -/
theorem digitPartial_lt {row chosen rest : List Entry} {sw sx : Nat}
    (weights : WeightOK row sw) (accepted : checkShift (row.map Entry.activation) sx = true)
    (order : (chosen ++ rest).Perm row) (dw dx : Digit) :
    (digitDot chosen sw sx dw dx).natAbs < 2^53 :=
  Nat.lt_of_le_of_lt (partial_le_mass order _) (digitMass_lt weights accepted dw dx)

/-- A conforming operation at each tree node produces the exact digit dot. -/
theorem digitTree_exact {row : List Entry} {sw sx : Nat}
    (weights : WeightOK row sw) (accepted : checkShift (row.map Entry.activation) sx = true)
    (t : Tree Entry) (order : t.leaves.Perm row) (op : Operations) (dw dx : Digit) :
    t.eval op (fun p => dw.read sw p.weight) (fun p => dx.read sx p.activation) =
      digitDot row sw sx dw dx := by
  apply Eq.trans (t.eval_exact op _ _ ?_ ?_) (total_perm order (digitProduct sw sx dw dx))
  · intro p hp
    have hr := order.mem_iff.mp hp
    have hw := weights.2 p hr dw
    have hx := (digitCertificate accepted dx).1 p.activation (List.mem_map_of_mem hr)
    omega
  · change mass t.leaves (digitProduct sw sx dw dx) < 2^53
    rw [mass_perm order]
    exact digitMass_lt weights accepted dw dx

end WideDigits
