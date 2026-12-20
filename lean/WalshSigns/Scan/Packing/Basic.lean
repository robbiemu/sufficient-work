module

public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Int.ModEq
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-!
# One-index integer encoding for disjoint block powers

Each column has one destination, so the block family is disjoint by construction.
A multiplier of zero omits a column. This also handles unused blocks in a subset
query, since those queries use positive powers. The residue equations in this
file specify the targets for the product and remainder trees.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {A B J H : Type}

/-- The two input channels of an axis of the affine table. -/
structure Rows (A J : Type) where
  zero : A → J → ℤ
  one : A → J → ℤ

def Rows.Bounded (C : Rows A J) (U : ℕ) : Prop :=
  ∀ i j, (C.zero i j).natAbs ≤ U ∧ (C.one i j).natAbs ≤ U

def Rows.entry (C : Rows A J) (D : Rows B J) (i : A) (l : B) (j : J) : ℤ :=
  C.zero i j * D.zero l j + C.one i j * D.one l j

theorem Rows.entry_swap (C : Rows A J) (D : Rows B J) (i : A) (l : B) :
    C.entry D i l = D.entry C l i := by
  funext j
  simp only [entry, mul_comm]

/-- The active signed columns are assigned to their common block labels. -/
structure Blocks (J H : Type) where
  dest : J → H
  sign : J → ℤ

def Blocks.Valid (s : Blocks J H) : Prop := ∀ j, (s.sign j).natAbs ≤ 1

def Blocks.term [DecidableEq H] (s : Blocks J H) (v : J → ℤ) (h : H) (j : J) : ℤ :=
  if s.dest j = h then s.sign j * v j else 0

def Blocks.sum [DecidableEq H] [Fintype J] (s : Blocks J H) (v : J → ℤ) (h : H) : ℤ :=
  ∑ j, s.term v h j

def Blocks.power [DecidableEq H] [Fintype J] [Fintype H] (s : Blocks J H)
    (v : J → ℤ) (k : ℕ) : ℤ :=
  ∑ h, (s.sum v h) ^ k

/-- Nonnegative moduli and CRT selectors. -/
structure Codes (A : Type) where
  q : A → ℕ
  e : A → ℕ

structure Codes.Legal (c : Codes A) (Λ : ℕ) : Prop where
  large : ∀ i, 2 * Λ < c.q i
  diagonal : ∀ i, (c.e i : ℤ) ≡ 1 [ZMOD c.q i]
  off : ∀ i j, j ≠ i → (c.e j : ℤ) ≡ 0 [ZMOD c.q i]

/-- The strict size condition on the moduli makes the tie case unreachable. -/
def balance (q : ℕ) (r : ℤ) : ℤ := if 2 * r ≤ q then r else r - q

theorem balance_exact {q : ℕ} {z : ℤ} (hz : 2 * z.natAbs < q) :
    balance q (z % q) = z := by
  by_cases h : 0 ≤ z
  · rw [Int.emod_eq_of_lt h (by omega), balance, ite_eq_left (by omega)]
  · have he : z % (q : ℤ) = z + q := by
      calc
        _ = (z + q) % (q : ℤ) := by rw [Int.add_emod_right]
        _ = _ := Int.emod_eq_of_lt (by omega) (by omega)
    rw [he, balance, ite_eq_right (by omega)]
    omega

/-- At equality of the endpoints the two admissible integers can coincide
modulo the chosen modulus. -/
theorem threshold_example : balance 6 ((-3 : ℤ) % 6) = 3 := by decide

theorem mod_sum {q : ℤ} {v w : J → ℤ} (t : Finset J)
    (h : ∀ j, v j ≡ w j [ZMOD q]) :
    (∑ j ∈ t, v j) ≡ ∑ j ∈ t, w j [ZMOD q] := by
  classical
  induction t using Finset.induction_on with
  | empty => rw [Finset.sum_empty, Finset.sum_empty]
  | @insert i t hi ih =>
    rw [Finset.sum_insert hi, Finset.sum_insert hi]
    exact (h i).add ih

theorem mod_power [DecidableEq H] [Fintype J] [Fintype H]
    {q : ℤ} {v w : J → ℤ} (s : Blocks J H) (k : ℕ)
    (h : ∀ j, v j ≡ w j [ZMOD q]) :
    s.power v k ≡ s.power w k [ZMOD q] := by
  refine mod_sum _ fun b => Int.ModEq.pow k (mod_sum _ fun j => ?_)
  unfold Blocks.term
  split
  · exact (Int.ModEq.refl _).mul (h j)
  · rfl

section Encode

variable [Fintype A] (c : Codes A)

/-- One of the two packed columns. In the matrix orientation
`x i = A i j`, so these are columns of the transpose product. -/
def Codes.pack (x : A → ℤ) : ℤ := ∑ i, (c.e i : ℤ) * x i

def Codes.packed (C : Rows A J) (D : Rows B J) (l : B) (j : J) : ℤ :=
  c.pack (fun i => C.zero i j) * D.zero l j + c.pack (fun i => C.one i j) * D.one l j

variable {c} {Λ : ℕ} (hc : c.Legal Λ)
include hc

theorem Codes.Legal.pack_mod (i : A) (x : A → ℤ) : c.pack x ≡ x i [ZMOD c.q i] := by
  classical
  let f (j : A) := if i = j then x j else 0
  have hf : (∑ j, f j) = x i := by simp [f]
  refine (mod_sum (v := fun j => (c.e j : ℤ) * x j) (w := f) Finset.univ ?_).trans
    (by rw [hf])
  intro j
  by_cases hij : i = j
  · subst j
    simpa [f] using (hc.diagonal i).mul (Int.ModEq.refl (x i))
  · simpa [f, hij] using (hc.off i j (Ne.symm hij)).mul (Int.ModEq.refl (x j))

theorem Codes.Legal.packed_mod (C : Rows A J) (D : Rows B J) (i : A) (l : B) (j : J) :
    c.packed C D l j ≡ C.entry D i l j [ZMOD c.q i] :=
  ((hc.pack_mod i (fun a => C.zero a j)).mul (Int.ModEq.refl _)).add
    ((hc.pack_mod i (fun a => C.one a j)).mul (Int.ModEq.refl _))

end Encode

section Bounds

variable {U V : ℕ} {C : Rows A J} {D : Rows B J} {s : Blocks J H}

theorem Rows.Bounded.entry (hC : C.Bounded U) (hD : D.Bounded V) (i : A) (l : B) (j : J) :
    (C.entry D i l j).natAbs ≤ 2 * (U * V) := by
  rw [Rows.entry, two_mul]
  apply (Int.natAbs_add_le ..).trans
  rw [Int.natAbs_mul, Int.natAbs_mul]
  exact Nat.add_le_add (Nat.mul_le_mul (hC i j).1 (hD l j).1)
    (Nat.mul_le_mul (hC i j).2 (hD l j).2)

/-- Covers partial sums as well as the final accumulator. -/
theorem sum_bound [Fintype J] {v : J → ℤ} (t : Finset J) (h : ∀ j, (v j).natAbs ≤ U) :
    (∑ j ∈ t, v j).natAbs ≤ Fintype.card J * U := by
  calc
    _ ≤ ∑ j ∈ t, (v j).natAbs := Int.natAbs_sum_le _ _
    _ ≤ ∑ _j ∈ t, U := Finset.sum_le_sum fun j _ => h j
    _ = t.card * U := by rw [Finset.sum_const, Nat.nsmul_eq_mul]
    _ ≤ _ := Nat.mul_le_mul_right _ (Finset.card_le_univ _)

theorem Codes.pack_bound [Fintype A] {c : Codes A} {Q : ℕ}
    (hc : ∀ i, c.e i ≤ Q) {x : A → ℤ} (hx : ∀ i, (x i).natAbs ≤ U) :
    (c.pack x).natAbs ≤ Fintype.card A * (Q * U) := by
  refine sum_bound _ fun i => ?_
  rw [Int.natAbs_mul, Int.natAbs_natCast]
  exact Nat.mul_le_mul (hc i) (hx i)

theorem Codes.packed_bound [Fintype A] {c : Codes A} {Q : ℕ}
    (hc : ∀ i, c.e i ≤ Q) (hC : C.Bounded U) (hD : D.Bounded V) (l : B) (j : J) :
    (c.packed C D l j).natAbs ≤ 2 * ((Fintype.card A * (Q * U)) * V) := by
  rw [Codes.packed, two_mul]
  apply (Int.natAbs_add_le ..).trans
  rw [Int.natAbs_mul, Int.natAbs_mul]
  exact Nat.add_le_add (Nat.mul_le_mul (Codes.pack_bound hc fun i => (hC i j).1) (hD l j).1)
    (Nat.mul_le_mul (Codes.pack_bound hc fun i => (hC i j).2) (hD l j).2)

variable [DecidableEq H] {v : J → ℤ}

theorem Blocks.Valid.term_bound (hs : s.Valid) (hv : ∀ j, (v j).natAbs ≤ U) (h : H) (j : J) :
    (s.term v h j).natAbs ≤ U := by
  unfold Blocks.term
  split
  · rw [Int.natAbs_mul]
    exact (Nat.mul_le_mul (hs j) (hv j)).trans_eq (one_mul _)
  · simp

variable [Fintype J]

theorem Blocks.Valid.sum_bound (hs : s.Valid) (hv : ∀ j, (v j).natAbs ≤ U) (h : H) :
    (s.sum v h).natAbs ≤ Fintype.card J * U :=
  Packing.sum_bound _ (hs.term_bound hv h)

variable [Fintype H]

theorem Blocks.Valid.power_bound (hs : s.Valid) (hv : ∀ j, (v j).natAbs ≤ U) (k : ℕ) :
    (s.power v k).natAbs ≤ Fintype.card H * (Fintype.card J * U) ^ k := by
  refine Packing.sum_bound _ fun h => ?_
  rw [Int.natAbs_pow]
  exact Nat.pow_le_pow_left (hs.sum_bound hv h) _

/-- The answer in the selected orientation, before division by the common
denominator. Each coordinate, including negative answers, is recovered exactly. -/
theorem Codes.Legal.recover [Fintype A] {c : Codes A} {k : ℕ} (hc : c.Legal
    (Fintype.card H * (Fintype.card J * (2 * (U * V))) ^ k))
    (hC : C.Bounded U) (hD : D.Bounded V) (hs : s.Valid) (i : A) (l : B) :
    balance (c.q i) (s.power (c.packed C D l) k % c.q i) = s.power (C.entry D i l) k := by
  have he : s.power (c.packed C D l) k % (c.q i : ℤ) =
      s.power (C.entry D i l) k % c.q i := mod_power s k (hc.packed_mod C D i l)
  rw [he]
  exact balance_exact (lt_of_le_of_lt (Nat.mul_le_mul_left 2
    (hs.power_bound (hC.entry hD i l) k)) (hc.large i))

end Bounds

end WalshSigns.Scan.Packing
