module

public import WalshSigns.Selection.Merge
public import WalshSigns.Prepared
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Structural sizes for the exact-real slot model. A scalar, a bit, a tag, a
reference, or an array index occupies one slot. A vector has one header and one
slot per entry. Shared objects may be charged once for each reference. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns.Space

/-- A common bound for a row bank together with one shared mask. -/
def rowWidth (m k : ℕ) : ℕ := (m + 1) * 2 ^ k

theorem rowWidth_succ (m k : ℕ) : rowWidth m (k + 1) = 2 * rowWidth m k := by
  simp only [rowWidth, pow_succ]
  ring

theorem rows_le_rowWidth (m k : ℕ) : m + 1 ≤ rowWidth m k := by
  change m + 1 ≤ (m + 1) * 2 ^ k
  exact Nat.le_mul_of_pos_right _ (pow_pos (by decide) k)

theorem width_le_rowWidth (m k : ℕ) : 2 ^ k ≤ rowWidth m k :=
  Nat.le_mul_of_pos_left _ (Nat.succ_pos m)

theorem depth_le_rowWidth (m k : ℕ) : k + 1 ≤ rowWidth m k :=
  (Nat.lt_two_pow_self (n := k)).trans_le (width_le_rowWidth m k)

theorem bankEntries_le_rowWidth (m k : ℕ) : m * 2 ^ k ≤ rowWidth m k :=
  Nat.mul_le_mul_right _ (Nat.le_succ m)

/-- A tagged leaf stores its value. A tagged branch stores its child references. -/
def tableSlots {α : Type*} : {k : ℕ} → CubeTable α k → ℕ
  | _, .leaf _ => 2
  | _, .branch l r => 3 + tableSlots l + tableSlots r

theorem tableSlots_add_three {α : Type*} {k : ℕ} (data : CubeTable α k) :
    tableSlots data + 3 = 5 * 2 ^ k := by
  induction data with
  | leaf => rfl
  | branch l r il ir =>
    simp only [tableSlots, pow_succ]
    omega

theorem tableSlots_le {α : Type*} {k : ℕ} (data : CubeTable α k) :
    tableSlots data ≤ 5 * 2 ^ k := by
  have h := tableSlots_add_three data
  omega

/-- One vector of row roots and all row tables reachable from it. -/
def bankSlots {α : Type*} {m k : ℕ} (rows : Vector (CubeTable α k) m) : ℕ :=
  (m + 1) + ∑ i : Fin m, tableSlots rows[i]

theorem bankSlots_le {α : Type*} {m k : ℕ} (rows : Vector (CubeTable α k) m) :
    bankSlots rows ≤ 6 * rowWidth m k := by
  have hsum : (∑ i : Fin m, tableSlots rows[i]) ≤ ∑ _i : Fin m, 5 * 2 ^ k :=
    Finset.sum_le_sum (fun i _ => tableSlots_le rows[i])
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at hsum
  have hv := rows_le_rowWidth m k
  have hr := bankEntries_le_rowWidth m k
  unfold bankSlots
  nlinarith only [hsum, hv, hr]

/-- Each prepared leaf owns an entries vector and an initial-products vector.
An internal node owns its initial-products vector and links to its children. -/
def preparedSlots {m : ℕ} : {k : ℕ} → Prepared m k → ℕ
  | _, .leaf _ _ => 3 + 2 * (m + 1)
  | _, .branch a b _ => 4 + (m + 1) + preparedSlots a + preparedSlots b

theorem preparedSlots_add {m k : ℕ} (data : Prepared m k) :
    preparedSlots data + (m + 5) = (3 * m + 10) * 2 ^ k := by
  induction data with
  | leaf => simp [preparedSlots]; omega
  | branch l r initial il ir =>
    simp only [preparedSlots, pow_succ]
    nlinarith only [il, ir]

theorem preparedSlots_le {m k : ℕ} (data : Prepared m k) :
    preparedSlots data ≤ 10 * rowWidth m k := by
  have h := preparedSlots_add data
  unfold rowWidth
  nlinarith only [h, Nat.zero_le (m * 2 ^ k), Nat.zero_le m]

/-- A selected record has a tag and four fields, including its work counter.
The mask, spectrum bank, and row means are all live in this size. -/
def selectedSlots {m k : ℕ} (data : Selected m k) : ℕ :=
  5 + tableSlots data.maskTable + bankSlots data.spectra + (m + 1)

theorem selectedSlots_le {m k : ℕ} (data : Selected m k) :
    selectedSlots data ≤ 17 * rowWidth m k := by
  have hm := tableSlots_le data.maskTable
  have hb := bankSlots_le data.spectra
  have hw := width_le_rowWidth m k
  have hr := rows_le_rowWidth m k
  unfold selectedSlots
  omega

end WalshSigns.Space
