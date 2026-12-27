module

public import CalibrationInformation.Normal.Lower.Parameters
public import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! The fifteen half-open pieces of the endpoint construction. Cut positions
are measured from the leftmost shift in units of 2⁻²¹. They come from filling
column 15, the four columns 16–19 and the twelve columns 20–31 in the two
specified orders. The high endpoint changes its reserve sign at the last cut
before the right end, so its sign on a whole piece is set by the left cut. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Mean

open Finset

abbrev Piece := Fin 15

/-- In units of 2⁻²¹, u, y and v are the full weighted spans 2U, 2pY and
24qV. The reserve offset d is (a₁₃ + a₁₄)P. Both signs of that offset enter
the high-end cut positions. -/
def cut (i : Fin 16) : ℕ :=
  let u := 15529 * 2^13
  let y := 60921 * 2^10
  let v := 2667 * 2^12
  let d := 33 * 15533
  let total := u + 4*y + v
  match i.val with
  | 0 => 0          | 1 => d          | 2 => y-d       | 3 => y+d
  | 4 => 2*y-d      | 5 => 2*y+d      | 6 => u         | 7 => u+v
  | 8 => 3*y-d      | 9 => 3*y+d      | 10 => 4*y-d    | 11 => 4*y+d
  | 12 => 4*y+v-d   | 13 => 4*y+v+d   | 14 => total-d  | _ => total

def tick (i : Fin 16) : ℕ := cut i * (NormalBankCount.scale / 2^21)

def count (p : Piece) : ℕ := tick p.succ - tick p.castSucc

def xAt (i : Fin 16) : ℚ := (tick i : ℚ) / NormalBankCount.scale - H

theorem count_pos : ∀ p : Piece, 0 < count p := by decide +kernel

theorem total_count : ∑ p : Piece, count p = NormalBankCount.shifts := by decide +kernel

private theorem tick_succ : ∀ p : Piece, tick p.castSucc + count p = tick p.succ :=
  by decide +kernel

private theorem prefix_count : ∀ p : Piece,
    ∑ i : Fin p.val, count (Fin.castLE p.isLt.le i) = tick p.castSucc := by decide +kernel

/-- A global shift is determined by its piece and offset within that piece. -/
def shiftEquiv : (p : Piece) × Fin (count p) ≃ Shift :=
  finSigmaFinEquiv.trans (finCongr total_count)

theorem shift_tick (p : Piece) (k : Fin (count p)) :
    (shiftEquiv ⟨p, k⟩).val = tick p.castSucc + k.val := by
  simp only [shiftEquiv, Equiv.trans_apply, finCongr_apply, Fin.val_cast,
    finSigmaFinEquiv_apply, prefix_count]

theorem shift_interpolation (p : Piece) (k : Fin (count p)) :
    shiftValue (shiftEquiv ⟨p, k⟩) =
      (1 - (k.val : ℚ)/count p)*xAt p.castSucc + ((k.val : ℚ)/count p)*xAt p.succ := by
  have hc : (count p : ℚ) ≠ 0 := by exact_mod_cast (count_pos p).ne'
  have hs : (NormalBankCount.scale : ℚ) ≠ 0 := by decide +kernel
  have ht : (tick p.succ : ℚ) = tick p.castSucc + count p := by
    exact_mod_cast (tick_succ p).symm
  rw [shiftValue, shift_tick]
  unfold xAt
  rw [ht, Nat.cast_add]
  field_simp
  ring

/-- A grouped column starts at its negative limit, waits until its preceding
groups fill, then moves with the available weighted amount until full. -/
def fill (radius weight available : ℚ) : ℚ :=
  -radius + min (2*radius) (max 0 (available/weight))

def reserve (p : Piece) (top : Bool) : ℚ :=
  if top then (if p.val < 14 then -peak else peak) else 0

/-- Endpoint vector at either end of this piece, using the piece's reserve
sign even at its right boundary. Columns in a common group move together. -/
def atCut (p : Piece) (top right : Bool) : Vector := fun j ↦
  let z := reserve p top
  let x := xAt (if right then p.succ else p.castSucc)
  let amount := x + H - (1/4096 + 1/128)*z
  let u := peak - 1/128
  let y : ℚ := 967/64
  let v : ℚ := 7/64
  let py : ℚ := (63/64)*y
  let qv : ℚ := (127/64)*v
  if j.val < 2 then z
  else if top then
    if j.val = 2 then fill u 1 (amount - 8*py - 24*qv)
    else if j.val < 7 then fill y (63/64) (amount - 2*(j.val-3 : ℕ)*py)
    else fill v (12*(127/64)) (amount - 8*py)
  else
    if j.val = 2 then fill u 1 amount
    else if j.val < 7 then fill y (4*(63/64)) (amount - 2*u - 24*qv)
    else fill v (12*(127/64)) (amount - 2*u)

set_option maxHeartbeats 1000000 in
theorem atCut_fits : ∀ (p : Piece) (top right : Bool),
    Fits (xAt (if right then p.succ else p.castSucc)) (atCut p top right) := by
  unfold Fits
  decide +kernel

theorem atCut_reserve (p : Piece) (right : Bool) (j : HighCol) (hj : j.val < 2) :
    atCut p false right j = 0 := by simp [atCut, hj, reserve]

end CalibrationInformation.Normal.Lower.Mean
