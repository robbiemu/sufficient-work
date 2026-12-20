module

public import WalshSigns.Scan.Circuit
public import WalshSigns.Scan.Evaluate

/-!
# Packed columns from one transposed application

`encodeRegisters` is the exact-real computation. Its arguments are just
the representation flag, the circuit and the codes. It writes both words
for every padded position. The common sum includes every output weight,
even at positions where the second word is zero.

`encoder` gives these same words the integer interpretation used by
`Packing`. `encoder_registers` proves that the registers agree exactly, so
the transition requires no rounding, search or extraction of digits.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Circuit

open CappedEnergy (IsSign)
open Outer (Table)
open Padding (height slotsEquiv)
open Packing (Codes)

variable {d : ℕ} {b : Bool} {A : Table d} {c : Program d}

/-- Copy the codes once. Accumulate the common sum and pass the same
weights to the reverse traversal. The extra charges cover the copy,
the scale factor, and a test, indexed read, scaling and two writes per
padded slot. The integer peak certificate excludes internal real signals. -/
def encodeRegisters (b : Bool) (c : Program d) (q : Codes (Fin d)) :
    Packing.Run (Vector (ℝ × ℝ) (2^height d)) :=
  let w := Vector.ofFn (fun i => (q.e i : ℤ))
  let u := Packing.accumulate w
  let t := transposeRun c (fun i => ((read le_rfl w i : ℤ) : ℝ))
  let scale := factor b d
  let out := Vector.ofFn fun j : Fin (2^height d) =>
    ((u.out : ℝ), if h : j.val < d then read le_rfl t.out ⟨j.val, h⟩ * scale else 0)
  ⟨out, u.work + t.work + 8*d + 12*2^height d + 12, u.peak⟩

def castPair (z : ℤ × ℤ) : ℝ × ℝ := (z.1, z.2)

theorem castPair_injective : Function.Injective castPair := by
  intro x y h
  exact Prod.ext (Int.cast_injective (congrArg Prod.fst h))
    (Int.cast_injective (congrArg Prod.snd h))

/-- A specification view on real registers. The inverse has meaning only
on the image of `castPair`, proved below for every valid circuit. -/
def encoder (b : Bool) (c : Program d) : Evaluate.Encoder d := fun q =>
  let r := encodeRegisters b c q
  ⟨fun j => Function.invFun castPair (read le_rfl r.out j), r.work, r.peak⟩

theorem scale_transpose (hd : 0 < d) (hc : Computes c (supplied A b))
    (w : Fin d → ℝ) (j : Fin d) :
    transpose c w j * factor b d = ∑ k, w k * A k j := by
  rw [transpose_spec hc, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro k _
  rw [supplied, mul_right_comm, div_mul_cancel₀ _ (factor_pos hd b).ne', mul_comm]

section Correct

variable (hd : 0 < d) (hA : ∀ k j, IsSign (A k j)) (hc : Computes c (supplied A b))
include hd hA hc

theorem padded_transpose (q : Codes (Fin d)) (j : Fin (2^height d)) :
    (if h : j.val < d then transpose c (fun k => (q.e k : ℝ)) ⟨j.val, h⟩ * factor b d else 0) =
      (q.pack (fun k => (Evaluate.matrix (supplied A b)).one k ((slotsEquiv _).symm j)) : ℝ) := by
  rw [Codes.pack, Int.cast_sum]
  split
  next hj =>
    rw [scale_transpose hd hc]
    apply Finset.sum_congr rfl
    intro k _
    rw [Int.cast_mul, Int.cast_natCast]
    exact congrArg ((q.e k : ℝ) * ·) (Evaluate.matrix_original hd hA b k ⟨j.val, hj⟩).symm
  next hj => simp [Evaluate.matrix, Padding.pad, hj]

/-- The costed real output is already the cast of the two packed integers. -/
theorem registers_table (q : Codes (Fin d)) (j : Fin (2^height d)) :
    read le_rfl (encodeRegisters b c q).out j =
      castPair ((Evaluate.table (supplied A b) q).out j) := by
  simp only [encodeRegisters, read_ofFn, Int.cast_natCast, Evaluate.table,
    Packing.tableEncoder, Packing.encode_eq, castPair, Packing.reindex,
    Equiv.refl_symm, Equiv.refl_apply]
  apply Prod.ext
  · simp [Packing.accumulate, Packing.read_ofFn, Codes.pack, Evaluate.matrix]
  · exact padded_transpose hd hA hc q j

theorem encoder_eq (q : Codes (Fin d)) :
    (encoder b c q).out = (Evaluate.table (supplied A b) q).out := by
  funext j
  simp only [encoder, registers_table hd hA hc]
  exact Function.leftInverse_invFun castPair_injective _

/-- At the interface to the integer routines both registers are unchanged.
Only the types used to reason about their contents differ. -/
theorem encoder_registers (q : Codes (Fin d)) :
    (encodeRegisters b c q).out = Vector.ofFn (fun j => castPair ((encoder b c q).out j)) := by
  rw [encoder_eq hd hA hc q]
  apply Vector.ext
  intro i hi
  rw [Vector.getElem_ofFn]
  exact registers_table hd hA hc q ⟨i, hi⟩

end Correct

theorem encoder_work_le (hd : 0 < d) (b : Bool) (c : Program d) (q : Codes (Fin d)) :
    (encoder b c q).work ≤ 128 * size c := by
  have ht := transposeWork_le c (fun i => (q.e i : ℝ))
  have hs := dimension_le_size c
  have hw := Padding.width_le hd
  unfold transposeWork at ht
  simp only [encoder, encodeRegisters, read_ofFn, Int.cast_natCast, Packing.accumulate]
  omega

theorem encoder_peak_eq (b : Bool) (c : Program d) (q : Codes (Fin d)) :
    (encoder b c q).peak = ∑ k, q.e k := by
  simp [encoder, encodeRegisters, Packing.accumulate, Packing.read_ofFn]

private theorem pack_le_sum (q : Codes (Fin d)) {x : Fin d → ℤ}
    (hx : ∀ k, (x k).natAbs ≤ 1) : (q.pack x).natAbs ≤ ∑ k, q.e k := by
  refine (Int.natAbs_sum_le ..).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [Int.natAbs_mul, Int.natAbs_natCast]
  exact (Nat.mul_le_mul_left _ (hx k)).trans_eq (mul_one _)

/-- The common sum bounds each external integer, including the second
channel after the scale correction. -/
theorem encoder_peak (hd : 0 < d) (hA : ∀ k j, IsSign (A k j))
    (hc : Computes c (supplied A b)) (q : Codes (Fin d)) :
    Packing.PairBound (encoder b c q).out (encoder b c q).peak := by
  rw [encoder_peak_eq, encoder_eq hd hA hc]
  intro j
  simp only [Evaluate.table, Packing.tableEncoder, Packing.encode_eq]
  have hm := (Evaluate.matrix_bound (supplied A b)).reindex (Equiv.refl _) (slotsEquiv _)
  exact ⟨pack_le_sum q (fun k => (hm k j).1), pack_le_sum q (fun k => (hm k j).2)⟩

theorem encoder_spec (hd : 0 < d) (hA : ∀ k j, IsSign (A k j))
    (hc : Computes c (supplied A b)) :
    Evaluate.Represents (supplied A b) (128 * size c) (encoder b c) := by
  intro q Q he
  refine ⟨encoder_eq hd hA hc q, encoder_work_le hd b c q, ?_⟩
  rw [encoder_peak_eq]
  exact (Finset.sum_le_sum (s := Finset.univ) fun k _ => he k).trans_eq (by simp)

end WalshSigns.Scan.Circuit
