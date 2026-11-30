module

public import WalshSigns.Space.Merge
public import WalshSigns.Selection
import Mathlib.Tactic.Linarith

/-! Working space in the paper's exact-real model. A slot holds one scalar, bit,
index, constructor tag, or reference. The model materializes the tables and
processes each row vector sequentially. The accounting functions describe
abstract buffer capacities under the stated lifetimes, independently of Lean's
allocator, garbage collection, and the byte representation of an exact real.

The full prepared tree stays resident. Postorder visits the children in sequence,
keeps the left result while visiting the right, and keeps both inputs through
their merge. Scratch from completed child calls is available for reuse. -/

@[expose] public section

namespace WalshSigns.Space

/-- One activation can retain its incoming and both outgoing weight vectors.
Sixteen further slots hold the frame's tag, references, indices and accumulators. -/
def frameSlots (m : ℕ) : ℕ := 16 + 3 * (m + 1)

theorem frameSlots_le (m k : ℕ) : frameSlots m ≤ 19 * rowWidth m k := by
  have h := rows_le_rowWidth m k
  unfold frameSlots
  omega

structure Profile (m k : ℕ) where
  result : Selected m k
  peak : ℕ

/-- The selector with its peak-space recurrence. The three branch terms are,
in order, the left call, the right call with the left result saved, and the
merge with both child results saved. -/
noncomputable def postorder {m : ℕ} (temperature : ℝ) :
    {k : ℕ} → Vector ℝ m → Prepared m k → Profile m k
  | _, w, .leaf entries initial =>
    let out := selectPrepared temperature w (.leaf entries initial)
    ⟨out, frameSlots m + selectedSlots out⟩
  | _, w, .branch a b _ =>
    let left := postorder temperature (w.zipWith (· * ·) b.initial) a
    let right := postorder temperature (w.zipWith (· * ·) left.result.means) b
    let merged := Selected.merge temperature w left.result right.result
    let mergePeak := selectedSlots left.result + selectedSlots right.result +
      mergeArena temperature w left.result right.result
    ⟨{ merged with work := merged.work + 2 * m },
      frameSlots m + max left.peak (max (selectedSlots left.result + right.peak) mergePeak)⟩

/-- The profiled traversal returns exactly the implementation's mask, spectra,
row moments, and work counter. -/
theorem postorder_result {m k : ℕ} (temperature : ℝ) (w : Vector ℝ m) (data : Prepared m k) :
    (postorder temperature w data).result = selectPrepared temperature w data := by
  induction data generalizing w with
  | leaf => rfl
  | branch a b initial il ir => simp only [postorder, selectPrepared, il, ir]

theorem postorder_peak_le {m k : ℕ} (temperature : ℝ) (w : Vector ℝ m) (data : Prepared m k) :
    (postorder temperature w data).peak ≤ 192 * rowWidth m k := by
  induction data generalizing w with
  | leaf entries initial =>
    have hs := selectedSlots_le (selectPrepared temperature w (.leaf entries initial))
    have hf := frameSlots_le m 0
    change frameSlots m + selectedSlots (selectPrepared temperature w (.leaf entries initial)) ≤ _
    omega
  | @branch k a b initial il ir =>
    let l := postorder temperature (w.zipWith (· * ·) b.initial) a
    let r := postorder temperature (w.zipWith (· * ·) l.result.means) b
    have hl : l.peak ≤ 192 * rowWidth m k := il _
    have hr : r.peak ≤ 192 * rowWidth m k := ir _
    have hsl := selectedSlots_le l.result
    have hsr := selectedSlots_le r.result
    have hmerge := mergeArena_le temperature w l.result r.result
    have hf := frameSlots_le m k
    have hmax :
        max l.peak (max (selectedSlots l.result + r.peak)
          (selectedSlots l.result + selectedSlots r.result + mergeArena temperature w l.result r.result))
          ≤ 284 * rowWidth m k := by
      exact max_le (by omega) (max_le (by omega) (by omega))
    rw [rowWidth_succ]
    change frameSlots m + max l.peak (max (selectedSlots l.result + r.peak)
      (selectedSlots l.result + selectedSlots r.result + mergeArena temperature w l.result r.result)) ≤ _
    omega

/-- Long-lived buffers include the materialized input, a full normalized-bank
reservation, and the cached prepared tree. Four row vectors cover the root
weights, norms, reciprocals and row-reduction workspace. Restoration reuses
the reciprocal-vector reservation for scales. Eight slots cover global
descriptors and scalar parameters. -/
def persistentSlots {m k : ℕ} (inputs : Vector (CubeTable ℝ k) m) (data : Prepared m k) : ℕ :=
  bankSlots inputs + 6 * rowWidth m k + preparedSlots data + 4 * (m + 1) + 8

theorem persistentSlots_le {m k : ℕ} (inputs : Vector (CubeTable ℝ k) m) (data : Prepared m k) :
    persistentSlots inputs data ≤ 34 * rowWidth m k := by
  have hbank := bankSlots_le inputs
  have htree := preparedSlots_le data
  have hrows := rows_le_rowWidth m k
  unfold persistentSlots
  omega

/-- Peak over the preparation, selection, and restoration phases. The last phase
retains the complete selected output and the actual restored bank, with a bank
reservation for copying or scaling and `pathSlots` for table walks. -/
noncomputable def workingSlots {m k : ℕ} (temperature : ℝ) (inputs : Vector (CubeTable ℝ k) m)
    (w : Vector ℝ m) (data : Prepared m k) (restored : Vector (CubeTable ℝ k) m) : ℕ :=
  let selected := postorder temperature w data
  let restorePeak := selectedSlots selected.result + bankSlots restored + 6 * rowWidth m k +
    pathSlots k
  persistentSlots inputs data + max (pathSlots k) (max selected.peak restorePeak)

theorem workingSlots_le_rows {m k : ℕ} (temperature : ℝ) (inputs : Vector (CubeTable ℝ k) m)
    (w : Vector ℝ m) (data : Prepared m k) (restored : Vector (CubeTable ℝ k) m) :
    workingSlots temperature inputs w data restored ≤ 226 * rowWidth m k := by
  let selected := postorder temperature w data
  have hpersist := persistentSlots_le inputs data
  have hpath := pathSlots_le m k
  have hselect : selected.peak ≤ 192 * rowWidth m k := postorder_peak_le temperature w data
  have hout := selectedSlots_le selected.result
  have hbank := bankSlots_le restored
  have hmax : max (pathSlots k) (max selected.peak
      (selectedSlots selected.result + bankSlots restored + 6 * rowWidth m k + pathSlots k))
      ≤ 192 * rowWidth m k := max_le (by omega) (max_le hselect (by omega))
  change persistentSlots inputs data + max (pathSlots k) (max selected.peak
    (selectedSlots selected.result + bankSlots restored + 6 * rowWidth m k + pathSlots k)) ≤ _
  omega

/-- Output-inclusive linear space for the nonempty-bank parameters of the theorem. -/
theorem workingSlots_le {m k : ℕ} (hm : 0 < m) (temperature : ℝ)
    (inputs : Vector (CubeTable ℝ k) m) (w : Vector ℝ m) (data : Prepared m k)
    (restored : Vector (CubeTable ℝ k) m) :
    workingSlots temperature inputs w data restored ≤ 452 * m * 2 ^ k := by
  refine (workingSlots_le_rows temperature inputs w data restored).trans ?_
  have h : m + 1 ≤ 2 * m := by omega
  have hh := Nat.mul_le_mul_right (2 ^ k) h
  unfold rowWidth
  nlinarith only [hh]

/-- On a one-row, one-coordinate bank the profile reserves 39 persistent slots,
and restoration peaks at another 77 including its output. -/
theorem singleton_slots (temperature : ℝ) (inputs restored : Vector (CubeTable ℝ 0) 1)
    (w : Vector ℝ 1) (data : Prepared 1 0) :
    workingSlots temperature inputs w data restored = 116 := by
  have ht {α : Type} (t : CubeTable α 0) : tableSlots t = 2 := by cases t; rfl
  have hb (a : Vector (CubeTable ℝ 0) 1) : bankSlots a = 4 := by simp [bankSlots, ht]
  cases data
  simp only [workingSlots, persistentSlots, preparedSlots, frameSlots, postorder, selectedSlots,
    pathSlots, rowWidth, hb, ht]
  decide

end WalshSigns.Space
