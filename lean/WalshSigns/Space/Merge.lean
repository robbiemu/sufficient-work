module

public import WalshSigns.Space.Storage
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Peak reservations internal to one merge. Prefix trees are shared by reference
across the frontiers. The bound allows both candidates at every depth to stay live
until the final bit has been chosen. -/

@[expose] public section

namespace WalshSigns.Space

/-- Each cached node has room for its constructor, its mean, and two references. -/
def meanForestSlots {K : Type*} {k : ℕ} (cells : List (Prefix.Cell K k)) : ℕ :=
  (cells.map fun c => 4 * (c.left.nodes + c.right.nodes)).sum

theorem meanForestSlots_le {K : Type*} {k : ℕ} (cells : List (Prefix.Cell K k)) :
    meanForestSlots cells ≤ 16 * cells.length * 2 ^ k := by
  induction cells with
  | nil => simp [meanForestSlots]
  | cons c cs ih =>
    change 4 * (c.left.nodes + c.right.nodes) + meanForestSlots cs ≤ _
    have hl := c.left.nodes_add_one
    have hr := c.right.nodes_add_one
    rw [List.length_cons]
    nlinarith only [hl, hr, ih]

/-- The initial list and all scored candidate lists share one pair of root trees
per row. The 24 slots per paired cell cover its four-slot record, its three-slot
list link, four slots for a score and its link, three for a split-list link, and
ten for list traversal and scalar temporaries. The row enumeration uses four per row. -/
noncomputable def prefixSlots {m k : ℕ} (temperature : ℝ) (w : Vector ℝ m)
    (l r : Selected m k) : ℕ :=
  let cells := Selected.prefixCells temperature w l r
  let choice := Selected.prefixRun temperature w l r
  meanForestSlots cells + 24 * (cells.length + choice.pairsScored) + 4 * cells.length

theorem prefixSlots_le {m k : ℕ} (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    prefixSlots temperature w l r ≤ 140 * rowWidth m k := by
  have htrees := meanForestSlots_le (Selected.prefixCells temperature w l r)
  rw [Selected.prefixCells_length] at htrees
  have hp : 4 * m * (2 ^ k - 1) ≤ 4 * m * 2 ^ k :=
    Nat.mul_le_mul_left _ (Nat.sub_le _ _)
  have he := bankEntries_le_rowWidth m k
  have hm := rows_le_rowWidth m k
  simp only [prefixSlots, Selected.prefixCells_length, Selected.prefixRun_pairs]
  nlinarith only [htrees, hp, he, hm]

/-- Fixed per-level scratch for the shift bits, control records, references,
binary table walks, and scalar accumulators. List walks already have slots in
`prefixSlots`. Each row-vector operation processes its rows sequentially. -/
def pathSlots (k : ℕ) : ℕ := 48 * (k + 1)

theorem pathSlots_le (m k : ℕ) : pathSlots k ≤ 48 * rowWidth m k :=
  Nat.mul_le_mul_left _ (depth_le_rowWidth m k)

/-- Besides the chosen parent and its prefix workspace, allow separate copies
of the generated character, adjusted right mask, translated spectra, and one
parent-spectrum-sized buffer during butterfly construction and mean reduction. -/
noncomputable def mergeArena {m k : ℕ} (temperature : ℝ) (w : Vector ℝ m)
    (l r : Selected m k) : ℕ :=
  let shift := (Selected.prefixRun temperature w l r).shift
  let character := CubeTable.parityTable k shift
  let rightMask := r.maskTable.zipWith (· + ·) character
  let translated := r.spectra.map (fun row => row.translate shift)
  let parent := Selected.merge temperature w l r
  selectedSlots parent + prefixSlots temperature w l r + pathSlots k +
    tableSlots character + tableSlots rightMask + bankSlots translated + bankSlots parent.spectra

theorem mergeArena_le {m k : ℕ} (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    mergeArena temperature w l r ≤ 250 * rowWidth m k := by
  let shift := (Selected.prefixRun temperature w l r).shift
  let character := CubeTable.parityTable k shift
  let rightMask := r.maskTable.zipWith (· + ·) character
  let translated := r.spectra.map (fun row => row.translate shift)
  let parent := Selected.merge temperature w l r
  have hout := selectedSlots_le parent
  have hfold := bankSlots_le parent.spectra
  rw [rowWidth_succ] at hout hfold
  have hprefix := prefixSlots_le temperature w l r
  have hpath := pathSlots_le m k
  have hc := tableSlots_le character
  have hm := tableSlots_le rightMask
  have ht := bankSlots_le translated
  have hw := width_le_rowWidth m k
  change selectedSlots parent + prefixSlots temperature w l r + pathSlots k +
    tableSlots character + tableSlots rightMask + bankSlots translated + bankSlots parent.spectra ≤ _
  omega

end WalshSigns.Space
