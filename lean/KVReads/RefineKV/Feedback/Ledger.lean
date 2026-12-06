module

public import KVReads.RefineKV.Feedback.Prefix
import Mathlib.Tactic

/-!
# Logical transfer charges for the quartet

One query group shares each raw read. The matched bills include one final
candidate and assume prebuilt summaries and resident running totals.
-/

@[expose] public section

namespace KVReads.RefineKV.Feedback

namespace Ledger

abbrev pages : ℕ := 512
abbrev heads : ℕ := 6

/-- Two BF16 vectors of dimension 128. -/
def rowBytes : ℕ := 2 * 128 * 2

def pageBytes : ℕ := 32 * rowBytes

/-- Header scan with the FP32 mean, two BF16 corners, and scalar fields. -/
def headerBytes : ℕ := 16 + (4 * 128 + 2 * 2 * 128 + 34) * pages

/-- One exact suffix row and the opened prompt pages. -/
def exactBytes (k : ℕ) : ℕ := rowBytes + pageBytes * k

/-- Each head and page uses a two-byte exponent and eight bytes per scalar. -/
def writeBytes (scalars : ℕ) : ℕ := (2 + 8 * scalars) * heads * pages

/-- Two scalars and the exponent, one mask scan, and live score and ID transfers. -/
def rankBytes (live : ℕ) : ℕ := (2 + 8 * 2) * heads * live + pages + 16 * live

/-- Read coefficients and a four-byte ID, then mark the opened page. -/
def updateBytes (scalars k : ℕ) : ℕ := ((2 + 8 * scalars) * heads + 4 + 1) * k

/-- Read mass per head and one shared FP32 mean value per closed page. -/
def closedBytes (k : ℕ) : ℕ := (8 * heads + 4 * 128) * (pages - k)

end Ledger

open Ledger

/-- One initial ranking, nine written scalars and seven read on expansion. -/
def fixedBytes (k : ℕ) : ℕ :=
  headerBytes + exactBytes k + writeBytes 9 + rankBytes pages +
    updateBytes 7 k + closedBytes k

/-- One additional ranking with 256 pages left and one extra scalar per head. -/
def refreshBytes (k : ℕ) : ℕ :=
  headerBytes + exactBytes k + writeBytes 10 + (rankBytes pages + rankBytes 256) +
    updateBytes 8 k + closedBytes k

/-- The free-planning competitor pays only for raw prompt pages. -/
def rawBytes (k : ℕ) : ℕ := pageBytes * k

theorem fixedBytes_eq {k : ℕ} (hk : k ≤ 512) :
    fixedBytes k = 1120272 + 16177 * k := by
  unfold fixedBytes headerBytes exactBytes writeBytes rankBytes updateBytes closedBytes
    pageBytes rowBytes pages heads
  omega

theorem refreshBytes_eq (k : ℕ) :
    refreshBytes k = fixedBytes k + 8 * heads * (pages + k) + rankBytes 256 := by
  unfold refreshBytes fixedBytes writeBytes updateBytes pages heads
  omega

theorem refreshBytes_at_stop : refreshBytes 320 = 6369104 := rfl

theorem fixedBytes_grid_stops :
    (fixedBytes (gridPass 0), fixedBytes (gridPass 1),
      fixedBytes (gridPass 2), fixedBytes (gridPass 3)) =
    (6296912, 7332240, 8108736, 9144064) := rfl

theorem refresh_extra_at_zero : refreshBytes 320 = fixedBytes (gridPass 0) + 72192 := rfl

private theorem mean_affine (a b : ℕ) (K : Fin 4 → ℕ) :
    mean (fun w => a + b * K w) = a + b * mean K := by
  simp only [mean, Fin.sum_univ_four, Nat.cast_add, Nat.cast_mul]
  ring

theorem fixedBytes_mean (K : Fin 4 → ℕ) (hk : ∀ w, K w ≤ 512) :
    mean (fixedBytes ∘ K) = 1120272 + 16177 * mean K := by
  have he : fixedBytes ∘ K = fun w => 1120272 + 16177 * K w :=
    funext fun w => fixedBytes_eq (hk w)
  rw [he, mean_affine]
  norm_num

theorem rawBytes_mean (K : Fin 4 → ℕ) :
    mean (rawBytes ∘ K) = 16384 * mean K := by
  change mean (fun w => 16384 * K w) = _
  simpa using mean_affine 0 16384 K

theorem matched_mean : mean (fixedBytes ∘ gridPass) = 7720488 := by
  rw [fixedBytes_mean gridPass (fun w => (gridPass_onGrid w).1), gridPass_mean]
  norm_num

theorem raw_mean : mean (rawBytes ∘ firstPass) = 6529024 := by
  rw [rawBytes_mean, firstPass_mean]
  norm_num

theorem matched_margin_attained :
    (refreshBytes 320 : ℚ) + 1351384 = mean (fixedBytes ∘ gridPass) := by
  rw [refreshBytes_at_stop, matched_mean]
  norm_num

theorem raw_margin_attained :
    (refreshBytes 320 : ℚ) + 159920 = mean (rawBytes ∘ firstPass) := by
  rw [refreshBytes_at_stop, raw_mean]
  norm_num

theorem matched_margin (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) (hg : ∀ w, onGrid (K w)) :
    (refreshBytes 320 : ℚ) + 1351384 ≤ mean (fixedBytes ∘ K) := by
  rw [matched_margin_attained, matched_mean, fixedBytes_mean K (fun w => (hg w).1)]
  linarith only [fixed_grid_mean_lower order K h hg]

theorem raw_margin (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) :
    (refreshBytes 320 : ℚ) + 159920 ≤ mean (rawBytes ∘ K) := by
  rw [raw_margin_attained, raw_mean, rawBytes_mean]
  linarith only [fixed_mean_lower order K h]

end KVReads.RefineKV.Feedback
