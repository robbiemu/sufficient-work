module

public import CalibrationInformation.Normal.Lower.Allocation
public import CalibrationInformation.Normal.Lower.Rounding
public import CalibrationInformation.Normal.Lower.Cells

/-! One common shift and one unique maximum encode a labelled word. Rounding
the common displacement translates every request on that word by the same
integer. The physical signed gains recover the word, independently of the
private allocation order and the early baseline adjustment. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

abbrev Word := GainWords.Word NormalBankCount.shifts NormalBankCount.ordinary 75

def label (w : Word) (i : Tile) : ℕ :=
  w.2.1.insertNth (α := fun _ ↦ ℕ) NormalBankCount.ordinary (fun j ↦ (w.2.2 j).val) i

theorem label_bound (w : Word) (i : Tile) : label w i ≤ NormalBankCount.ordinary := by
  by_cases hi : i = w.2.1
  · simp [label,hi]
  · obtain ⟨k,rfl⟩ := Fin.exists_succAbove_eq hi
    simp [label]

def requestStart (s : Shift) (u : HighCol → Shared) : ℕ :=
  ((NormalBankCount.trim : ℤ) - (commonTicks u - signedShift s)).toNat

theorem start_exact {s : Shift} {v : Vector} {u : HighCol → Shared} (h : Rounded s v u) :
    (requestStart s u : ℤ) = (NormalBankCount.trim : ℤ) - (commonTicks u - signedShift s) := by
  have he := abs_lt.mp h.ticks
  unfold requestStart
  omega

theorem start_bound {s : Shift} {v : Vector} {u : HighCol → Shared} (h : Rounded s v u) :
    requestStart s u ≤ 2*NormalBankCount.trim := by
  have he := abs_lt.mp h.ticks
  have hr := start_exact h
  omega

theorem request_lt {s : Shift} {v : Vector} {u : HighCol → Shared} (h : Rounded s v u)
    {k : ℕ} (hk : k ≤ NormalBankCount.ordinary) :
    requestStart s u+k < NormalBankCount.privateSites := by
  have hr := start_bound h
  have m : 2*NormalBankCount.trim+NormalBankCount.ordinary < NormalBankCount.privateSites :=
    by decide +kernel
  omega

noncomputable def selected (o : Order) (x : ℕ) : Selection :=
  if h : x < NormalBankCount.privateSites then Classical.choose (allocate o x h)
  else ⟨fun _ ↦ 0, fun _ ↦ 0⟩

theorem selected_assigned (o : Order) (x : ℕ) (h : x < NormalBankCount.privateSites) :
    Assigned o x (selected o x) := by
  simpa only [selected,h,↓reduceDIte] using Classical.choose_spec (allocate o x h)

noncomputable def selections (o : Order) (w : Word) (u : HighCol → Shared) (i : Tile) : Selection :=
  selected o (requestStart w.1 u+label w i)

noncomputable def draw (t : Bool) (w : Word) (u : HighCol → Shared) (o : Order) (e : EarlyAdjust) :
    Batch :=
  source t (fun i ↦ (selections o w u i).low) (fun i j k ↦ (selections o w u i).signed (j,k)) u e

def labelledGain (t : Bool) (w : Word) (i : Tile) : ℤ :=
  minimumOrigin t + sign t*32*(signedShift w.1 + NormalBankCount.trim + label w i)

theorem draw_consistent (t : Bool) (w : Word) {u : HighCol → Shared} (o : Order)
    {v : Vector} (hu : Rounded w.1 v u) {e : EarlyAdjust} (he : e.Valid) :
    Consistent t (draw t w u o e) :=
  source_consistent _ _ _ _ _ he hu.valid (fun i j k ↦ (selections o w u i).bounded (j,k))

theorem draw_gain (t : Bool) (w : Word) {u : HighCol → Shared} (o : Order) {v : Vector}
    (hu : Rounded w.1 v u) (e : EarlyAdjust) (i : Tile) :
    gain t (draw t w u o e) i = labelledGain t w i := by
  have hx := selected_assigned o _ (request_lt hu (label_bound w i))
  unfold draw
  rw [selected_gain t _ _ _ hu.valid i]
  unfold selections
  rw [hx.request]
  push_cast
  rw [start_exact hu]
  unfold labelledGain
  ring

theorem labelledGain_injective (t : Bool) : Function.Injective (labelledGain t) := by
  intro v w h
  apply GainWords.vector_injective
  funext i
  have e := congrFun h i
  have hn : sign t*32 ≠ 0 := by cases t <;> decide
  have q := mul_left_cancel₀ hn (add_left_cancel e)
  unfold signedShift at q
  change v.1.val + label v i = w.1.val + label w i
  omega

end CalibrationInformation.Normal.Lower
