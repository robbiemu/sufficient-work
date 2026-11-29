module

public import WalshSigns.ExactReplay.Absmax

/-! Exact worked examples for the four-point normalized Walsh transform, INT4
reconstruction, and the non-strict squared crest test. All numerical proofs use
kernel reduction on the same functions as the executable replay. -/

@[expose] public section

namespace WalshSigns.ExactReplay

def plain {k : ℕ} : Bits k → ZMod 2 := fun _ => 0

def flipLast (j : Bits 2) : ZMod 2 := j 0 * j 1

/-- In binary order the row is `[1, 1, 1, a]`. -/
def fourInput (a : ℚ) (j : Bits 2) : ℚ := if j 0 * j 1 = 1 then a else 1

def fourSpectrum (a : ℚ) (s : Bits 2 → ZMod 2) : List ℚ :=
  (vertices 2).map (normalizedEvenWalsh 1 s (fourInput a))

theorem cast_fourSpectrum (a : ℚ) (s : Bits 2 → ZMod 2) :
    (fourSpectrum a s).map (fun q : ℚ => (q : ℝ)) =
      (vertices 2).map (normalizedWalsh s (fun j => (fourInput a j : ℝ))) := by
  simp only [fourSpectrum, List.map_map, Function.comp_def, cast_normalizedEvenWalsh]

theorem motivatingExample :
    fourSpectrum 1 plain = [2, 0, 0, 0] ∧ fourSpectrum 1 flipLast = [1, 1, 1, -1] := by
  decide +kernel

theorem int4Spectra :
    fourSpectrum 4 plain = [7 / 2, -3 / 2, -3 / 2, 3 / 2] ∧
    fourSpectrum 4 flipLast = [-1 / 2, 5 / 2, 5 / 2, -5 / 2] := by
  decide +kernel

theorem int4AbsmaxErrors :
    squaredError 1 (fourSpectrum 4 plain) = 0 ∧
    squaredError 1 (fourSpectrum 4 flipLast) = 1 / 49 := by
  rw [int4Spectra.1, int4Spectra.2]
  decide +kernel

/-- The same two absmax SSEs for the manuscript's real-valued transform and quantizer. -/
theorem int4AbsmaxRealErrors :
    let y (s : Bits 2 → ZMod 2) := normalizedWalsh s (fun j => (fourInput 4 j : ℝ))
    energy (fun t => absmaxRound 7 (y plain) t - y plain t) = 0 ∧
    energy (fun t => absmaxRound 7 (y flipLast) t - y flipLast t) = 1 / 49 := by
  have h (s : Bits 2 → ZMod 2) := cast_absmax_error (normalizedEvenWalsh 1 s (fourInput 4))
  simp only [cast_normalizedEvenWalsh] at h
  dsimp only
  rw [← h plain, ← h flipLast]
  change (squaredError 1 (fourSpectrum 4 plain) : ℝ) = 0 ∧
    (squaredError 1 (fourSpectrum 4 flipLast) : ℝ) = 1 / 49
  rw [int4AbsmaxErrors.1, int4AbsmaxErrors.2]
  norm_num

theorem int4FixedClipErrors :
    squaredError (9 / 10) (fourSpectrum 4 plain) = 19 / 100 ∧
    squaredError (9 / 10) (fourSpectrum 4 flipLast) = 3 / 16 + 1 / 49 := by
  rw [int4Spectra.1, int4Spectra.2]
  decide +kernel

/-- The plain all-ones example has raw peak four and energy four. Equality
at `T = 4` passes, and the strict decrease to `15/4` fails. -/
theorem equalityCertificate :
    walsh plain (fourInput 1) 0 ^ 2 = 4 * rowEnergy (fourInput 1) ∧
    within 4 plain (fourInput 1) = true ∧ within (15 / 4) plain (fourInput 1) = false := by
  decide +kernel

theorem widthOneAndZero :
    (vertices 0).map (normalizedEvenWalsh 0 (fun _ => 1) (fun _ => 3)) = [-3] ∧
    within 0 (plain (k := 2)) (fun _ => 0) = true ∧
    squaredError (9 / 10) [0, 0, 0, 0] = 0 := by
  decide +kernel

end WalshSigns.ExactReplay
