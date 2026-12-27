module

public import CalibrationInformation.Payload.Cell
public import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Tactic.NormNum

/-! A sufficient field specification for the packet. Unpacking the scalar grids only
needs a magnitude bound and scale saturation. The rounding rule below saturation can
be arbitrary within these fields. In particular no property of a tie is assumed. -/

@[expose] public section

namespace CalibrationInformation.Payload

open Finset

/-- Every finite BF16 number in units of 2⁻¹³³ is a signed significand of
at most eight bits shifted by at most 253. Subnormals have shift zero. -/
structure Raw where
  mantissa : ℤ
  precision : Fits 8 mantissa
  exponent : Fin 254

def Raw.units (r : Raw) := 2 ^ r.exponent.val * r.mantissa

theorem Raw.bound (r : Raw) : Fits 261 r.units :=
  (r.precision.shift r.exponent.val).widen (by omega)

/-- Binary16 scales are supplied in units of 2⁻²⁴. The largest is 65,504. -/
abbrev Scale := Fin (2 ^ 40)
def largest : Scale := ⟨65504 * 2 ^ 24, by decide⟩

/-- Signed grid with three or seven magnitude bits, excluding the asymmetric endpoint. -/
abbrev Letter (w : ℕ) := {z : ℤ // Fits w z}

def decoded {w : ℕ} (s : Scale) (c : Letter w) := (s.val : ℤ) * c.val

theorem decoded_fits {w : ℕ} (s : Scale) (c : Letter w) : Fits (40 + w) (decoded s c) := by
  have hs : Fits 40 (s.val : ℤ) := by
    rw [Fits, abs_of_nonneg (by exact Int.natCast_nonneg _)]
    exact_mod_cast s.isLt
  exact hs.prod c.property

/-- A row and input column. The two weight recipes share a code map once their scales
agree. The activation encoding is fixed for every choice of the weight recipe. -/
structure Fields (k : ℕ) where
  w : Fin k → Raw
  x : Fin k → Raw
  belowCap : ℕ → Scale
  weightCode : Fin k → Scale → Letter 3
  activationScale : Scale
  activationCode : Fin k → Letter 7

namespace Fields

variable {k : ℕ} (f : Fields k)

def peak : ℕ := univ.sup fun i ↦ (f.w i).units.natAbs

/-- Scale clamping when the raw peak divided by the divisor reaches 65504.
Any earlier rounding to the cap is also allowed by belowCap. -/
def scale (d : ℕ) : Scale :=
  if 65504 * d * 2 ^ 133 ≤ f.peak then largest else f.belowCap d

def weightAt (d : ℕ) (j : Fin k) : ℤ := decoded (f.scale d) (f.weightCode j (f.scale d))

theorem saturation (h : ∃ i, 2 ^ 152 ≤ |(f.w i).units|) :
    f.weightAt 7 = f.weightAt 8 := by
  obtain ⟨i, hi⟩ := h
  have hp : 2 ^ 152 ≤ f.peak := by
    have hb : 2 ^ 152 ≤ (f.w i).units.natAbs := by
      rw [← Int.natCast_natAbs] at hi
      exact_mod_cast hi
    exact hb.trans (le_sup (f := fun t ↦ (f.w t).units.natAbs) (mem_univ i))
  have h7 : 65504 * 7 * 2 ^ 133 ≤ f.peak :=
    le_trans (by decide : 65504 * 7 * 2 ^ 133 ≤ 2 ^ 152) hp
  have h8 : 65504 * 8 * 2 ^ 133 ≤ f.peak :=
    le_trans (by decide : 65504 * 8 * 2 ^ 133 ≤ 2 ^ 152) hp
  funext j
  simp only [weightAt, scale, h7, h8, ite_true]

def cell : Cell k where
  weight j := (f.w j).units
  input j := (f.x j).units
  w7 := f.weightAt 7
  w8 := f.weightAt 8
  x8 j := decoded f.activationScale (f.activationCode j)
  rawWeight j := (f.w j).bound
  rawInput j := (f.x j).bound
  decoded7 j := decoded_fits (f.scale 7) (f.weightCode j (f.scale 7))
  decoded8 j := decoded_fits (f.scale 8) (f.weightCode j (f.scale 8))
  decodedInput j := decoded_fits f.activationScale (f.activationCode j)
  saturated := f.saturation

end Fields

end CalibrationInformation.Payload
