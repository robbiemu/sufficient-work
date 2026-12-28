module

public import CalibrationInformation.NormalBankCount
public import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Normalized high-row coordinates in the corrected fixed-gain count.
A shift chooses two configurations with the same weighted sum. The common
quadratic and private linear gains are averaged over *all* these shifts. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

abbrev HighCol := Fin 19
abbrev Vector := HighCol → ℚ
abbrev Shift := Fin NormalBankCount.shifts

def a (j : HighCol) : ℚ :=
  if j.val = 0 then 1/4096 else if j.val = 1 then 1/128 else if j.val = 2 then 1
  else if j.val < 7 then 63/64 else 127/64

def bias (j : HighCol) : ℚ := if j.val < 3 then 0 else 59436/1024

def freeAmp (j : HighCol) : ℚ := if j.val < 2 then 256/832 else 347/832

def peak : ℚ := 15533/512

def limit (j : HighCol) : ℚ :=
  if j.val < 2 then peak else if j.val = 2 then peak - 1/128
  else if j.val < 7 then 967/64 else 7/64

def H : ℚ := (peak - 1/128) + 4*(63/64)*(967/64) + 12*(127/64)*(7/64)

def shiftValue (s : Shift) : ℚ := (s.val : ℚ) / NormalBankCount.scale - H

def dot (u v : Vector) : ℚ := ∑ j, u j * v j

def linear (v : Vector) : Vector := fun j ↦ 2*(bias j + v j)

def quadratic (v : Vector) : ℚ := ∑ j, ((v j)^2 + 2*bias j*v j)

/-- The average of the descending free-field allocation over its whole interval. -/
def greedyMean (c : Vector) : ℚ :=
  (∑ j, ∑ k, if k < j then freeAmp j * freeAmp k * |c j*a k - c k*a j| else 0) /
    dot a freeAmp

def endpointPrivate (lo hi : Vector) : ℚ :=
  (75*(greedyMean (linear hi) + greedyMean (linear lo)) +
    dot (fun j ↦ linear hi j - linear lo j) freeAmp) / 76

def Fits (x : ℚ) (u : Vector) : Prop :=
  dot a u = x ∧ ∀ j, |u j| ≤ limit j

/-- Exact obligations for the 15-piece calculation. `lo` and `hi` may depend on
the common shift. The low configuration has no shifts in the two reserve columns. -/
def EndpointMean : Prop :=
  ∃ lo hi : Shift → Vector,
    (∀ s, Fits (shiftValue s) (lo s) ∧ Fits (shiftValue s) (hi s) ∧
      ∀ j : HighCol, j.val < 2 → lo s j = 0) ∧
    (NormalBankCount.shifts : ℚ) * (7057383/1000) ≤
      ∑ s, (quadratic (hi s) - quadratic (lo s)) ∧
    (NormalBankCount.shifts : ℚ) * (251730/1000) ≤
      ∑ s, endpointPrivate (lo s) (hi s)

end CalibrationInformation.Normal.Lower
