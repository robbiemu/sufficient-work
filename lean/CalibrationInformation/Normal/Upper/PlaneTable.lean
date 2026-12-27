module

public import CalibrationInformation.Normal.Upper.Histogram
public meta import CalibrationInformation.Normal.Upper.Histogram
import Mathlib.Tactic.Eval

/-! The 98 coefficient pairs and their scaled intercepts for both public
tasks. Each stored pair of intercepts is checked against the weighted
sum of the public rectangle extrema. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

abbrev Slope := Fin 98

def coefficients (t : Bool) (k : Slope) : ℤ × ℤ :=
  let i : ℤ := 9 + (k.val/7 : ℕ)
  let j : ℤ := 11 + (k.val%7 : ℕ)
  if t then (32-i,32-j) else (i,j)

def actualPlane (t : Bool) (k : Slope) : Interval :=
  let (i,j) := coefficients t k
  (groupedPlane false t i j, groupedPlane true t i j)

def planeTable (t : Bool) : List Interval :=
  if t then (eval% List.ofFn (actualPlane true)) else (eval% List.ofFn (actualPlane false))

def planeValue (t : Bool) (k : Slope) : Interval := (planeTable t)[k.val]?.getD (0,0)

set_option maxRecDepth 16000 in
set_option maxHeartbeats 12000000 in
theorem plane_values : ∀ t k, actualPlane t k = planeValue t k := by decide +kernel

theorem tabulated_bound {t : Bool} {x : Batch} (hx : Consistent t x) (k : Slope) :
    Inside (1024*(snapshot t x).1 +
      32*((coefficients t k).1*(∑ i, gain t x i) +
        ((coefficients t k).2-(coefficients t k).1)*(∑ i, privateGain t x i))) (planeValue t k) := by
  rw [← plane_values]
  simpa only [actualPlane,plane_grouped] using
    plane_bounds hx (coefficients t k).1 (coefficients t k).2

end CalibrationInformation.Normal.Upper
