module

public import CalibrationInformation.Normal.Upper.Affine
public import CalibrationInformation.Normal.Upper.PlaneTable
public meta import CalibrationInformation.Normal.Upper.Affine
public meta import CalibrationInformation.Normal.Upper.PlaneTable
import Mathlib.Tactic.Eval
import Mathlib.Tactic.Linarith

/-! Select one upper line and one negative lower line at each labelled group
mean. Any choice of planes bounds the physical sources. The final capacity
calculation checks the selected lines directly. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

def candidate (upper t : Bool) (b : Bin) (k : Slope) : Line :=
  let (i,j) := coefficients t k
  let (lo,hi) := planeValue t k
  if upper then line t (face b) i (j-i) hi
  else line t (face b) (-i) (i-j) (-lo)

def best (upper t : Bool) (b : Bin) : ℕ :=
  let m := labelledMoments (face b) topDigit
  let cost (k : Slope) := groupMass b (candidate upper t b k) m
  ((List.finRange 98).foldl (fun a k ↦ if cost k < cost a then k else a) 0).val

def choices (upper t : Bool) : List ℕ :=
  if t then
    if upper then (eval% List.ofFn (best true true)) else (eval% List.ofFn (best false true))
  else
    if upper then (eval% List.ofFn (best true false)) else (eval% List.ofFn (best false false))

def selected (upper t : Bool) (b : Bin) : Line :=
  candidate upper t b (Fin.ofNat 98 ((choices upper t)[b.val]?.getD 0))

def allocation (t : Bool) (b : Bin) : Line := combine (selected true t b) (selected false t b)

theorem selected_bounds {t : Bool} {x : Batch} (hx : Consistent t x)
    (b : Bin) (s : ℕ) (w : Digits) (hg : (∑ i, gain t x i) = gainSum t s w)
    (hp : privateFloor t (face b) w ≤ (∑ i, privateGain t x i) ∧
       (∑ i, privateGain t x i) ≤ privateHigh t (face b) w) :
    -(selected false t b).atWord s w ≤ 1024*(snapshot t x).1 ∧
       1024*(snapshot t x).1 ≤ (selected true t b).atWord s w := by
  constructor
  · let k : Slope := Fin.ofNat 98 ((choices false t)[b.val]?.getD 0)
    have h := (tabulated_bound hx k).1
    rw [hg] at h
    have low := line_bounds t (face b) s w (-(1024*(snapshot t x).1))
      (-(coefficients t k).1) ((coefficients t k).1-(coefficients t k).2) (-(planeValue t k).1)
      _ hp (by linarith only [h])
    change -((line t (face b) (-(coefficients t k).1) ((coefficients t k).1-(coefficients t k).2)
      (-(planeValue t k).1)).atWord s w) ≤ _
    omega
  · let k : Slope := Fin.ofNat 98 ((choices true t)[b.val]?.getD 0)
    have h := (tabulated_bound hx k).2
    rw [hg] at h
    exact line_bounds t (face b) s w _ _ _ _ _ hp h

theorem unused_minimum (t : Bool) (b : Bin) (hb : face b = false) : (allocation t b).smallest = 0 := by
  simp [allocation,combine,selected,candidate,line,hb]

end CalibrationInformation.Normal.Upper
