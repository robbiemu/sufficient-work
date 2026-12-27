module

public import ProbeLimits.Rank.Bound.Marks.Scan

/-! Integer evaluation of the position bound. The half probabilities use 96
fractional bits. Max-product convolution then combines the two scores, and a
suffix maximum accommodates every score above the necessary threshold. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Marks

def precision : ℕ := 2^96

def fullCoeffs : ℕ → Coeffs
  | 0 => Coeffs.seed
  | t+1 => Coeffs.keep (weight t) (fullCoeffs t)

def denominator := (fullCoeffs 32).seven

def ceilRatio (x d : ℕ) := (x+d-1)/d

def cap (delta : ℕ) := if delta = 0 then 16 else (16-delta)/2

def maxSeven : Front → ℕ
  | [] => 0
  | x::xs => max x.seven (maxSeven xs)

def upperHalf (xs : Front) := min precision (ceilRatio (precision * maxSeven xs) denominator)

abbrev Profile := List (List ℕ)

def profile (delta : ℕ) : Profile :=
  (scan delta (cap delta) 32).map (List.map upperHalf)

def maxEntries : List ℕ → List ℕ → List ℕ
  | [], ys => ys
  | xs, [] => xs
  | x::xs, y::ys => max x y :: maxEntries xs ys

def convolution : List ℕ → List ℕ → List ℕ
  | [], _ => []
  | x::xs, ys => maxEntries (ys.map (x*·)) (0::convolution xs ys)

def fromAbove : List ℕ → List ℕ
  | [] => []
  | x::xs =>
    let tail := fromAbove xs
    max x (tail.headD 0) :: tail

def need (i j m : ℕ) :=
  let h := i+j
  505 - (m + h.choose 2 + h*(m/((65-h)/2)) + i*(32-j) + j*(32-i))

def upperJoint (v : ℕ) := min unit (ceilRatio v (2^144))

/-- 128-bit little-endian lanes, shared with the global degree recursion. -/
def pack : List ℕ → ℕ
  | [] => 0
  | x::xs => x + (pack xs <<< 128)

def lane (p n : ℕ) := (p >>> (128*n)) % (2^128)

def buildRow (i j : ℕ) (a b : List ℕ) :=
  let bounds := (fromAbove (convolution a b)).map upperJoint
  pack ((List.range 506).map (fun m ↦ entry 0 bounds (need i j m)))

def profiles : List Profile := (List.range 17).map profile

/-- Only the first eight deletion levels on the smaller side can occur. The
second index is j-i in order to omit infeasible count pairs. -/
def buildRows (data : List Profile) : List (List ℕ) :=
  (List.range 9).map fun i ↦ (List.range (17-2*i)).map fun delta ↦
    buildRow i (i+delta) (entry [] (entry [] data delta) i)
      (entry [] (entry [] data 0) (i+delta))

end ProbeLimits.Rank.Bound.Marks
