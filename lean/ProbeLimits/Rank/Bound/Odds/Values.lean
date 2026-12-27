module

public import ProbeLimits.Rank.Bound.Contract

/-! Exact elementary symmetric coefficients and outward-rounded probabilities for
a product-weighted subset from either half of the order. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

/-- Multiply a coefficient list by `1 + w X`. The carry is the contribution
of the preceding coefficient to the current degree. -/
def addWeight (w : ℕ) : List ℕ → ℕ → List ℕ
  | [], carry => [carry]
  | x :: xs, carry => (x + carry) :: addWeight w xs (w * x)

def coefficients : List ℕ → List ℕ
  | [] => [1]
  | w :: ws => addWeight w (coefficients ws) 0

def es (ws : List ℕ) (k : ℕ) : ℕ := ((coefficients ws)[k]?).getD 0

/-- The center of the half has index zero and the outermost slot has index 31. -/
def weight (t : ℕ) := 513 ^ t * 500 ^ (31 - t)

def block (start count : ℕ) := (List.range' start count).map weight

def ceiling (num den : ℕ) := (num + den - 1) / den

/-- Round the inclusion probability of the lightest slot down to the fixed grid. -/
def light (s : ℕ) :=
  unit * weight 0 * es (block 1 31) (s - 1) / es (block 0 32) s

/-- Avoiding `u` forbidden slots after at least `i` deletions. Join the lightest
forbidden weights to the heaviest permitted weights in the denominator. -/
def avoidHalf (i u s : ℕ) :=
  let kept := block (i + u) (32 - (i + u))
  ceiling (unit * es kept s) (es (block 0 u ++ kept) s)

/-- Maximum over the natural numbers strictly below the given cutoff. -/
def maxBefore (f : ℕ → ℕ) : ℕ → ℕ
  | 0 => 0
  | t + 1 => max (maxBefore f t) (f t)

/-- Conditional on including a pivot, choose how its neighbors split between
the two halves. Each feasible split contributes its outward-rounded product. -/
def neighbors (i j d s : ℕ) :=
  maxBefore (fun t ↦
    if d - t ≤ 32 - j then
      ceiling (avoidHalf (i + 1) t (s - 1) * avoidHalf j (d - t) s) unit
    else 0) (min d (31 - i) + 1)

def avoid (s d : ℕ) := neighbors 0 0 d s

/-- Upper probability of selecting an outermost pivot with the lightest
possible set of `31 - i` competitors. -/
def pivot (i : ℕ) :=
  let others := block 0 (31 - i)
  ceiling (unit * weight 31 * es others 6) (es (weight 31 :: others) 7)

def hit (i j d : ℕ) := ceiling (pivot i * neighbors i j d 7) unit

end ProbeLimits.Rank.Bound.Odds
