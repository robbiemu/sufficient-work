module

public import WalshSigns.Scan.Outer.Estimator

/-! # The deterministic walk

Each stage builds two proposals, tests their total potentials, and keeps
the positive proposal on equality. Arrays and scalar intermediates bound
by `let` are materialized once. The two counters separate local work from
the cost of the common-direction subroutine.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

/-- Prepare the step constants and the uniform weights, writing every grid cell and weight. -/
def setupCost (m d : ℕ) : ℕ := 24 + d + 2 * m * d

/-- Per label and column, load the input and position, evaluate the clipped
hyperbolic tangent via two exponentials, form and scale both slopes, search
both magnitudes, restore signs, and store the sum and difference. -/
def prepareCost (p : Params) (m d : ℕ) : ℕ :=
  2 * m * d * (42 + 2 * searchCost (p.Q d * p.C))

/-- Per coordinate, move and accumulate its gap. Per constraint, form the
multiplier, write the new weight, and accumulate it. Both proposals are charged. -/
def proposalCost (m d : ℕ) : ℕ := 12 * d + 16 * (2 * m * d)

/-- Besides the tables and proposals, the shared work charges twelve slots
per constraint to normalize the weights and rescale the two output arrays.
The scalar allowance covers the time factor, both scores, and their comparison. -/
def stepCost (p : Params) (m d : ℕ) : ℕ :=
  prepareCost p m d + 12 * (2 * m * d) + 2 * proposalCost m d + 24

structure State (m d : ℕ) where
  y : Fin d → ℝ
  W : Row m d → ℝ
  factor : ℝ
  localCost : ℕ
  calls : ℕ

def count (m d : ℕ) : ℝ := 2 * (m : ℝ) * d

def start (m d : ℕ) : State m d :=
  ⟨fun _ => 0, fun _ => 1 / count m d, 1, setupCost m d, 0⟩

variable {m d : ℕ}

def gaps (y : Fin d → ℝ) : ℝ := ∑ j, (1 - y j ^ 2)

def State.penalty (st : State m d) : ℝ := st.factor / (10 * d) * gaps st.y

def State.potential (st : State m d) : ℝ := (∑ r, st.W r) + st.penalty

/-- Each candidate carries the charge for the whole stage, including scoring
the other orientation. Only one candidate is retained. -/
def State.candidate (st : State m d) (p : Params) (out : Direction m d) (b : ℝ) : State m d :=
  { y := shift p st.y out.signs b
    W := fun r => st.W r * G p b (out.z r) (out.v r)
    factor := st.factor * p.scale
    localCost := st.localCost + stepCost p m d
    calls := st.calls + 1 }

def State.orient (st : State m d) (p : Params) (out : Direction m d) : State m d :=
  let plus := st.candidate p out 1
  let minus := st.candidate p out (-1)
  if plus.potential ≤ minus.potential then plus else minus

def step (p : Params) (choose : Oracle m d) (u : Bank m d) (st : State m d) : State m d :=
  let out := propose p choose u st.y st.W
  st.orient p out

def evolve (p : Params) (choose : Oracle m d) (u : Bank m d) : ℕ → State m d
  | 0 => start m d
  | t + 1 => step p choose u (evolve p choose u t)

/-- The final write of the selected mask costs `d` indexed writes. -/
def execute (p : Params) (choose : Oracle m d) (u : Bank m d) : State m d :=
  let st := evolve p choose u p.T
  { st with localCost := st.localCost + d }

def run (p : Params) (choose : Oracle m d) (u : Bank m d) : Fin d → ℝ :=
  (execute p choose u).y

end WalshSigns.Scan.Outer
