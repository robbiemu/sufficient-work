module

public import ProbeLimits.Rank.Bound.Graph

/-! The separate uniform pilot in §5.2. Here the graph on the proxy ranks
has one edge per discordant pair and the test counts induced edges.
The recurrence is extended by zero to impossible sample sizes and edge counts. -/

@[expose] public section

namespace ProbeLimits.Pilot

open Finset Rank Rank.Bound

def hinge (e : Edges) (s : Pool) (j r : ℕ) : ℕ :=
  ∑ u ∈ s.powersetCard j, (r - (restrict e u).card)

/-- Delete one vertex. If it is universal it removes n edges, of which
j − 1 belong to the sample exactly when the vertex is selected. -/
def step (F : ℕ → ℕ → ℕ → ℕ) (n m j r : ℕ) : ℕ :=
  max (F m j r + if j = 0 then 0 else F m (j-1) r)
      (if n ≤ m then F (m-n) j r +
        (if j = 0 then 0 else F (m-n) (j-1) (r-(j-1))) else 0)

def B : ℕ → ℕ → ℕ → ℕ → ℕ
  | 0, m, j, r => if m = 0 ∧ j = 0 then r else 0
  | n+1, m, j, r => step (B n) n m j r

end ProbeLimits.Pilot
