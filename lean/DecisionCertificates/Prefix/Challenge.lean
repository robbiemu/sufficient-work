module

/-! C2 fixed-order rounding in rowwise grid units. The exact scalar and the
sketch interval are functions of the codes already frozen for one row.

With rational weights, Gram entries and positive rational damping, exact
nonsingular suffix solves give rational scalars, as in the reference path
of scripts/exact_tc_c2_schur.py. Irrational interval endpoints may be
bounded outward by rationals. The caller supplies the enclosure proof.
This module does not verify the linear solves, sketch or FP64 guards. -/

@[expose] public section

namespace DecisionCertificates.Prefix

/-- Nearest integer clipped to [-3, 3]. The alternating strict and weak
comparisons give the even code at every half-integer boundary. -/
def code (x : Rat) : Int :=
  if x < -5 / 2 then -3
  else if x ≤ -3 / 2 then -2
  else if x < -1 / 2 then -1
  else if x ≤ 1 / 2 then 0
  else if x < 3 / 2 then 1
  else if x ≤ 5 / 2 then 2
  else 3

/-- A rational enclosure may include outward rounding or a guard in its radius. -/
structure Band where
  center : Rat
  radius : Rat

def Band.Contains (b : Band) (x : Rat) : Prop :=
  b.center - b.radius ≤ x ∧ x ≤ b.center + b.radius

/-- The radius must be smaller than the distance to each finite boundary.
The bottom and top cells extend indefinitely on their outer side. -/
def Band.StrictMargin (b : Band) : Prop :=
  let q := code b.center
  0 ≤ b.radius ∧
  (q = -3 ∨ b.radius < b.center - ((q : Rat) - 1 / 2)) ∧
  (q = 3 ∨ b.radius < (q : Rat) + 1 / 2 - b.center)

instance (b : Band) : Decidable b.StrictMargin := by
  unfold Band.StrictMargin
  infer_instance

abbrev Codes := List Int

/-- In C2, at prefix p the next scalar is wₜ + zₜ, where z minimizes
the damped full-Gram quadratic on the free suffix with residuals p − w
frozen on the prefix. The row, order, grid and damping remain fixed. -/
abbrev Next := Codes → Rat

abbrev Sketch := Codes → Band

/-- Reference path through the first n coordinates. -/
def dense (full : Next) : Nat → Codes
  | 0 => []
  | n + 1 =>
    let p := dense full n
    p ++ [code (full p)]

/-- Stop immediately when strict clearance fails. -/
def screenFrom (estimate : Sketch) (p : Codes) : Nat → Codes
  | 0 => p
  | n + 1 =>
    let b := estimate p
    if b.StrictMargin then screenFrom estimate (p ++ [code b.center]) n else p

/-- With no frozen residuals, round the initial weight directly, even at a tie. -/
def screen (first : Rat) (estimate : Sketch) : Nat → Codes
  | 0 => []
  | n + 1 => screenFrom estimate [code first] n

/-- Apply n exact steps, conditioning each on the actual codes so far. -/
def resume (full : Next) (p : Codes) : Nat → Codes
  | 0 => p
  | n + 1 => resume full (p ++ [code (full p)]) n

/-- Complete rows are reused. Unfinished rows restart at the shared cut k,
possibly earlier than their own first failure. -/
def fallback (full : Next) (d k : Nat) (p : Codes) : Codes :=
  if p.length = d then p else resume full (p.take k) (d - k)

def PassedBefore (full : Next) (estimate : Sketch) (k : Nat) : Prop :=
  ∀ j, 0 < j → j < k → (estimate (dense full j)).StrictMargin

/-- The numerical obligation concerns only the next damped full-Gram scalar
on reachable nonempty exact prefixes whose current test passes.
At a sketch cap or failed solve, a band such as ⟨1/2, 0⟩ always abstains. -/
def EnclosesFullGram (full : Next) (estimate : Sketch) (d : Nat) : Prop :=
  ∀ k, 0 < k → k < d → PassedBefore full estimate k →
    let p := dense full k
    (estimate p).StrictMargin → (estimate p).Contains (full p)

/-- Agreement with the reference up to and excluding the first failed test,
or through all d coordinates if every test passed. -/
structure Certified (full : Next) (estimate : Sketch) (d : Nat) (p : Codes) : Prop where
  bound : p.length ≤ d
  agrees : p = dense full p.length
  passed : PassedBefore full estimate p.length
  stopped : p.length < d → 0 < p.length ∧ ¬ (estimate p).StrictMargin

/-- Conditional certificate and shared exact fallback for one row. For a batch,
choose k to be the minimum of all screened lengths. -/
def Challenge : Prop :=
  (∀ (b : Band) (x : Rat), b.Contains x → b.StrictMargin → code x = code b.center) ∧
  ∀ (full : Next) (estimate : Sketch) (d : Nat) (first : Rat),
    full [] = first → EnclosesFullGram full estimate d →
    let p := screen first estimate d
    Certified full estimate d p ∧
      ∀ k, k ≤ p.length → fallback full d k p = dense full d

end DecisionCertificates.Prefix
