module

public import WalshSigns.Scan.Direction
public import WalshSigns.Scan.Normalize
public import WalshSigns.Scan.Parameters
public import WalshSigns.Scan.Certificate

/-! # A uniform selector for the two representations

An access method builds a block evaluator from a prefix of the prime
list. Its one-time charge covers reading the supplied representation.
Acquiring a circuit, when needed, is a separate input to the cost bound.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open Outer (Bank Table)
open Parameters (compute L)
open Setup (inputBits cap)
open Packing (Run)

/-- Only the axis length and its construction enter the algorithm.
The mathematical sign table will be used in the specification. -/
structure Access (m d : ℕ) where
  rows : ℕ
  fits : rows ≤ 2 ^ inputBits m d
  load : ℕ
  make : (Fin rows → ℕ) → Evaluate.Engine m d

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

def Access.engine (r : Access m d) := r.make (Primes.first r.fits)

/-- B is the scale of the input representation plus the size of the bank.
The common construction uses at most d rows of codes in either case. -/
structure Access.Valid (r : Access m d) (A : Table d) (B : ℕ) : Prop where
  bank : m*d ≤ B
  short : r.rows ≤ d
  loading : r.load ≤ 256 * B
  evaluate : ∃ area ≤ 512 * B, Evaluate.Correct (cap hm hd) A r.engine r.rows area

/-- The checker reports a single bit for the entire bank. -/
structure Output (d : ℕ) where
  signs : Fin d → ℝ
  checked : Bool

/-- One pass for the squared norm and a second pass to divide or write
zeros. Include loop control, the square roots, setup of the cap and hash
constants, forming the sieve limits and selecting the axis order. -/
def prepareWork (m d : ℕ) :=
  128 + 32 * m * (d+1) + (compute m d).work + Padding.setupWork m d +
  (Setup.doubling (8*d+1)).2 + Primes.nextWork (Setup.start m d)

def Access.setup (r : Access m d) :=
  prepareWork m d + r.load + Primes.work (Primes.limit r.rows (inputBits m d))

/-- Initialize once. The walk and the independent degree-one check share
the bank, the layout tables, the sieve and the loaded access method. -/
def select (r : Access m d) (x : Bank m d) : Run (Output d) :=
  let p := compute m d
  let u := unitBank x
  let e := r.engine
  let ans := Outer.Meter.run p.value (Direction.routine hm hd e) u
  let cert := Certificate.run e u ans.out
  ⟨⟨ans.out, cert.out⟩, r.setup + ans.work + cert.work, max ans.peak cert.peak⟩

def Verified (A : Table d) (x : Bank m d) (o : Output d) : Prop :=
  Meets A x o.signs ∧ o.checked = true

end WalshSigns.Scan
