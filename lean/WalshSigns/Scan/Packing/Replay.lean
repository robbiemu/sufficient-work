module

public import WalshSigns.Scan.Packing.Power
public meta import WalshSigns.Scan.Packing.Power

/-! # Exact integer fixtures

The nonsymmetric sign matrix distinguishes a transpose product from a forward
one. These computations exercise the integer algorithm, including prime powers,
the two tree passes, signed reductions, and the indexed scatter.

From the Lean package directory, run
`lake --wfail build WalshSigns.Scan.Packing.Replay`.
This checks the expected values by kernel reduction. To replay the executable
and print the results even on a warm build, run
`lake env lean -DwarningAsError=true WalshSigns/Scan/Packing/Replay.lean`.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing.Replay

def primes (i : Fin 2) : ℕ := if i = 0 then 2 else 3

def matrix : Rows (Fin 2) (Fin 2) :=
  ⟨fun _ _ => 1, fun i j => if i = 1 ∧ j = 0 then -1 else 1⟩

def transposed : Rows (Fin 2) (Fin 2) :=
  ⟨fun _ _ => 1, fun i j => matrix.one j i⟩

def labels : Rows (Fin 2) (Fin 2) := ⟨fun _ _ => 0, fun _ _ => 1⟩

def together : Blocks (Fin 2) (Fin 1) := ⟨fun _ => 0, fun _ => 1⟩

def columns : List ℤ :=
  let q := moduli 6 16 primes
  let t := prepare 8 1 q.out
  let x := encode t.out.codes matrix
  [q.out 0, q.out 1, t.out.codes.e 0, t.out.codes.e 1, (x.out 0).2, (x.out 1).2]

def squares (Y : Rows (Fin 2) (Fin 2)) : List ℤ :=
  let r := power 2 1 1 2 primes (tableEncoder Y) labels together
  [r.out 0 0, r.out 1 0, r.out 0 1, r.out 1 1]

theorem example_columns : columns = [64, 81, 3969, 1216, 2753, 5185] := by decide +kernel

theorem example_squares : squares matrix = [4, 0, 4, 0] := by decide +kernel

theorem example_reversed : squares transposed = [0, 4, 0, 4] := by decide +kernel

/-- The signed dot entries before grouping are `[3,1,0]`, `[-1,1,-2]`,
and `[3,-1,-2]`. Sending the outer two columns to one block and the middle
column to the other gives the respective block sums `(3,1)`, `(-3,1)`,
and `(1,-1)`. The three moduli occupy a four-leaf tree. -/
def mixed : List ℤ :=
  let p : Fin 3 → ℕ := fun i => if i = 0 then 2 else if i = 1 then 3 else 5
  let Y : Rows (Fin 3) (Fin 3) :=
    ⟨fun _ _ => 1, fun i j =>
      if i = 0 then 1 else if (i = 1 ∧ j = 1) ∨ (i = 2 ∧ j = 0) then 1 else -1⟩
  let X : Rows (Fin 1) (Fin 3) :=
    ⟨fun _ j => if j = 0 then 1 else if j = 1 then 0 else -1,
      fun _ j => if j = 0 then 2 else if j = 1 then -1 else 1⟩
  let s : Blocks (Fin 3) (Fin 2) :=
    ⟨fun j => if j = 1 then 1 else 0, fun j => if j = 1 then -1 else 1⟩
  let r := power 3 1 2 3 p (tableEncoder Y) X s
  let q := moduli 64 3456 p
  let t := Tree.build 2 (extend q.out)
  [q.out 0, q.out 1, q.out 2, extend q.out 3, t.out.root, r.out 0 0, r.out 1 0, r.out 2 0]

theorem odd_carry : mixed = [8192, 19683, 15625, 1, 2519424000000, 28, -26, 0] := by
  decide +kernel

/-- With a single row there are no internal nodes. The signed input is
negative before reduction. Omitting that column contributes zero. -/
def singleton (sign : ℤ) : ℤ :=
  let C : Rows (Fin 1) (Fin 1) := ⟨fun _ _ => 1, fun _ _ => -1⟩
  let D : Rows (Fin 1) (Fin 1) := ⟨fun _ _ => -1, fun _ _ => 1⟩
  let s : Blocks (Fin 1) (Fin 1) := ⟨fun _ => 0, fun _ => sign⟩
  (power 1 1 1 1 (fun _ => 2) (tableEncoder C) D s).out 0 0

theorem signed_and_omitted : singleton 1 = -2 ∧ singleton (-1) = 2 ∧ singleton 0 = 0 := by
  decide +kernel

def endpoints : List ℤ :=
  let z := fun (q : ℕ) (x : ℤ) => balance q (residue 3 x q).out
  [z 6 3, z 6 (-3), z 7 3, z 7 (-3)]

theorem strict_threshold : endpoints = [3, 3, 3, -3] := by decide +kernel

/-- An early inverse still pays the idle checks in the chosen schedule.
Both widths suffice for modulus 5. Four extra pairs cost 32 operations. -/
def schedule (b : ℕ) : ℕ × ℕ :=
  let r := inverse b 5 1
  (r.out, r.work)

theorem inverse_schedule : schedule 3 = (1,109) ∧ schedule 7 = (1,141) := by
  decide +kernel

/-- Reusable executable entry point for combined replays. -/
def run : IO Unit := do
  IO.println s!"selectors and packed columns {columns}"
  IO.println s!"transpose product {squares matrix}"
  IO.println s!"reversed matrix {squares transposed}"
  IO.println s!"odd tree and signed cubes {mixed}"
  IO.println s!"singleton and omission {[singleton 1, singleton (-1), singleton 0]}"
  IO.println s!"thresholds {endpoints}"
  IO.println s!"fixed inverse schedules {[schedule 3, schedule 7]}"

#eval run

end WalshSigns.Scan.Packing.Replay
