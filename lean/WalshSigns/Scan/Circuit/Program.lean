module

public import Mathlib.Basic.Real.Basic

/-!
# Supplied linear circuits

Inputs occupy the first `d` cells. A gate extends the occupied prefix from
`n` to `n + 1`, writing cell `n`. Its predecessors can be any of the first
`n` cells. Each occurrence has its own scalar coefficient. An empty list
computes zero, and neither zero coefficients nor repetitions are removed.
Output addresses may repeat and may refer directly to inputs.
-/

@[expose] public section

namespace WalshSigns.Scan.Circuit

structure Edge (K : Type) (n : ℕ) where
  source : Fin n
  coeff : K

inductive Gates (K : Type) (d : ℕ) : ℕ → Type
  | inputs : Gates K d d
  | gate {n : ℕ} (prev : Gates K d n) (edges : List (Edge K n)) : Gates K d (n+1)

structure ProgramData (K : Type) (d : ℕ) where
  signals : ℕ
  gates : Gates K d signals
  output : Vector (Fin signals) d

/-- The representation in the theorem permits arbitrary real edge constants. -/
abbrev Program := ProgramData ℝ

variable {K : Type} {d n : ℕ}

def Gates.count : {n : ℕ} → Gates K d n → ℕ
  | _, .inputs => 0
  | _, .gate prev _ => prev.count + 1

def Gates.incidences : {n : ℕ} → Gates K d n → ℕ
  | _, .inputs => 0
  | _, .gate prev edges => prev.incidences + edges.length

theorem Gates.signals_eq (g : Gates K d n) : n = d + g.count := by
  induction g with
  | inputs => rfl
  | gate prev edges ih => exact congrArg Nat.succ ih

theorem Gates.input_le (g : Gates K d n) : d ≤ n :=
  (Nat.le_add_right d g.count).trans_eq g.signals_eq.symm

/-- A header, the input and output lists, one record per gate and one
address and one constant for *every* incoming edge. -/
def size (c : ProgramData K d) : ℕ :=
  1 + d + d + c.gates.count + 2 * c.gates.incidences

theorem dimension_le_size (c : ProgramData K d) : d ≤ size c := by
  unfold size
  omega

/-- The counter charges arithmetic, tests, indexing and storage in the
paper's unit-cost model. It is independent of the values of the scalars. -/
structure Run (α : Type) where
  out : α
  work : ℕ

/-- Copy each predecessor and coefficient. The allowance includes testing
the end of the list, reading, advancing and writing the records. -/
def loadEdges : List (Edge K n) → Run (List (Edge K n))
  | [] => ⟨[], 2⟩
  | e :: es =>
    let r := loadEdges es
    ⟨⟨e.source, e.coeff⟩ :: r.out, r.work + 10⟩

/-- Load the supplied topological list with the last gate accessible first.
The input addresses are implicit in their order. Charge their full list. -/
def Gates.load : {n : ℕ} → Gates K d n → Run (Gates K d n)
  | _, .inputs => ⟨.inputs, 4 + 4*d⟩
  | _, .gate prev edges =>
    let r := prev.load
    let e := loadEdges edges
    ⟨.gate r.out e.out, r.work + e.work + 10⟩

/-- Store the output addresses once, along with the reverse traversal order.
The cost of *obtaining* the supplied description is separate. -/
def prepare (c : ProgramData K d) : Run (ProgramData K d) :=
  let g := c.gates.load
  let dest := Vector.ofFn fun k : Fin d => c.output[k.val]
  ⟨⟨c.signals, g.out, dest⟩, g.work + 4 + 6*d⟩

def setupWork (c : ProgramData K d) : ℕ := (prepare c).work

theorem loadEdges_eq (es : List (Edge K n)) : (loadEdges es).out = es := by
  induction es <;> simp [loadEdges, *]

theorem Gates.load_eq (g : Gates K d n) : g.load.out = g := by
  induction g <;> simp [Gates.load, loadEdges_eq, *]

theorem prepare_eq (c : ProgramData K d) : (prepare c).out = c := by
  have h : (Vector.ofFn fun k : Fin d => c.output[k.val]) = c.output := by
    ext i hi
    simp
  simp only [prepare, Gates.load_eq, h]

end WalshSigns.Scan.Circuit
