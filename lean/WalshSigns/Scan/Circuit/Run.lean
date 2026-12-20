module

public import WalshSigns.Scan.Circuit.Program
public import Mathlib.Algebra.BigOperators.Fin

/-!
# Forward and transposed applications

Both passes use a single array with one slot per signal. A proof `h : n ≤ N`
views its first `n` cells in a buffer of capacity `N`. Changing the active
prefix entails no copy. In the indexed model `Vector.set` writes one slot.
Only initialization and input/output traverse arrays. At a gate we visit its
list of edges, including every repeated incidence.
-/

@[expose] public section

namespace WalshSigns.Scan.Circuit

variable {K : Type} {d n N : ℕ}

@[noinline] def read (h : n ≤ N) (v : Vector K N) (j : Fin n) : K :=
  v[j.val]'(Nat.lt_of_lt_of_le j.isLt h)

def addAt [Add K] (h : n ≤ N) (v : Vector K N) (j : Fin n) (a : K) : Vector K N :=
  v.set j.val (read h v j + a) (Nat.lt_of_lt_of_le j.isLt h)

variable [Zero K] [Add K] [Mul K]

/-- Per edge, allow the list test and advance, two descriptor fields, a
signal read, a multiplication and the addition into the accumulator. -/
def gather (h : n ≤ N) (v : Vector K N) : List (Edge K n) → Run K
  | [] => ⟨0, 2⟩
  | e :: es =>
    let r := gather h v es
    ⟨r.out + e.coeff * read h v e.source, r.work + 10⟩

/-- Traverse earlier gates first. The input case initializes the entire
signal array. Each gate pays for its descriptor, traversal and output write. -/
def Gates.eval (x : Fin d → K) : {n : ℕ} → Gates K d n → n ≤ N → Run (Vector K N)
  | _, .inputs, _ =>
    ⟨Vector.ofFn (fun i => if hi : i.val < d then x ⟨i.val, hi⟩ else 0), 4 + 6*N⟩
  | n+1, .gate prev edges, h =>
    let v := prev.eval x (Nat.le_of_lt h)
    let a := gather (Nat.le_of_lt h) v.out edges
    ⟨v.out.set n a.out h, v.work + a.work + 10⟩

/-- Read the output addresses and their signal values, writing a fresh
vector in output order. -/
def forwardRun (c : ProgramData K d) (x : Fin d → K) : Run (Vector K d) :=
  let v := c.gates.eval x le_rfl
  ⟨Vector.ofFn (fun k => read le_rfl v.out c.output[k.val]), v.work + 4 + 6*d⟩

def forward (c : ProgramData K d) (x : Fin d → K) : Fin d → K :=
  read le_rfl (forwardRun c x).out

def forwardWork (c : ProgramData K d) (x : Fin d → K) : ℕ := (forwardRun c x).work

/-- Initialize all signal weights to zero, then add each output weight
to its designated signal. Each visit also pays for generating its index. -/
def seed (output : Vector (Fin n) d) (w : Fin d → K) : List (Fin d) → Run (Vector K n)
  | [] => ⟨Vector.ofFn (fun _ => 0), 4 + 4*n⟩
  | k :: ks =>
    let r := seed output w ks
    ⟨addAt le_rfl r.out output[k.val] (w k), r.work + 14⟩

/-- The reverse update reads both edge fields and the old weight, multiplies,
adds and writes the new weight. The gate weight `t` is read once per gate. -/
def scatter (h : n ≤ N) (w : Vector K N) (t : K) : List (Edge K n) → Run (Vector K N)
  | [] => ⟨w, 2⟩
  | e :: es =>
    let r := scatter h w t es
    ⟨addAt h r.out e.source (e.coeff * t), r.work + 12⟩

/-- Eliminate the last gate before visiting any earlier gate. -/
def Gates.back : {n : ℕ} → Gates K d n → n ≤ N → Vector K N → Run (Vector K N)
  | _, .inputs, _, w => ⟨w, 2⟩
  | n+1, .gate prev edges, h, w =>
    let a := scatter (Nat.le_of_lt h) w w[n] edges
    let r := prev.back (Nat.le_of_lt h) a.out
    ⟨r.out, a.work + r.work + 10⟩

/-- Copy out the final input weights, including unused inputs. -/
def transposeRun (c : ProgramData K d) (w : Fin d → K) : Run (Vector K d) :=
  let z := seed c.output w (List.finRange d)
  let r := c.gates.back le_rfl z.out
  ⟨Vector.ofFn (read c.gates.input_le r.out), z.work + r.work + 4 + 6*d⟩

def transpose (c : ProgramData K d) (w : Fin d → K) : Fin d → K :=
  read le_rfl (transposeRun c w).out

def transposeWork (c : ProgramData K d) (w : Fin d → K) : ℕ := (transposeRun c w).work

end WalshSigns.Scan.Circuit
