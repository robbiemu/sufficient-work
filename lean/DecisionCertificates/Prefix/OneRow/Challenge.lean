module

public import DecisionCertificates.Prefix.Solves

/-! One retained row for the C2 rule of drafts/tc-one-row.md. Inputs
are exact rational activations in their original units. Weight residuals
are already multiplied by the fixed positive row scale W in Row.residuals.
The challenge concerns (1), (3), sequential codes and exact continuation.
It does not specify machine arithmetic, bit costs or execution times. -/

@[expose] public section

namespace DecisionCertificates.Prefix.OneRow

open Coefficients

variable {n d j : Nat}

/-- Retain the first sample and discard the other n samples. -/
def first (A : Columns (n + 1) d) : Vec d := fun k => A k 0

def rest (A : Columns (n + 1) d) : Columns n d := fun k i => A k i.succ

def l1 : {d : Nat} → Vec d → Rat
  | 0, _ => 0
  | _ + 1, r => (r 0).abs + l1 (fun k => r k.succ)

/-- Compute each discarded row's absolute sum once. -/
def totals (R : Columns n d) : Vec n :=
  unpack (Vector.ofFn (fun i => l1 (fun k => R k i)))

def budget (R : Columns n d) (L : Vec n) (k : Fin d) : Rat :=
  dot (fun i => (R k i).abs) (fun i => L i - (R k i).abs)

/-- The diagonal bₖ is the squared norm of column k of R.
The parameter ρ is the ridge, specialized to ‖A‖²/(50d) below. -/
def ColumnsOK (ρ : Rat) (R : Columns n d) (L : Vec n) : Prop :=
  ∀ k, (ρ + normSq (R k) - 1).abs + budget R L k ≤ 1 / 20

instance (ρ : Rat) (R : Columns n d) (L : Vec n) : Decidable (ColumnsOK ρ R L) := by
  unfold ColumnsOK
  infer_instance

def Check (ρ : Rat) (R : Columns n d) : Prop := ColumnsOK ρ R (totals R)

instance (ρ : Rat) (R : Columns n d) : Decidable (Check ρ R) :=
  inferInstanceAs (Decidable (ColumnsOK ρ R (totals R)))

structure Summary (d : Nat) where
  y : Vec d
  ok : Bool

def summarize (A : Columns (n + 1) d) : Summary d :=
  ⟨unpack (Vector.ofFn (first A)), decide (Check (energy A / c2Factor d) (rest A))⟩

/-! ## Row-by-row construction

The semantic definition above can hold n discarded row totals. The
streaming version keeps two length-d accumulators. It copies the current
row once and uses its absolute sum for every column. -/

def sumEntries (x : Vec d) : Rat := (List.ofFn x).foldr (· + ·) 0

def sumSquares (x : Vec d) : Rat := sumEntries (fun i => x i ^ 2)

structure Totals (d : Nat) where
  diagonal : Vector Rat d
  offDiag : Vector Rat d

def Totals.empty (d : Nat) : Totals d :=
  ⟨Vector.ofFn (fun _ => 0), Vector.ofFn (fun _ => 0)⟩

def Totals.add (a : Totals d) (r : Vec d) : Totals d :=
  let L := sumEntries (fun i => (r i).abs)
  ⟨Vector.ofFn (fun k => unpack a.diagonal k + r k ^ 2),
   Vector.ofFn (fun k => unpack a.offDiag k + (r k).abs * (L - (r k).abs))⟩

def accumulate (R : Columns n d) (i : Nat) (a : Totals d) : Nat → Totals d
  | 0 => a
  | t + 1 =>
    if hi : i < n then
      let r := unpack (Vector.ofFn (fun k => R k ⟨i, hi⟩))
      accumulate R (i + 1) (a.add r) t
    else a

def Totals.Valid (ρ : Rat) (a : Totals d) : Prop :=
  ∀ k, (ρ + unpack a.diagonal k - 1).abs + unpack a.offDiag k ≤ 1 / 20

instance (ρ : Rat) (a : Totals d) : Decidable (a.Valid ρ) := by
  unfold Totals.Valid
  infer_instance

def build (A : Columns (n + 1) d) : Summary d :=
  let y := unpack (Vector.ofFn (first A))
  let a := accumulate (rest A) 0 (Totals.empty d) n
  let E := sumSquares y + sumEntries (unpack a.diagonal)
  ⟨y, decide (a.Valid (E / c2Factor d))⟩

def SetupChallenge : Prop :=
  ∀ {n d : Nat} (A : Columns (n + 1) d), build A = summarize A

/-- Raw weights set the grid width W to their maximum magnitude.
An all-zero row gets the conventional positive width one. -/
def peak (x : Vec d) : Rat := (List.ofFn x).foldr (fun w a => max w.abs a) 0

def raw (x : Vec d) : Row :=
  let p := peak x
  ⟨fun j => if hj : j < d then x ⟨j, hj⟩ else 0, if p = 0 then 1 else p⟩

def Grid (x : Vec d) (row : Row) : Prop :=
  0 < row.W ∧ (∀ i : Fin d, row.b i.val = x i ∧ (x i).abs ≤ row.W) ∧
    (((∀ i, x i = 0) ∧ row.W = 1) ∨
      ∃ i, x i ≠ 0 ∧ row.W = (x i).abs)

/-- W controls arithmetic in the reader. The physical unit is one on
zero rows, where every normalized weight vanishes for any positive W. -/
def gridUnit (x : Vec d) : Rat := if peak x = 0 then 1 else peak x / 3

def InGridUnits (x : Vec d) (row : Row) : Prop :=
  0 < gridUnit x ∧
    ∀ i : Fin d, 3 * row.b i.val / row.W = x i / gridUnit x

def front (y : Vec d) (hj : j < d) : Vec j := fun i => y ⟨i.val, by omega⟩

def back (y : Vec d) (hj : j < d) : Vec (d - (j + 1) + 1) :=
  fun i => y ⟨j + i.val, by omega⟩

/-- In units scaled by W the minimizer of the proxy is
−v y_T/(1+s), with v = y_Fᵀf and s = ‖y_T‖². -/
def proxy (v : Rat) {m : Nat} (y : Vec m) : Vec m :=
  fun i => (-v / (1 + normSq y)) * y i

/-- Equation (3). F and v are computed with residuals scaled by W.
Dividing at the end converts the center and squared radius to grid units. -/
def interval (w W y s v F : Rat) : Rat × Rat :=
  ((3 * w + (-v / (1 + s)) * y) / W, (4 * F + v ^ 2) / (4 * 19 ^ 2 * W ^ 2))

/-- An invalid matrix bit forces abstention at the first post-direct
test. No discarded sample is consulted after constructing the summary. -/
def read (S : Summary d) (row : Row) (p : Codes) : Rat × Rat :=
  if S.ok then
    if hj : p.length < d then
      let f := row.residuals p
      interval (row.b p.length) row.W (S.y ⟨p.length, hj⟩)
        (normSq (back S.y hj)) (dot (front S.y hj) f) (normSq f)
    else (1 / 2, 0)
  else (1 / 2, 0)

def estimate (S : Summary d) (row : Row) : Sketch :=
  Squared.sketch (fun p => (read S row p).1) (fun p => (read S row p).2)

/-! ## Stateful reader

The three rational accumulators are the suffix energy s, the frozen
projection v and the frozen energy F. Codes are accumulated in reverse.
The returned count includes the direct first coordinate and any failed
margin test. It excludes the initial norm pass over the retained vector. -/

structure State where
  s : Rat
  v : Rat
  F : Rat

def State.advance (a : State) (y w W : Rat) (q : Int) : State :=
  let r := W * (q : Rat) - 3 * w
  ⟨a.s - y ^ 2, a.v + y * r, a.F + r ^ 2⟩

structure Result where
  codes : Codes
  examined : Nat

def scan (S : Summary d) (row : Row) (a : State) (i : Nat) (rev : Codes) : Nat → Result
  | 0 => ⟨rev.reverse, i⟩
  | fuel + 1 =>
    if h : i < d then
      let y := S.y ⟨i, h⟩
      let w := row.b i
      let b := interval w row.W y a.s a.v a.F
      if Squared.Passes b.1 b.2 then
        let q := code b.1
        scan S row (a.advance y w row.W q) (i + 1) (q :: rev) fuel
      else ⟨rev.reverse, i + 1⟩
    else ⟨rev.reverse, i⟩

def run (S : Summary d) (row : Row) : Result :=
  if h : 0 < d then
    let w := row.b 0
    let q := code (3 * w / row.W)
    if S.ok then
      let a : State := ⟨sumSquares S.y, 0, 0⟩
      scan S row (a.advance (S.y ⟨0, h⟩) w row.W q) 1 [q] (d - 1)
    else ⟨[q], 1⟩
  else ⟨[], 0⟩

/-- Operational equivalence for every supplied summary, independent
of its validity. The certificate below uses the actual summarizer. -/
def ReaderChallenge : Prop :=
  ∀ {d : Nat} (S : Summary d) (row : Row),
    let r := run S row
    r.codes = screen (3 * row.b 0 / row.W) (estimate S row) d ∧
      r.examined = if S.ok then min d (r.codes.length + 1) else min d 1

/-- The full solve and the reader share the same activations, prefix,
grid and order. The bound is required even for unsuccessful cell tests
and arbitrary frozen codes. -/
def Enclosure : Prop :=
  ∀ {n d : Nat} (A : Columns (n + 1) d) (row : Row),
    0 < energy A → 0 < row.W →
    Check (energy A / c2Factor d) (rest A) →
    ∀ p : Codes, p.length < d →
      let b := read (summarize A) row p
      (row.full A p - b.1) ^ 2 ≤ b.2

/-- Includes matrix-test failure and a shared restart at any earlier cut. -/
def Challenge : Prop :=
  Enclosure ∧
  ∀ {n d : Nat} (A : Columns (n + 1) d) (row : Row),
    0 < energy A → 0 < row.W →
    let full := row.full A
    let sketch := estimate (summarize A) row
    let p := screen (3 * row.b 0 / row.W) sketch d
    Certified full sketch d p ∧
      ∀ k, k ≤ p.length → fallback full d k p = dense full d

/-- Starting with the actual raw weights and activation matrix,
a positive activation energy is the only remaining input condition. -/
def RawChallenge : Prop :=
  ∀ {n d : Nat} (A : Columns (n + 1) d) (x : Vec d), 0 < energy A →
    let S := build A
    let row := raw x
    let r := run S row
    Grid x row ∧ InGridUnits x row ∧
      Certified (row.full A) (estimate S row) d r.codes ∧
      r.examined ≤ d ∧
      ∀ k, k ≤ r.codes.length → fallback (row.full A) d k r.codes = dense (row.full A) d

end DecisionCertificates.Prefix.OneRow
