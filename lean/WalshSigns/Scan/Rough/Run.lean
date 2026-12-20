module

public import WalshSigns.Scan.Rough.Batch
public import WalshSigns.Scan.Rough.Potential
public import WalshSigns.Scan.Rough.Schedule

/-! The deterministic rough walk with a chronological trace of all subset calls.
The map table is supplied once. Each transition builds one table of bin totals,
then chooses signs using only that table and the current state. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

structure Round (q : ℕ) (R ι : Type) where
  batch : Batch q ι
  next : State R ι
  comparisons : ℕ

structure Run (q : ℕ) (R ι : Type) where
  state : State R ι
  trace : List (Batch q ι)
  comparisons : ℕ
  work : ℕ

variable {q : ℕ} {R ι : Type}

/-- Flatten in the order used to fill the answer vector. -/
def Run.calls (out : Run q R ι) : List (Finset ι) :=
  out.trace.flatMap fun b => (List.finRange q).map b

namespace Work

/- Each pass over rows and columns allows 64 operations per visited entry and for
loop setup. This includes indexed reads, writes, tests and loop control. The map
is a precomputed table. All calls to the subset routine itself are billed separately.

* Request pass per bin. Read position and bin, test both endpoints and equality,
  write the subset mask, and store the returned vector.
* One score per orientation. For each row and bin read the sum and sign, accumulate
  one squared increment and one product factor (at most two exponentials, one sign
  test, eight scalar arithmetic operations, two accumulations). The extra pass
  includes each row's base exponential, its contribution to the sum, and both
  possible moves per coordinate for the gap. Evaluate cosh by its exponential pair.
* A comparison also gets a pass per bin for copying and updating the sign table.
* Final passes sum the signed and squared increments, move coordinates, divide
  the time weight, and record the batch. The one-time pass covers initialization
  and output. Generating the schedule and bin orders is billed in the loop setup.
-/

def pass (m n : ℕ) := 64 * (m + n + 1)

def score (m n q : ℕ) := 2 * (q + 1) * pass m n

def round (m n q comparisons : ℕ) :=
  let scans := (q + 1) * pass m n
  scans + comparisons * (2 * score m n q + scans) + scans

def factor (L q : ℕ) := 64 * (1 + 12 * L * q ^ 2 * (q + 1) * (2 + 5 * q))

end Work

def temperature (L : ℕ) : ℝ := 4 * (L : ℝ) ^ 2

variable [Fintype R] [Fintype ι]

def transition (θ : ℝ) (query : Query R ι) (g : ι → Fin q) (s : State R ι) :
    Round q R ι :=
  let b := request g s.y
  let table := fetch query b
  let z := fun r (k : Fin q) => table[k] r
  let pick := choose (score θ g s z)
  ⟨b, advance g s z pick.signs, pick.comparisons⟩

def walk (θ : ℝ) (h : Maps q ι) (query : Query R ι) :
    List (Fin q) → State R ι → Run q R ι
  | [], s => ⟨s, [], 0, Work.pass (Fintype.card R) (Fintype.card ι)⟩
  | t :: ts, s =>
    let first := transition θ query (h t) s
    let rest := walk θ h query ts first.next
    ⟨rest.state, first.batch :: rest.trace, first.comparisons + rest.comparisons,
      Work.round (Fintype.card R) (Fintype.card ι) q first.comparisons + rest.work⟩

def run (L : ℕ) (h : Maps q ι) (query : Query R ι) : Run q R ι :=
  walk (temperature L) h query (schedule L q) (initial R ι)

def solve (L : ℕ) (h : Maps q ι) (query : Query R ι) : ι → ℝ :=
  (run L h query).state.y

end WalshSigns.Scan.Rough
