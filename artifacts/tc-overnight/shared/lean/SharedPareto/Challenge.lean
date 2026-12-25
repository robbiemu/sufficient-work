module

/-!
One shared choice per independent row or tile. Each entry lists both losses
in the order (first product, second product). Losses add across rows. Fixed
positive units per product allow exact integer tables, including dyadic data.
-/

@[expose] public section

namespace SharedPareto

@[ext] structure Cost where
  first : Nat
  second : Nat
  deriving Repr, DecidableEq

abbrev Row := List Cost
abbrev Table := List Row

def Cost.add (x y : Cost) : Cost :=
  ⟨x.first + y.first, x.second + y.second⟩

def Cost.NoWorse (x y : Cost) : Prop :=
  x.first ≤ y.first ∧ x.second ≤ y.second

instance (x y : Cost) : Decidable (x.NoWorse y) := by
  unfold Cost.NoWorse
  infer_instance

/-- Exactly one zero-based index per row. A missing or invalid choice fails. -/
def evaluate : Table → List Nat → Option Cost
  | [], [] => some ⟨0, 0⟩
  | row :: rows, i :: rest => do
    let c ← row[i]?
    let d ← evaluate rows rest
    return c.add d
  | _, _ => none

structure Point where
  cost : Cost
  choices : List Nat
  deriving Repr, DecidableEq

def Valid (rows : Table) (p : Point) : Prop :=
  evaluate rows p.choices = some p.cost

/-- Equal costs from distinct witnesses represent the same Pareto point. -/
def Pareto (rows : Table) (c : Cost) : Prop :=
  (∃ w, evaluate rows w = some c) ∧
  ∀ w d, evaluate rows w = some d → d.NoWorse c → d = c

/-- Increasing second loss, strictly decreasing first loss. -/
def Before (p q : Point) : Prop :=
  p.cost.second < q.cost.second ∧ q.cost.first < p.cost.first

structure ExactFrontier (rows : Table) (xs : List Point) : Prop where
  ordered : xs.Pairwise Before
  attained : ∀ p ∈ xs, Valid rows p
  exact : ∀ c, c ∈ xs.map Point.cost ↔ Pareto rows c

/-- Any decidable downward-closed test on the second loss. It may accept
all losses, or none. An inclusive rational threshold is one example. -/
structure Budget where
  fits : Nat → Prop
  dec : ∀ n, Decidable (fits n)
  lower : ∀ {m n}, m ≤ n → fits n → fits m

instance (b : Budget) (n : Nat) : Decidable (b.fits n) := b.dec n

def Budget.atMost (limit : Rat) : Budget where
  fits n := (n : Rat) ≤ limit
  dec _ := inferInstance
  lower h hn := Rat.le_trans (Rat.natCast_le_natCast.mpr h) hn

/-- The lower bound ranges over all valid choices, including any that
were discarded during construction. -/
def Certificate (valid : Point → Prop) (b : Budget) : Option Point → Prop
  | none => ∀ q, valid q → ¬ b.fits q.cost.second
  | some p => valid p ∧ b.fits p.cost.second ∧
      ∀ q, valid q → b.fits q.cost.second → p.cost.first ≤ q.cost.first

def Challenge (build : Table → List Point) (query : List Point → Budget → Option Point) : Prop :=
  ∀ rows, ExactFrontier rows (build rows) ∧
    ∀ budget, Certificate (Valid rows) budget (query (build rows) budget)

end SharedPareto
