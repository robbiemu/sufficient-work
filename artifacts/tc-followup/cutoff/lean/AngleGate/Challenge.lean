module

/-!
One visible prefix and a future query. All squared lengths and dots
are integers in one common unit. A positive rational cosine cutoff
is specified by its squared numerator absorbed into target T and
squared denominator B. For a quarter, B = 16 and T is the query energy.
-/

@[expose] public section

namespace AngleGate

structure Stage where
  dot : Int
  norm : Int
  remaining : Int
  deriving Repr

/-- Positive scale permits clearing a denominator in a completion.
    Its residual dot is z/k and squared norm is r/(k*k). -/
structure Tail where
  k : Int
  z : Int
  r : Int
  deriving Repr

def Compatible (s : Stage) (t : Tail) : Prop :=
  0 < t.k ∧ 0 ≤ t.r ∧ t.z*t.z ≤ s.remaining*t.r

def Valid (s : Stage) : Prop := 0 < s.norm ∧ 0 ≤ s.remaining

def exact (B T a d : Int) : Bool :=
  decide (0 < a ∧ T*d < B*(a*a))

def answer (B T : Int) (s : Stage) (t : Tail) : Bool :=
  exact B T (t.k*s.dot+t.z) (t.k*t.k*s.norm+t.r)

/-- A missing or malformed report cannot cause a rejection. -/
def reject (B T : Int) (s : Stage) : Bool :=
  let m := max s.dot 0
  decide (0 < B ∧ 0 < T ∧ 0 < s.norm ∧ 0 ≤ s.remaining ∧
    B*(m*m + s.remaining*s.norm) ≤ T*s.norm)

/-- Necessity uses explicit completions of rank at most one in the
    hidden block. The hidden query can also be zero. -/
def Aligned (s : Stage) (t : Tail) : Prop :=
  Compatible s t ∧ t.z*t.z = s.remaining*t.r

def SharpChallenge : Prop :=
  ∀ (B T : Int) (s : Stage), 0 < B → 0 < T → Valid s →
    (reject B T s = true ↔ ∀ t : Tail, Compatible s t → answer B T s t = false) ∧
    (∃ t : Tail, Aligned s t ∧ answer B T s t = false) ∧
    (reject B T s = false → ∃ t : Tail, Aligned s t ∧ answer B T s t = true)

end AngleGate
