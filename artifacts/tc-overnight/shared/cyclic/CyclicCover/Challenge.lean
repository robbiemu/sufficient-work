module

/-!
A mode is a pair of starts on a cyclic grid of d cells. The two intervals
have lengths a and b. Only indices below m are available to the selector.
-/

@[expose] public section

namespace CyclicCover

abbrev Layout := Nat → Nat × Nat
abbrev Selector := Nat → Nat → Nat

/-- Forward distance from the start to x, in cells. -/
def offset (d start x : Nat) : Nat := (x + (d - start % d)) % d

/-- Width zero is empty. A width of at least d covers the full cycle. -/
def Inside (d width start x : Nat) : Prop := offset d start x < width

def Hits (d a b : Nat) (layout : Layout) (i x y : Nat) : Prop :=
  Inside d a (layout i).1 x ∧ Inside d b (layout i).2 y

def Covers (d m a b : Nat) (layout : Layout) : Prop :=
  ∀ x, x < d → ∀ y, y < d → ∃ i, i < m ∧ Hits d a b layout i x y

def Bounds (d m a b : Nat) : Prop :=
  d ≤ a * (m * b / d) ∧ d ≤ b * (m * a / d)

instance (d m a b : Nat) : Decidable (Bounds d m a b) := by
  unfold Bounds
  infer_instance

def Selects (d m a b : Nat) (layout : Layout) (pick : Selector) : Prop :=
  ∀ x, x < d → ∀ y, y < d →
    pick x y < m ∧ Hits d a b layout (pick x y) x y

/-- A single layout and selector for d, m, b must work for every feasible a. -/
def Challenge (design : Nat → Nat → Nat → Layout)
    (locate : Nat → Nat → Nat → Selector) : Prop :=
  ∀ d m a b, 0 < d →
    ((∃ layout, Covers d m a b layout) ↔ Bounds d m a b) ∧
    (Bounds d m a b → Selects d m a b (design d m b) (locate d m b))

end CyclicCover
