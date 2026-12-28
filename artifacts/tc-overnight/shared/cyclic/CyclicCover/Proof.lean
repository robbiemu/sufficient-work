module

public import CyclicCover.Necessity
public import CyclicCover.Construction

/-! Exact criteria, construction, and Boolean feasibility test. -/

@[expose] public section

namespace CyclicCover

theorem Selects.covers {d m a b : Nat} {layout : Layout} {pick : Selector}
    (h : Selects d m a b layout pick) : Covers d m a b layout :=
  fun x hx y hy => ⟨pick x y, h x hx y hy⟩

theorem cover_iff (d m a b : Nat) (hd : 0 < d) :
    (∃ layout, Covers d m a b layout) ↔
      d ≤ a * (m * b / d) ∧ d ≤ b * (m * a / d) := by
  constructor
  · rintro ⟨layout, cover⟩
    exact necessary hd cover
  · exact fun bounds => ⟨design d m b, (sufficient hd bounds).covers⟩

theorem solve : Challenge design locate :=
  fun d m a b hd => ⟨cover_iff d m a b hd, sufficient hd⟩

def feasible (d m a b : Nat) : Bool := decide (Bounds d m a b)

theorem feasible_iff (d m a b : Nat) (hd : 0 < d) :
    feasible d m a b = true ↔ ∃ layout, Covers d m a b layout := by
  rw [feasible, decide_eq_true_iff]
  exact (cover_iff d m a b hd).symm

end CyclicCover
