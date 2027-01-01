module

public import Mathlib.Combinatorics.Matroid.Circuit

/-! The two blocks of labels and circuit covers by bipartite graphs. -/

@[expose] public section

namespace WalshCover

/-- Labels for the columns of the first block. -/
def left (ι : Type) : Set (ι ⊕ ι) := Set.range Sum.inl

/-- Labels for the columns of the identity block. -/
def right (ι : Type) : Set (ι ⊕ ι) := Set.range Sum.inr

/-- The tags separate the labels even if some represented vectors coincide. -/
theorem disjoint_sides (ι : Type) : Disjoint (left ι) (right ι) := by
  rw [Set.disjoint_left]
  rintro _ ⟨x, rfl⟩ ⟨y, h⟩
  contradiction

theorem union_sides (ι : Type) : left ι ∪ right ι = Set.univ := by
  ext v
  cases v <;> simp [left, right]

theorem ncard_left (ι : Type) [Fintype ι] : (left ι).ncard = Fintype.card ι := by
  rw [left, Set.ncard_range_of_injective Sum.inl_injective, Nat.card_eq_fintype_card]

theorem ncard_right (ι : Type) [Fintype ι] : (right ι).ncard = Fintype.card ι := by
  rw [right, Set.ncard_range_of_injective Sum.inr_injective, Nat.card_eq_fintype_card]

/-- Every circuit contains the endpoints of an edge of the graph with neighborhoods `N`. -/
def Covers {ι : Type} (M : Matroid (ι ⊕ ι)) (N : ι → Finset ι) : Prop :=
  ∀ C, M.IsCircuit C → ∃ x y, y ∈ N x ∧ Sum.inl x ∈ C ∧ Sum.inr y ∈ C

end WalshCover
