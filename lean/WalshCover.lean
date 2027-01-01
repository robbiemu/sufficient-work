module

public import WalshCover.Minor
public import WalshCover.Obstruction
public import WalshCover.Path
public import WalshCover.Representation

/-!
# Two bases with no alternating path covering all circuits

The ground set has two copies of the labels below `n`. Linear independence
is over the reals. Only the obstruction to hitting every support rectangle
uses binary rank.
-/

public section

namespace WalshCover

/-- A graph covering the circuits of the two blocks must give some left
vertex at least three distinct neighbors. Right degrees are unrestricted. -/
theorem three_neighbors {n : ℕ} (hn : 1609 ≤ n) (N : Fin n → Finset (Fin n))
    (h : Covers (columnMatroid (minor n)) N) : ∃ x, 3 ≤ (N x).card := by
  have hit := (covers_iff (minor n) N).mp h
  by_contra! hsmall
  exact no_hits hn (fun x => Nat.le_of_lt_succ (hsmall x)) hit

/-- The two real bases and both conclusions of the paper, for every rank from 1,609 on. -/
theorem counterexample (n : ℕ) (hn : 1609 ≤ n) :
    let M := columnMatroid (minor n)
    let L := left (Fin n)
    let R := right (Fin n)
    M.eRank = n ∧ Disjoint L R ∧ L ∪ R = M.E ∧ M.IsBase L ∧ M.IsBase R ∧
      (∀ N, Covers M N → ∃ x, 3 ≤ (N x).card) ∧ ¬ HasAlternatingCover M := by
  refine ⟨?_, disjoint_sides _, ?_, isBase_left _ (minor_det_ne_zero n),
    isBase_right _, three_neighbors hn, ?_⟩
  · rw [columnMatroid_rank, Fintype.card_fin]
  · rw [union_sides, columnMatroid_ground]
  · intro path
    obtain ⟨N, hdeg, hcover⟩ := path.graph
    obtain ⟨x, hx⟩ := three_neighbors hn N hcover
    exact (Nat.not_lt_of_ge hx) (Nat.lt_succ_of_le (hdeg x))

/-- The universal all-circuits assertion (P⁺) fails even for finite matroids.
Here the two bases can overlap. The path must alternate between their differences
and cover each circuit contained in their union. -/
theorem not_pPlus :
    ¬ (∀ (α : Type) [Fintype α] (M : Matroid α) (A B : Set α),
        M.IsBase A → M.IsBase B →
          ∃ (m : ℕ) (v : Fin m → α), Function.Injective v ∧
            (∀ i, v i ∈ (A \ B) ∪ (B \ A)) ∧
            (∀ i j, i.val + 1 = j.val →
              (v i ∈ A \ B ∧ v j ∈ B \ A) ∨ (v i ∈ B \ A ∧ v j ∈ A \ B)) ∧
            ∀ C, M.IsCircuit C → C ⊆ A ∪ B →
              ∃ i j, i.val + 1 = j.val ∧ v i ∈ C ∧ v j ∈ C) := by
  intro universal
  obtain ⟨_, _, hu, hl, hr, _, hpath⟩ := counterexample 1609 (by decide)
  obtain ⟨m, v, hv, _, halt, hcover⟩ := universal _ _ _ _ hl hr
  apply hpath
  refine ⟨m, v, hv, ?_, ?_⟩
  · intro i j hij
    rcases halt i j hij with h | h
    · exact .inl ⟨h.1.1, h.2.1⟩
    · exact .inr ⟨h.1.1, h.2.1⟩
  · intro C hC
    exact hcover C hC (hu.symm ▸ hC.subset_ground)

end WalshCover
