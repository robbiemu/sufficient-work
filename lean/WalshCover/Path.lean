module

public import WalshCover.Representation.Defs

/-!
# Alternating paths give graphs of left degree at most two

A path is a sequence of distinct vertices. We allow either starting side and do
not ask the path to visit every vertex. A circuit need only contain a consecutive
pair, in either order.
-/

@[expose] public section

namespace WalshCover

variable {ι : Type}

/-- Consecutive vertices lie in different bases. -/
def Alternates {m : ℕ} (v : Fin m → ι ⊕ ι) : Prop :=
  ∀ i j, i.val + 1 = j.val →
    (v i ∈ left ι ∧ v j ∈ right ι) ∨ (v i ∈ right ι ∧ v j ∈ left ι)

/-- The alternating path in the all-circuits question for our two disjoint blocks. -/
def HasAlternatingCover (M : Matroid (ι ⊕ ι)) : Prop :=
  ∃ (m : ℕ) (v : Fin m → ι ⊕ ι), Function.Injective v ∧ Alternates v ∧
    ∀ C, M.IsCircuit C → ∃ i j, i.val + 1 = j.val ∧ v i ∈ C ∧ v j ∈ C

section Neighbors

variable [Fintype ι] {m : ℕ} (v : Fin m → ι ⊕ ι)

/-- Use the same construction for positions one step ahead and one step behind. -/
private noncomputable def neighbors (step : Fin m → Fin m → Prop) (x : ι) : Finset ι := by
  classical
  exact Finset.univ.filter fun y => ∃ i j, step i j ∧ v i = .inl x ∧ v j = .inr y

private theorem mem_neighbors {step : Fin m → Fin m → Prop} {x y : ι} :
    y ∈ neighbors v step x ↔ ∃ i j, step i j ∧ v i = .inl x ∧ v j = .inr y := by
  simp [neighbors]

private theorem neighbors_card (hv : Function.Injective v) (step : Fin m → Fin m → Prop)
    (unique : ∀ i j k, step i j → step i k → j = k) (x : ι) :
    (neighbors v step x).card ≤ 1 := by
  classical
  rw [Finset.card_le_one]
  intro y hy z hz
  obtain ⟨i, j, hij, hi, hj⟩ := (mem_neighbors v).mp hy
  obtain ⟨i', k, hik, hi', hk⟩ := (mem_neighbors v).mp hz
  have : i = i' := hv (hi.trans hi'.symm)
  subst i'
  exact Sum.inr.inj (hj.symm.trans ((congrArg v (unique i j k hij hik)).trans hk))

/-- Each left vertex can see only its successor and its predecessor. -/
theorem HasAlternatingCover.graph {M : Matroid (ι ⊕ ι)} (h : HasAlternatingCover M) :
    ∃ N : ι → Finset ι, (∀ x, (N x).card ≤ 2) ∧ Covers M N := by
  classical
  obtain ⟨m, p, hp, halt, hcover⟩ := h
  let after := neighbors p (fun i j => i.val + 1 = j.val)
  let before := neighbors p (fun i j => j.val + 1 = i.val)
  refine ⟨fun x => after x ∪ before x, ?_, ?_⟩
  · intro x
    apply (Finset.card_union_le _ _).trans
    exact Nat.add_le_add
      (neighbors_card p hp _ (fun i j k hj hk => Fin.ext (hj.symm.trans hk)) x)
      (neighbors_card p hp _ (fun i j k hj hk => Fin.ext (Nat.add_right_cancel
        (hj.trans hk.symm))) x)
  · intro C hC
    obtain ⟨i, j, hij, hi, hj⟩ := hcover C hC
    rcases halt i j hij with ⟨⟨x, hx⟩, ⟨y, hy⟩⟩ | ⟨⟨y, hy⟩, ⟨x, hx⟩⟩
    · exact ⟨x, y, Finset.mem_union_left _ ((mem_neighbors p).mpr
        ⟨i, j, hij, hx.symm, hy.symm⟩), hx.symm ▸ hi, hy.symm ▸ hj⟩
    · exact ⟨x, y, Finset.mem_union_right _ ((mem_neighbors p).mpr
        ⟨j, i, hij, hx.symm, hy.symm⟩), hx.symm ▸ hj, hy.symm ▸ hi⟩

end Neighbors

end WalshCover
