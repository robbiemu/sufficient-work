module

import WalshCover

/-!
Re-state the two conclusions without using the project's definitions of
a cover or an alternating path. This also pins the ground set, the matrix,
the field, and the two bases independently of the axiom audit.
-/

open WalshCover

section Correspondence

variable {n : ℕ}

/-- The real table used in the statement is the specified binary prefix. -/
example (x y : Fin n) :
    minor n y x = (-1 : ℝ) ^ (x.val.bitIndices.toFinset ∩ y.val.bitIndices.toFinset).card :=
  rfl

example (S : Set (Fin n ⊕ Fin n)) :
    (columnMatroid (minor n)).Indep S ↔ LinearIndepOn ℝ
      (Sum.elim (fun x y => minor n y x)
        (fun i j => if j = i then (1 : ℝ) else 0)) S :=
  Iff.rfl

example (A : Matrix (Fin n) (Fin n) ℝ) (N : Fin n → Finset (Fin n)) :
    (∀ C, (columnMatroid A).IsCircuit C →
      ∃ x y, y ∈ N x ∧ Sum.inl x ∈ C ∧ Sum.inr y ∈ C) ↔
    ∀ f : Fin n → ℝ, f ≠ 0 → ∃ x y, y ∈ N x ∧ f x ≠ 0 ∧ (A.mulVec f) y ≠ 0 :=
  covers_iff A N

/-- The statement about covers is nonvacuous. Watching every cell always works here. -/
example (n : ℕ) : Covers (columnMatroid (minor n)) (fun _ => Finset.univ) := by
  apply (covers_iff _ _).mpr
  intro f hf
  have hout := (Matrix.mulVec_injective_of_det_ne_zero (minor_det_ne_zero n)).ne hf
  rw [Matrix.mulVec_zero] at hout
  obtain ⟨x, hx⟩ := Function.ne_iff.mp hf
  obtain ⟨y, hy⟩ := Function.ne_iff.mp hout
  exact ⟨x, y, Finset.mem_univ _, hx, hy⟩

end Correspondence

/-- No degree limit on the right, no starting-side or spanning condition on the path. -/
example (n : ℕ) (hn : 1609 ≤ n) :
    let M := columnMatroid (minor n)
    let L : Set (Fin n ⊕ Fin n) := Set.range Sum.inl
    let R : Set (Fin n ⊕ Fin n) := Set.range Sum.inr
    M.eRank = n ∧ Disjoint L R ∧ L ∪ R = M.E ∧ M.IsBase L ∧ M.IsBase R ∧
      (∀ N : Fin n → Finset (Fin n),
        (∀ C, M.IsCircuit C → ∃ x y, y ∈ N x ∧ Sum.inl x ∈ C ∧ Sum.inr y ∈ C) →
        ∃ x, 3 ≤ (N x).card) ∧
      ¬ ∃ (m : ℕ) (v : Fin m → Fin n ⊕ Fin n), Function.Injective v ∧
        (∀ i j, i.val + 1 = j.val →
          (v i ∈ L ∧ v j ∈ R) ∨ (v i ∈ R ∧ v j ∈ L)) ∧
        ∀ C, M.IsCircuit C → ∃ i j, i.val + 1 = j.val ∧ v i ∈ C ∧ v j ∈ C :=
  counterexample n hn
