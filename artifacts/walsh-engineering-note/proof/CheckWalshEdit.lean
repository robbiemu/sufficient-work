module

import WalshEdit
meta import ManuscriptAudit

run_cmd ManuscriptAudit.check `WalshCover
run_cmd ManuscriptAudit.check `WalshEdit

#print axioms WalshEdit.missed_pair
#print axioms WalshEdit.missed_edit

/- Restate the conclusion using literal Walsh entries and cellwise edits. -/
example (n : ℕ) (hn : 1609 ≤ n) (N : Fin n → Finset (Fin n))
    (hdeg : ∀ c, (N c).card ≤ 2) :
    let W : Matrix (Fin n) (Fin n) ℝ := Matrix.of fun y c =>
      (-1 : ℝ) ^ (c.val.bitIndices.toFinset ∩ y.val.bitIndices.toFinset).card
    ∃ B : Matrix (Fin n) (Fin n) ℝ, B ≠ W ∧ (∀ c y, y ∈ N c → B y c = W y c) ∧
      ((∃ x, ∀ y c, B y c = if c = x then -W y x else W y c) ∨
       ∃ x z, x ≠ z ∧
         ((∀ y c, B y c = if c = x then W y z else if c = z then W y x else W y c) ∨
          (∀ y c, B y c = if c = x then -W y z else if c = z then -W y x else W y c))) := by
  intro W
  obtain ⟨B, edit, diff, seen⟩ := WalshEdit.missed_edit hn N hdeg
  refine ⟨B, diff, seen, ?_⟩
  change WalshEdit.Allowed W B at edit
  rcases edit with ⟨x, rfl⟩ | ⟨x, z, hxz, rfl | rfl⟩
  · exact Or.inl ⟨x, by simp [WalshEdit.exchange]⟩
  · exact Or.inr ⟨x, z, hxz, Or.inl (by simp [WalshEdit.exchange])⟩
  · exact Or.inr ⟨x, z, hxz, Or.inr (by simp [WalshEdit.exchange])⟩
