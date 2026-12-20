module

public import WalshSigns.Scan.Blocks.Run

/-! Agreement with the original capped-energy recursion. For this simulation the
rough walk only needs to reach the endpoints. The discrepancy estimate is used
separately when invoking the capped-energy guarantee. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Cap Slots IsSign step select total energy)

variable {X : Type} [Fintype X] {n i q : ℕ}
  (L : ℕ) (h : Maps q) (p : Cap) (a : X → Slots n → ℝ) (w : X → ℝ)
  (hq : 1 < q) (hq' : (q : ℝ) < Real.exp (11 * L))
  (hsize : ∀ i, i < n → 2 * (Fintype.card X : ℝ) + Fintype.card (Slots i) ≤ Real.exp L)

include hq hq' hsize

theorem level_eq (b : Layout n (i + 1)) :
    (level L h (direct p a) w b).rel = step p w (Rough.signer X L h) i (b.rows a) ∧
    (∀ k, IsSign ((level L h (direct p a) w b).rel k)) := by
  let c := fun x => p.column (b.rows a x)
  have ht := (Rough.run_spec L hq (h i) c).1.frozen (by omega) hq' (hsize i b.le)
  simp only [level, coefficients_eq]
  exact ⟨reversal_eq b w p a ht, reversal_sign _ b w _ ht⟩

/-- The current integer signs translate the recursive result all the way back to
the original positions, even when several siblings share the same later signs. -/
theorem descend_signs (i : ℕ) (b : Layout n i) :
    (descend L h (direct p a) w i b).root.signs =
      b.pull (select p w (Rough.signer X L h) i (b.rows a)) := by
  induction i with
  | zero =>
    funext j
    simp [descend, Layout.pull, select]
  | succ i ih =>
    obtain ⟨he, ht⟩ := level_eq L h p a w hq hq' hsize b
    let t := (level L h (direct p a) w b).rel
    change (descend L h (direct p a) w i (b.join t)).root.signs = _
    rw [ih, b.join_rows a ht, b.join_pull ht, select, he]

theorem run_direct :
    let out := run L h (direct p a) w
    out.signs = select p w (Rough.signer X L h) n a ∧
      (∀ x, out.z x = total (a x) out.signs) ∧
      (∀ x, out.v x = energy (a x)) := by
  refine ⟨?_, ?_, ?_⟩
  · simp only [run, descend_signs L h p a w hq hq' hsize, leaves_rows, leaves_pull]
  · exact fun x => Layout.direct_root _ p a x
  · intro x
    change direct p a ((leaves n).full .square) x = _
    rw [Layout.direct_square, leaves_rows]

end WalshSigns.Scan.Blocks
