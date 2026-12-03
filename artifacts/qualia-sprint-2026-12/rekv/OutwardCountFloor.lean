import KVReads.RefineKV.ReadBudget.CountFloor

/-! Connect outward endpoints on the fixed-point floor to the exact Eq. 4 table. -/

open scoped BigOperators
open KVReads.RefineKV

namespace Sprint.ReKVMass

variable {P : Type*} [Fintype P] [DecidableEq P]

noncomputable def bottomSum (w : P → ℝ) (k : ℕ) : ℝ :=
  ∑ p ∈ topPages Finset.univ (fun p => -w p) k, w p

private theorem bottomSum_le (w : P → ℝ) (closed : Finset P) {k : ℕ}
    (hk : closed.card = k) : bottomSum w k ≤ ∑ p ∈ closed, w p := by
  have h := sum_le_topPages (w := fun p : P => -w p) (Finset.subset_univ closed) hk
  simpa only [bottomSum, Finset.sum_neg_distrib, neg_le_neg_iff] using h

private theorem bottomSum_nonneg (w : P → ℝ) (k : ℕ) (hw : ∀ p, 0 ≤ w p) :
    0 ≤ bottomSum w k := by
  unfold bottomSum
  exact Finset.sum_nonneg fun p _ => hw p

noncomputable def outwardTotals (k : ℕ) (initialUpper : ℝ)
    (gainUpper marginLower distortionLower : P → ℝ) : Totals ℝ :=
  ⟨initialUpper + topSum gainUpper k,
    bottomSum (fun p => max 0 (marginLower p)) (Fintype.card P - k),
    bottomSum (fun p => max 0 (distortionLower p)) (Fintype.card P - k)⟩

/-- A downward evaluation at the sorted outward endpoints rejects every
opening set of the audited size when it is strictly above tolerance. -/
theorem outward_count_floor_le (a : PageTable P) (hv : a.Valid)
    (opened : Finset P) {k : ℕ} (hk : opened.card = k) {initialUpper rounded : ℝ}
    (gainUpper marginLower distortionLower : P → ℝ)
    (hInit : a.initialMass ≤ initialUpper) (hg : ∀ p, a.gain p ≤ gainUpper p)
    (hm : ∀ p, marginLower p ≤ a.margin p) (hd : ∀ p, distortionLower p ≤ a.distortion p)
    (hRound : rounded ≤ (outwardTotals k initialUpper gainUpper marginLower distortionLower).bound) :
    rounded ≤ (a.totals opened).bound := by
  have hClosed : (Finset.univ \ opened).card = Fintype.card P - k := by
    simp [Finset.card_sdiff, hk]
  apply hRound.trans
  apply Totals.bound_le (PageTable.totals_mass_pos hv opened)
  · exact bottomSum_nonneg (fun p => max 0 (marginLower p)) _ fun _ => le_max_left _ _
  · exact bottomSum_nonneg (fun p => max 0 (distortionLower p)) _ fun _ => le_max_left _ _
  · exact add_le_add hInit ((Finset.sum_le_sum fun p _ => hg p).trans
      (sum_le_topPages (Finset.subset_univ opened) hk))
  · exact (bottomSum_le _ _ hClosed).trans
      (Finset.sum_le_sum fun p _ => max_le (hv.margin_nonneg p) (hm p))
  · exact (bottomSum_le _ _ hClosed).trans
      (Finset.sum_le_sum fun p _ => max_le (hv.distortion_nonneg p) (hd p))

#print axioms outward_count_floor_le

end Sprint.ReKVMass
