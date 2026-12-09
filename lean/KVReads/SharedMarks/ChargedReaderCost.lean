module

public import KVReads.SharedMarks.ChargedReader
public import KVReads.SharedMarks.ChargedValueReads

/-!
# Measured original-key reads of the funded controller

On the coupled tape the funded trace is determined by finitely many comparisons.
This gives measurable charges and allows the binomial cap estimate to apply
to the actual funded reader including the dense branch.
-/

@[expose] public section

open KVReads.Moments.Parity (FiniteBF16)
open MeasureTheory Set
open scoped unitInterval

namespace KVReads.SharedMarks.ChargedReader

open ChargedAccuracy ChargedCounts ChargedDiscovery ChargedGrid ChargedRunCost ChargedValueReads

noncomputable section

variable {H κ : Type*} [Fintype H] [DecidableEq H] {n : ℕ}

abbrev MaskSnapshot (H : Type*) (n k : ℕ) :=
  (Fin (k + 1) → Fin n → Bool) × (Fin (k + 1) → H → Fin n → Bool)

def snapshot (p : Parameters H) (w : H → Fin n → ℝ) (k : ℕ)
    (u : Fin n → ℝ) : MaskSnapshot H n k :=
  (fun j i => tapeEnvelope p u j i, completeTest p w u)

private theorem measurable_boolLE (i : Fin n) (t : ℝ) :
    Measurable (fun u : Fin n → ℝ => @decide (u i ≤ t) (Classical.propDecidable _)) := by
  classical
  have hm : Measurable (fun u : Fin n → ℝ => if u i ≤ t then true else false) :=
    Measurable.ite ((measurable_pi_apply i) measurableSet_Iic) measurable_const measurable_const
  convert hm using 1
  funext u
  by_cases h : u i ≤ t <;> simp [h]

omit [DecidableEq H] in
theorem snapshot_measurable (p : Parameters H) (w : H → Fin n → ℝ) (k : ℕ) :
    Measurable (snapshot p w k) := by
  apply Measurable.prodMk
  · refine Measurable.of_eval fun j => Measurable.of_eval fun i => ?_
    classical
    simpa only [tapeEnvelope, tapeHit, i.isLt, dite_eq_left] using
      measurable_boolLE i (levelCut p n k j)
  · exact Measurable.of_eval fun j => Measurable.of_eval fun h => Measurable.of_eval fun i =>
      measurable_boolLE i (w h i / (height p n k j h : ℝ))

def snapshotRun (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16) (k : ℕ)
    (inputs : MaskSnapshot H n k) : Run (Fin (k + 1)) (Reply H κ n) :=
  let hit := fun j i => if hi : i < n then inputs.1 j ⟨i, hi⟩ else false
  runFull n (addressCap (n + 1) (target p k)) hit (control p v inputs.2)
    (List.finRange (k + 1)) (initial n) (fun _ => false)

theorem coupledRun_snapshot (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (u : Fin n → ℝ) :
    (coupledRun p v w u k).1 = snapshotRun p v k (snapshot p w k u) := by
  rw [coupledRun_eq]
  unfold snapshotRun snapshot
  congr 1
  funext j i
  by_cases hi : i < n
  · simp [tapeEnvelope, tapeHit, hi]
  · simp [tapeEnvelope, tapeHit, hi]

theorem measurable_runStatistic {X : Type*} [MeasurableSpace X]
    (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16) (w : H → Fin n → ℝ) (k : ℕ)
    (f : Run (Fin (k + 1)) (Reply H κ n) → X) :
    Measurable fun u => f (coupledRun p v w u k).1 := by
  simp only [coupledRun_snapshot]
  exact (Measurable.of_discrete (f := f ∘ snapshotRun p v k)).comp (snapshot_measurable p w k)

theorem measurableSet_inaccurate [Fintype κ] (p : Parameters H)
    (v : Option (Fin n) → κ → FiniteBF16) (w : H → Fin n → ℝ) (q : H → Fin n → ℚ) (k : ℕ) :
    MeasurableSet (inaccurate p v w q k) := by
  classical
  by_cases hn : n + 1 < target p k
  · have hconst : inaccurate p v w q k =
        {u : Fin n → ℝ | ∃ h, ¬ wordAccurate w v h (denseOutput q v h)} := by
      ext u
      simp [inaccurate, callOutput, hn]
    rw [hconst]
    by_cases he : ∃ h, ¬ wordAccurate w v h (denseOutput q v h) <;> simp [he]
  · let badRun (trace : Run (Fin (k + 1)) (Reply H κ n)) : Bool :=
      decide (∃ h word, output (denseOutput q v) h trace = some word ∧ ¬ wordAccurate w v h word)
    convert measurable_runStatistic p v w k badRun (MeasurableSet.singleton true) using 1
    ext u
    simp [inaccurate, callOutput, hn, badRun]

/-- The header reference is bought once. A dense continuation is charged a full
pass even if it can reuse some purchased rows. -/
def keyReads (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (u : Fin n → ℝ) : ℕ :=
  1 + if n + 1 < target p k then n + 1 else keyPurchases (n + 1) 0 (coupledRun p v w u k).1

theorem keyReads_measurable (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) : Measurable (keyReads p v w k) := by
  unfold keyReads
  by_cases hn : n + 1 < target p k
  · simpa only [ite_eq_left hn] using
      (measurable_const : Measurable fun _ : Fin n → ℝ => 1 + (n + 1))
  · simpa only [ite_eq_right hn] using
      measurable_runStatistic p v w k (fun run => 1 + keyPurchases (n + 1) 0 run)

omit [DecidableEq H] in
private theorem levelCut_le_terminal (p : Parameters H) (n k : ℕ) (j : Fin (k + 1)) :
    levelCut p n k j ≤ (terminal (n + 1) (target p k) : ℝ) := by
  have h := levelCut_mono p n k (Fin.le_last j)
  simpa only [levelCut, dyadicCutoff_last] using h

theorem keyReads_le_rowBudget (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (u : Fin n → ℝ) (hn : target p k ≤ n + 1) :
    (keyReads p v w k u : ℝ) ≤ rowBudget (n + 1) (target p k) (terminal (n + 1) (target p k)) u := by
  have h := sparse_keyPurchases_le (target p k) u (terminal (n + 1) (target p k)) (levelCut p n k)
    (control p v (completeTest p w u)) (List.finRange (k + 1)) (initial n)
    (tapeEnvelope_nested p u) (fun j _ => levelCut_le_terminal p n k j)
  have heq := sparse_run_eq n (addressCap (n + 1) (target p k)) (tapeEnvelope p u)
    (control p v (completeTest p w u)) (List.finRange (k + 1)) (initial n) (fun _ => false)
    (tapeEnvelope_nested p u)
  simp only [List.filter_false] at heq
  dsimp only at h
  unfold tapeEnvelope at heq
  rw [heq] at h
  rw [keyReads, ite_eq_right (Nat.not_lt.mpr hn), coupledRun_eq]
  unfold tapeEnvelope
  exact h

theorem expected_keyReads (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (hK : 0 < target p k) :
    ∫ u, (keyReads p v w k u : ℝ) ∂tapeLaw (Fin n) ≤
      1 + 2 * target p k + ((n + 1 : ℕ) : ℝ) / (((n + 1 : ℕ) : ℝ) + 1)^3 := by
  let K := target p k
  let t := terminal (n + 1) K
  by_cases hn : n + 1 < K
  · have hc : ((1 + (n + 1) : ℕ) : ℝ) ≤ 1 + 2 * K := by
      push_cast
      exact_mod_cast (show 1 + (n + 1) ≤ 1 + 2*K by omega)
    have hd : ∀ u, keyReads p v w k u = 1 + (n + 1) := by
      intro u
      unfold keyReads
      rw [ite_eq_left hn]
    simp only [hd, integral_const, probReal_univ, one_smul]
    have ht : (0 : ℝ) ≤ ((n + 1 : ℕ) : ℝ) / (((n + 1 : ℕ) : ℝ) + 1)^3 := by positivity
    exact hc.trans (le_add_of_nonneg_right ht)
  · have hk := Nat.le_of_not_gt hn
    have hi := integrable_rowBudget (ι := Fin n) (n + 1) K t
    have hm : Measurable (fun u => (keyReads p v w k u : ℝ)) :=
      Measurable.of_discrete.comp (keyReads_measurable p v w k)
    have hle := ae_of_all (tapeLaw (Fin n)) fun u => keyReads_le_rowBudget p v w k u hk
    have hic : Integrable (fun u => (keyReads p v w k u : ℝ)) (tapeLaw (Fin n)) :=
      hi.mono' hm.aestronglyMeasurable (by simpa only [Real.norm_eq_abs, abs_of_nonneg, Nat.cast_nonneg] using hle)
    have hp : (Fintype.card (Fin n) : ℝ) * (t : ℝ) ≤ 2 * K := by
      rw [Fintype.card_fin]
      refine (mul_le_mul_of_nonneg_right (show (n : ℝ) ≤ ((n + 1 : ℕ) : ℝ) by norm_cast; omega) t.2.1).trans ?_
      exact (terminal_bounds hK hk).2.le
    exact (integral_mono_ae hic hi hle).trans (expected_rowBudget _ _ _ hp)

/-- The address cache ensures that a sparse value is fetched only on its first
hit by any active head. Dense completion may reread all values. -/
def valueReads (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (u : Fin n → ℝ) : ℕ :=
  1 + if n + 1 < target p k then n + 1 else valuePurchases (n + 1) (coupledRun p v w u k).1

theorem valueReads_measurable (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) : Measurable (valueReads p v w k) := by
  unfold valueReads
  by_cases hn : n + 1 < target p k
  · simpa only [ite_eq_left hn] using
      (measurable_const : Measurable fun _ : Fin n → ℝ => 1 + (n + 1))
  · simpa only [ite_eq_right hn] using
      measurable_runStatistic p v w k (fun run => 1 + valuePurchases (n + 1) run)

theorem valueReads_le_keyReads (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (u : Fin n → ℝ) :
    valueReads p v w k u ≤ keyReads p v w k u := by
  unfold valueReads keyReads
  split
  · exact le_rfl
  · exact Nat.add_le_add_left (coupled_valuePurchases_le_keys p v w u k) 1

theorem keyReads_integrable (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) :
    Integrable (fun u => (keyReads p v w k u : ℝ)) (tapeLaw (Fin n)) := by
  by_cases hn : n + 1 < target p k
  · have he : (fun u => (keyReads p v w k u : ℝ)) = fun _ => ((1 + (n + 1) : ℕ) : ℝ) := by
      funext u
      rw [keyReads, ite_eq_left hn]
    rw [he]
    exact integrable_const _
  · have hi := integrable_rowBudget (ι := Fin n) (n + 1) (target p k) (terminal (n + 1) (target p k))
    have hm : Measurable (fun u => (keyReads p v w k u : ℝ)) :=
      Measurable.of_discrete.comp (keyReads_measurable p v w k)
    apply hi.mono' hm.aestronglyMeasurable
    refine ae_of_all _ fun u => ?_
    rw [Real.norm_eq_abs, abs_of_nonneg (Nat.cast_nonneg _)]
    exact keyReads_le_rowBudget p v w k u (Nat.le_of_not_gt hn)

theorem expected_valueReads (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) (hK : 0 < target p k) :
    ∫ u, (valueReads p v w k u : ℝ) ∂tapeLaw (Fin n) ≤
      1 + 2 * target p k + ((n + 1 : ℕ) : ℝ) / (((n + 1 : ℕ) : ℝ) + 1)^3 := by
  have hk := keyReads_integrable p v w k
  have hm : Measurable (fun u => (valueReads p v w k u : ℝ)) :=
    Measurable.of_discrete.comp (valueReads_measurable p v w k)
  have hle := ae_of_all (tapeLaw (Fin n)) fun u =>
    (Nat.cast_le (α := ℝ)).mpr (valueReads_le_keyReads p v w k u)
  have hi := hk.mono' hm.aestronglyMeasurable
    (by simpa only [Real.norm_eq_abs, abs_of_nonneg, Nat.cast_nonneg] using hle)
  exact (integral_mono_ae hi hk hle).trans (expected_keyReads p v w k hK)

end
end KVReads.SharedMarks.ChargedReader
