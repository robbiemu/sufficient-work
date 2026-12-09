module

public import KVReads.SharedMarks.ChargedSeedWork
public import KVReads.SharedMarks.ChargedGapAgreement

/-! An installed row retains its birth-band word, which supplies every later paid comparison. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal NNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBandLaw ChargedGapLaw ChargedAccuracy ChargedReader ChargedBF16Call ChargedScores
open ChargedBits ChargedLevelArithmetic ChargedRefinement ChargedWorkMeasure

noncomputable section

variable {H κ : Type*} [Fintype H] {n d : ℕ}

theorem leftCut_cutoffIndex (p : Parameters H) (n k : ℕ) (birth : Fin (k+1)) :
    leftCut 0 (cutoffs p n k) (cutoffIndex p n k birth) =
      (lowerCut (n+1) (target p k) k birth : ℝ) := by
  obtain ⟨b,hb⟩ := birth
  cases b with
  | zero => simp [leftCut, cutoffIndex, lowerCut]
  | succ b =>
    rw [lowerCut_previous _ _ _ _ (by simp)]
    let prev : Fin (k+1) := ⟨b,by omega⟩
    exact cutoffs_at p n k prev

/-- The physical local stream is indexed by the original row and its first band. -/
def localWord (p : Parameters H) (k : ℕ) (z : Seeds p n k) (birth : Fin (k+1)) (i : Fin n) : ℝ :=
  z.2 (cutoffIndex p n k birth).castSucc i

theorem assembled_installedMark (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (birth : Fin (k+1)) (i : Fin n) (hb : z.1 ∈ entered p k birth i) :
    assembled p n k z i = installedMark (n+1) (target p k) k birth (localWord p k z birth i) := by
  change entryBand 0 (cutoffs p n k) _ z.1 i = some (cutoffIndex p n k birth) at hb
  unfold assembled
  rw [rawMarks_entryWord, hb]
  simp only [entryWord, leftCut_cutoffIndex]
  rw [show (cutoffs p n k).get (cutoffIndex p n k birth) = levelCut p n k birth from cutoffs_at p n k birth]
  simp only [affineMark, installedMark, bandWidth, Rat.cast_sub]
  rfl

/-- A resolved directed stage agrees with the Boolean used by the paid controller. -/
theorem installed_stage_exact (input : Data H κ n d) (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (birth j : Fin (k+1)) (i : Fin n) (h : H) (hd : 0 < d) (hB : 1 ≤ p.upper h)
    (hb : z.1 ∈ entered p k birth i) (b : ℕ) (bit : Bool)
    (hs : markStage (input.numerator h i) d (fixedCap d) (n+1) (target p k) k birth j (p.upper h)
      b (prefixWord b (localWord p k z birth i)) = some bit) :
    bit = completeTest p input.weight (assembled p n k z) j h i := by
  have ht := markStage_sound _ _ _ _ _ _ _ _ _ _ _ hd
    (fixedCap_spec hd (input.query h) (input.poolKey i) input.refKey) hB bit hs
  rw [← assembled_installedMark p k z birth i hb] at ht
  have hm := completeTest_eq p input.weight (assembled p n k z) j h i
  rw [height_cast] at hm
  have he : bit = true ↔ completeTest p input.weight (assembled p n k z) j h i = true := ht.trans hm.symm
  exact Bool.eq_iff_iff.2 he

/-- At one precision every possible head and level certifies, almost surely. This common
precision bounds any later adaptive sequence of queries sharing the row's cached prefix. -/
theorem ae_resolves_mark_family {H : Type*} [Fintype H] (cs : H → ChargedExp.Dyadic) (B : H → ℚ)
    (d C n K k : ℕ) (birth : Fin (k+1)) (hd : 0 < d)
    (hC : ∀ h, |ChargedExp.score (cs h) d|+1 ≤ C) (hB : ∀ h, 1 ≤ B h) :
    ∀ᵐ w ∂unitLaw, ∃ b, ∀ h j, (markStage (cs h) d C n K k birth j (B h) b
      (prefixWord b w)).isSome = true := by
  let A : ℝ≥0 := 4 * Fintype.card H * (k+1)
  have htail (r : ℕ) :
      unitLaw (markAmbiguity cs B d C n K k birth r) ≤ (A : ℝ≥0∞) * (2:ℝ≥0∞)⁻¹^r := by
    apply (mark_stage_family_tail cs B d C n K k birth r hd hC hB).trans_eq
    unfold A
    rw [ENNReal.ofReal_div_of_pos (by positivity : (0:ℝ) < 2^r)]
    simp [ENNReal.ofReal_mul, ENNReal.ofReal_pow, ENNReal.ofReal_add (by positivity : 0 ≤ (k:ℝ))
      zero_le_one, div_eq_mul_inv, ENNReal.inv_pow]
  filter_upwards [ae_resolves unitLaw (markAmbiguity cs B d C n K k birth) A htail] with w hw
  obtain ⟨b,hb⟩ := hw
  exact ⟨b,fun h j => Option.isSome_iff_ne_none.2 (fun hn => hb ⟨h,j,hn⟩)⟩

/-- The single source provides one common resolving precision per row and birth band,
simultaneously for all head/level comparisons that the controller might request. -/
theorem ae_installed_resolves (input : Data H κ n d) (p : Parameters H) (k : ℕ) (hd : 0 < d)
    (hB : ∀ h, 1 ≤ p.upper h) : ∀ᵐ z ∂seedMeasure p n k, ∀ (i : Fin n) (birth : Fin (k+1)),
      ∃ b, ∀ h j, (markStage (input.numerator h i) d (fixedCap d) (n+1) (target p k) k birth j
        (p.upper h) b (prefixWord b (localWord p k z birth i))).isSome = true := by
  apply ae_all_iff.2
  intro i
  apply ae_all_iff.2
  intro birth
  exact ((evalLocal_preserving p n k (cutoffIndex p n k birth).castSucc i).comp measurePreserving_snd).quasiMeasurePreserving.ae
    (ae_resolves_mark_family (fun h => input.numerator h i) p.upper d (fixedCap d) (n+1) (target p k) k birth hd
      (fun h => fixedCap_spec hd (input.query h) (input.poolKey i) input.refKey) hB)

end
end KVReads.SharedMarks.ChargedSeedCall
