module

public import CalibrationInformation.Normal.Bank.Cells

/-! All 896 positions, including the anchor and trailing padding, belong to
the source. The column scale imposes one attained peak in addition to the
individual BF16 cell conditions. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset Necessary

def HasPeak (c : Col) (x : Addr → ℤ) : Prop := ∃ p, (x p).natAbs = (aPeak c).toNat

private theorem peak_pos (c : Col) : 0 < aPeak c := by
  unfold aPeak
  cases scaleClass c <;> decide

private theorem peak_cast (c : Col) : ((aPeak c).toNat : ℤ) = aPeak c :=
  Int.toNat_of_nonneg (peak_pos c).le

private theorem scale_of_peak (c : Col) : halfValue (scaleWord 127 (scalar (aPeak c))) =
    scalar (aScale c) := aHalfValue c

theorem consistent_iff (t : Bool) (x : Batch) : Consistent t x ↔
    (∀ c p, InCell (scaleClass c) (aCode t c p) (x c p)) ∧ ∀ c, HasPeak c (x c) := by
  constructor
  · rintro ⟨allowed,fields⟩
    have peakInfo (c : Col) :
        peak (fun p ↦ scalar (x c p)) = scalar (aPeak c) ∧ HasPeak c (x c) := by
      obtain ⟨p, _, hp⟩ := exists_mem_eq_sup' univ_nonempty (fun p ↦ |scalar (x c p)|)
      change peak (fun p ↦ scalar (x c p)) = _ at hp
      rw [abs_scalar] at hp
      have hs := congrArg Encoded.scale (fields c)
      simp only [encode, vectorPeak_nonempty, aFields, hp, aWord_eq] at hs
      have h := unique_scale_peak _ (allowed c p) hs
      change ((x c p).natAbs : ℤ) = aPeak c at h
      exact ⟨by rw [hp,h], p, by omega⟩
    refine ⟨fun c p ↦ ⟨allowed c p, ?_, ?_⟩, fun c ↦ (peakInfo c).2⟩
    · have hm := abs_le_peak (fun j ↦ scalar (x c j)) p
      rw [abs_scalar, (peakInfo c).1, scalar_le] at hm
      exact hm
    · have hc := congrArg (fun en : Encoded Addr ↦ en.letters p) (fields c)
      simp only [encode, vectorPeak_nonempty, (peakInfo c).1, scale_of_peak,
        rational_code _ (aScale_pos c), aFields] at hc
      exact hc
  · rintro ⟨cells,attained⟩
    refine ⟨fun c p ↦ (cells c p).1, fun c ↦ ?_⟩
    obtain ⟨p,hp⟩ := attained c
    have hpeak : peak (fun j ↦ scalar (x c j)) = scalar (aPeak c) := by
      apply peak_eq _ _ _ p
      · rw [abs_scalar, hp, peak_cast]
      · intro j
        rw [abs_scalar, scalar_le]
        exact (cells c j).2.1
    apply Encoded.ext
    · simp only [encode, vectorPeak_nonempty, hpeak, aFields, aWord]
    · funext j
      simp only [encode, vectorPeak_nonempty, hpeak, scale_of_peak,
        rational_code _ (aScale_pos c), aFields]
      exact (cells c j).2.2

theorem consistent_of_anchor (t : Bool) (x : Batch)
    (cells : ∀ c p, InCell (scaleClass c) (aCode t c p) (x c p))
    (anchor : ∀ c, x c 1 = aPeak c) : Consistent t x := by
  refine (consistent_iff t x).mpr ⟨cells, fun c ↦ ⟨1, ?_⟩⟩
  rw [anchor, ← Int.ofNat_inj, Int.natAbs_of_nonneg (peak_pos c).le, peak_cast]

abbrev RationalBatch := Col → Addr → ℚ

def RationalConsistent (t : Bool) (y : RationalBatch) : Prop :=
  (∀ c p, BoundedBF (y c p)) ∧ ∀ c, encode 127 127 (y c) = aFields t c

/-- The integer domain represents the entire rational BF16 domain. -/
theorem rational_consistent_iff (t : Bool) (y : RationalBatch) :
    RationalConsistent t y ↔ ∃ x : Batch, Consistent t x ∧ (fun c p ↦ scalar (x c p)) = y := by
  constructor
  · rintro ⟨bounds,fields⟩
    have coords (c : Col) (p : Addr) := (bounded_iff _).mp (bounds c p)
    choose x ha he using coords
    have eq : (fun c p ↦ scalar (x c p)) = y := funext fun c ↦ funext (he c)
    refine ⟨x, ⟨ha, ?_⟩, eq⟩
    intro c
    rw [show (fun p ↦ scalar (x c p)) = y c from congrFun eq c]
    exact fields c
  · rintro ⟨x,⟨ha,hf⟩,rfl⟩
    exact ⟨fun c p ↦ allowed_bounded (ha c p), hf⟩

theorem aCode_bounded (t : Bool) (c : Col) (p : Addr) : (aCode t c p).natAbs < 128 := by
  unfold aCode aCodeAt highCode
  dsimp only
  split_ifs <;> decide

theorem aCode_anchor (t : Bool) (c : Col) : aCode t c 1 = 127 := by rfl

theorem aCode_tail (t : Bool) (c : Col) {p : ℕ} (hp : 584 ≤ p) : aCodeAt t c p = 0 := by
  have hb : isBias p = false := by simp [isBias, show ¬p < 584 by omega, show ¬p < 10 by omega]
  have hn : highCount c ≤ 512 := by unfold highCount; split_ifs <;> decide
  unfold aCodeAt
  simp only [hb, Bool.false_eq_true, ↓reduceIte]
  split_ifs <;> omega

@[simp] theorem aCode_private (t : Bool) (c : Col) (i : Tile) (f : Field) :
    aCode t c (fieldAddr i f) = 0 := aCode_tail t c (by change 584 ≤ 584 + 4*i.val + f.val; omega)

theorem peak_in_cell (s : ScaleClass) : InCell s 127 s.peak := by cases s <;> decide +kernel

/-- One legal source uses the zero-weight coordinate 1 for each true maximum
and the upper cell endpoint in every other coordinate. -/
def canonicalBatch (t : Bool) (c : Col) (p : Addr) : ℤ :=
  if p = 1 then aPeak c else cellHi (scaleClass c) (aCode t c p)

theorem canonical_consistent (t : Bool) : Consistent t (canonicalBatch t) := by
  apply consistent_of_anchor
  · intro c p
    by_cases hp : p = 1
    · simpa [canonicalBatch, hp, aCode_anchor, aPeak] using peak_in_cell (scaleClass c)
    · simpa [canonicalBatch, hp] using (cell_endpoints _ (aCode_bounded t c p)).2
  · intro c
    simp [canonicalBatch]

end CalibrationInformation.Normal
