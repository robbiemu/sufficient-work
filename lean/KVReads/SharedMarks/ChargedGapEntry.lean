module

public import KVReads.SharedMarks.ChargedGapSource

/-! The installed band depends only on gap uniforms; its local word is independently indexed by row. -/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedGapLaw

open ChargedBandLaw

noncomputable section

/-- The left endpoint at index zero is the incoming lower bound. -/
def leftCut (s : ℝ) (ts : List ℝ) (j : Fin ts.length) : ℝ := (s :: ts).get j.castSucc

/-- Select the single installed local word; a residual survivor uses the last local array. -/
def entryWord (s : ℝ) (ts : List ℝ) (slot : Option (Fin ts.length))
    (localWords : Fin (ts.length + 1) → ℝ) : ℝ :=
  match slot with
  | some j => affineMark (leftCut s ts j) (ts.get j) (localWords j.castSucc)
  | none => affineMark (ts.getLastD s) 1 (localWords (Fin.last ts.length))

private theorem entryWord_tail (s t : ℝ) (ts : List ℝ) (slot : Option (Fin ts.length))
    (l : Fin ((t :: ts).length + 1) → ℝ) :
    entryWord s (t :: ts) (slot.map Fin.succ) l = entryWord t ts slot (fun j => l j.succ) := by
  cases slot with
  | none => simp [entryWord, List.getLast?_cons]
  | some j => rfl

@[simp] theorem nextLayout_rank {m n : ℕ} (layout : Fin m ↪o Fin n) (b : Fin m → Bool)
    (i : Fin m) (hi : i ∈ misses b) :
    nextLayout layout b (((misses b).orderIsoOfFin rfl).symm ⟨i,hi⟩) = layout i := by
  change layout (((misses b).orderIsoOfFin rfl) (((misses b).orderIsoOfFin rfl).symm ⟨i,hi⟩)).val = _
  exact congrArg (fun a : misses b => layout a.val) (((misses b).orderIsoOfFin rfl).apply_symm_apply ⟨i,hi⟩)

/-- The full real mark is exactly the affine transform of the local seed in the first
selected band. The terminal residual uses its own independent seed. -/
theorem rawMarks_entryWord {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (g : GapSeeds n ts) (l : LocalSeeds n ts) (i : Fin m) :
    rawMarks s ts layout g l i =
      entryWord s ts (entryBand s ts layout g i) (fun j => l j (layout i)) := by
  induction ts generalizing s m with
  | nil => rfl
  | cons t ts ih =>
    let b := ChargedBits.drawBits (1 - hazard s t) m (n+1) (g 0)
    by_cases hi : i ∈ misses b
    · dsimp only [b] at hi
      simp only [rawMarks, assemble, entryBand, dite_eq_left hi]
      rw [entryWord_tail]
      rw [ih]
      simp only [nextLayout_rank]
    · dsimp only [b] at hi
      simp only [rawMarks, assemble, entryBand, dite_eq_right hi]
      rfl

private theorem hazard_unit {s t : ℝ} (hs : s ≤ 1) (hst : s ≤ t) (ht : t ≤ 1) :
    0 ≤ 1 - hazard s t ∧ 1 - hazard s t ≤ 1 := by
  rcases hs.eq_or_lt with h | h
  · have ht' : t = 1 := le_antisymm ht (h ▸ hst)
    simp [hazard, h, ht']
  · have hp : 0 ≤ hazard s t := div_nonneg (sub_nonneg.mpr hst) (sub_pos.mpr h).le
    exact ⟨sub_nonneg.mpr ((div_le_one (sub_pos.mpr h)).2 (sub_le_sub_right ht _)), sub_le_self _ hp⟩

local instance (k : ℕ) : MeasurableSpace (Option (Fin k)) := ⊤
local instance (k : ℕ) : DiscreteMeasurableSpace (Option (Fin k)) := ⟨fun _ => trivial⟩

theorem measurable_entryBand {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (hs : s ≤ 1) (hgrid : Valid s ts) (i : Fin m) :
    Measurable (fun g => entryBand s ts layout g i) := by
  induction ts generalizing s m with
  | nil => exact measurable_const
  | cons t ts ih =>
    obtain ⟨hst, ht, tail⟩ := hgrid
    let q := 1 - hazard s t
    have hq := hazard_unit hs hst ht
    have hlen : m+1 ≤ n+1 := by simpa using Fintype.card_le_of_injective layout layout.injective
    let k (b : Fin m → Bool) (gt : GapSeeds n ts) :=
      if h : i ∈ misses b then
        (entryBand t ts (nextLayout layout b) gt (((misses b).orderIsoOfFin rfl).symm ⟨i,h⟩)).map Fin.succ
      else some 0
    have hk (b) : Measurable (k b) := by
      by_cases h : i ∈ misses b
      · simp only [k, dite_eq_left h]
        exact (Measurable.of_discrete (f := Option.map Fin.succ)).comp (ih t _ ht tail _)
      · simp only [k, dite_eq_right h]
        exact measurable_const
    have hm : Measurable (fun g : GapSeeds n (t :: ts) => ChargedBits.drawBits q m (n+1) (g 0)) :=
      (ChargedBits.measurable_drawBits hq.1 hq.2 _ _ hlen).comp (measurable_pi_apply 0)
    have htail : Measurable (fun g : GapSeeds n (t :: ts) => (fun j : Fin ts.length => g j.succ)) :=
      measurable_pi_iff.2 fun j => measurable_pi_apply _
    have hu : Measurable (fun z : (Fin m → Bool) × GapSeeds n ts => k z.1 z.2) :=
      measurable_from_prod_countable_right hk
    exact hu.comp (hm.prodMk htail)

theorem measurableSet_entryBand {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (hs : s ≤ 1) (hgrid : Valid s ts) (i : Fin m) (slot : Option (Fin ts.length)) :
    MeasurableSet {g | entryBand s ts layout g i = slot} :=
  (measurable_entryBand s ts layout hs hgrid i) (measurableSet_singleton slot)

/-- For each request the output mask equals projection of the complete marks on the
current ordered complement; the next call drops exactly the current hit positions. -/
def GapAgrees {n : ℕ} (s : ℝ) : (ts : List ℝ) → {m : ℕ} → GapSeeds n ts → (Fin m → ℝ) → Prop
  | [], _, _, _ => True
  | t :: ts, m, g, u =>
    let b := ChargedBits.drawBits (1-hazard s t) m (n+1) (g 0)
    (∀ i, b i = true ↔ u i ≤ t) ∧ GapAgrees t ts (fun j => g j.succ)
      (fun j => u ((misses b).orderEmbOfFin rfl j))

theorem assemble_miss {m : ℕ} (b : Fin m → Bool) (x : (Fin m → ℝ) × (Fin (misses b).card → ℝ))
    (j : Fin (misses b).card) : assemble b x ((misses b).orderEmbOfFin rfl j) = x.2 j := by
  let e := (misses b).orderIsoOfFin rfl
  change (if h : (e j).val ∈ misses b then x.2 (e.symm ⟨(e j).val,h⟩) else x.1 (e j).val) = _
  rw [dite_eq_left (e j).2]
  exact congrArg x.2 (e.symm_apply_apply j)

end
end KVReads.SharedMarks.ChargedGapLaw
