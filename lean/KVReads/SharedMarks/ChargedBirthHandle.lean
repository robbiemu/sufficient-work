module

public import KVReads.SharedMarks.ChargedTraceChecks

/-! The birth-band handle is installed when its original address first occurs in a paid snapshot. -/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBandLaw ChargedGapLaw ChargedReader ChargedDiscovery ChargedRunCost ChargedBF16Call

noncomputable section

private def firstCut (x : ℝ) : (ts : List ℝ) → Option (Fin ts.length)
  | [] => none
  | t :: ts => if x ≤ t then some 0 else (firstCut x ts).map Fin.succ

private theorem firstCut_iff (x : ℝ) (ts : List ℝ) (j : Fin ts.length) :
    firstCut x ts = some j ↔ x ≤ ts.get j ∧ ∀ i < j, ¬ x ≤ ts.get i := by
  induction ts with
  | nil => exact j.elim0
  | cons t ts ih =>
    refine Fin.cases ?_ (fun i => ?_) j
    · by_cases h : x ≤ t
      · simp [firstCut, h]
      · have e : (firstCut x ts).map Fin.succ ≠ some 0 := by cases firstCut x ts <;> simp
        simp [firstCut, h, e]
    · by_cases h : x ≤ t
      · simp only [firstCut, ite_eq_left h]
        constructor
        · intro he
          exact (Fin.succ_ne_zero i (Option.some.inj he).symm).elim
        · intro he
          exact (he.2 0 (Fin.succ_pos _) h).elim
      · have e : (firstCut x ts).map Fin.succ = some i.succ ↔ firstCut x ts = some i := by
          cases firstCut x ts <;> simp
        rw [firstCut, ite_eq_right h, e, ih]
        constructor
        · rintro ⟨hx,hprior⟩
          refine ⟨hx, fun l => Fin.cases (fun _ => h) (fun v hv => hprior v (Fin.succ_lt_succ_iff.mp hv)) l⟩
        · exact fun hh => ⟨hh.1,fun v hv => hh.2 v.succ (Fin.succ_lt_succ_iff.mpr hv)⟩

private theorem entryBand_firstCut {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (g : GapSeeds n ts) (u : Fin m → ℝ) (h : GapAgrees s ts g u) (i : Fin m) :
    entryBand s ts layout g i = firstCut (u i) ts := by
  induction ts generalizing s m with
  | nil => rfl
  | cons t ts ih =>
    let b := ChargedBits.drawBits (1-hazard s t) m (n+1) (g 0)
    have hb : b i = true ↔ u i ≤ t := h.1 i
    by_cases hx : u i ≤ t
    · have hi : i ∉ misses b := by simp [misses, hb.2 hx]
      dsimp only [b] at hi
      simp only [entryBand, firstCut, dite_eq_right hi, ite_eq_left hx]
    · have hi : i ∈ misses b := by simp [misses, Bool.eq_false_iff.mpr (mt hb.1 hx)]
      let e := (misses b).orderIsoOfFin rfl
      let rank := e.symm ⟨i, hi⟩
      have he : (misses b).orderEmbOfFin rfl rank = i := congrArg Subtype.val (e.apply_symm_apply ⟨i,hi⟩)
      have hind := ih t (nextLayout layout b) (fun j => g j.succ)
        (fun j => u ((misses b).orderEmbOfFin rfl j)) h.2 rank
      rw [he] at hind
      dsimp only [b] at hi
      simp only [entryBand, firstCut, dite_eq_left hi, ite_eq_right hx]
      exact congrArg (Option.map Fin.succ) hind

variable {H κ : Type*} [Fintype H] {n d k : ℕ}

/-- The exact first-band predicate obtained from the independent gap source. -/
theorem entered_iff_first (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (h : GapAgrees 0 (cutoffs p n k) z.1 (assembled p n k z)) (birth : Fin (k+1)) (i : Fin n) :
    z.1 ∈ entered p k birth i ↔
      assembled p n k z i ≤ levelCut p n k birth ∧
      ∀ j < birth, ¬ assembled p n k z i ≤ levelCut p n k j := by
  let u := assembled p n k z
  change entryBand 0 (cutoffs p n k) _ z.1 i = some (cutoffIndex p n k birth) ↔ _
  rw [entryBand_firstCut _ _ _ _ u h, firstCut_iff]
  have atIndex (j : Fin (k+1)) :
      (cutoffs p n k).get (cutoffIndex p n k j) = levelCut p n k j := cutoffs_at p n k j
  rw [atIndex]
  constructor
  · exact fun hh => ⟨hh.1,fun j hj => atIndex j ▸ hh.2 (cutoffIndex p n k j) hj⟩
  · refine fun hh => ⟨hh.1,fun l hl => ?_⟩
    let j := l.cast (cutoffs_length p n k)
    have he : l = cutoffIndex p n k j := Fin.ext rfl
    rw [he,atIndex]
    exact hh.2 j hl

/-- At a completed level a row is present exactly when its handle has already been installed. -/
theorem entered_by_level (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (h : GapAgrees 0 (cutoffs p n k) z.1 (assembled p n k z)) (j : Fin (k+1)) (i : Fin n) :
    (∃ birth ≤ j, z.1 ∈ entered p k birth i) ↔ assembled p n k z i ≤ levelCut p n k j := by
  classical
  constructor
  · rintro ⟨a,ha,hb⟩
    exact ((entered_iff_first p k z h a i).1 hb).1.trans (levelCut_mono p n k ha)
  · intro hj
    let s := Finset.univ.filter fun l => assembled p n k z i ≤ levelCut p n k l
    have hsj : j ∈ s := by simpa [s] using hj
    let a := s.min' ⟨j,hsj⟩
    have ha : a ∈ s := Finset.min'_mem _ _
    refine ⟨a,Finset.min'_le _ _ hsj, (entered_iff_first p k z h a i).2 ⟨(Finset.mem_filter.1 ha).2,?_⟩⟩
    intro t ht hit
    exact (not_lt_of_ge (Finset.min'_le _ _ (show t ∈ s from Finset.mem_filter.2 ⟨Finset.mem_univ _,hit⟩))) ht

/-- Determine a handle only from completed paid address lists, stopping at the first occurrence. -/
def firstPaid {Level ReplyType : Type*} (i : ℕ) : Run Level ReplyType → Option Level
  | .finished | .overrun .. => none
  | .completed j paid _ tail => if i ∈ paid then some j else firstPaid i tail

theorem completed_prefix {Level S A : Type*} (n cap : ℕ) (hit : Level → ℕ → Bool)
    (ctl : PaidControl Level S A) (ls : List Level) (s : S) (prior : ℕ → Bool) :
    (checkedLevels (runFull n cap hit ctl ls s prior)).IsPrefix ls := by
  induction ls generalizing s prior with
  | nil => exact ⟨[],rfl⟩
  | cons j js ih =>
    simp only [runFull]
    split
    · exact List.nil_prefix
    · simp only [checkedLevels]
      split
      · exact ⟨js,rfl⟩
      · obtain ⟨ys,hy⟩ := ih _ (hit j)
        exact ⟨ys,congrArg (List.cons j) hy⟩

private theorem firstPaid_find {Level A : Type*} (hit : Level → ℕ → Bool) (i : Fin n)
    (r : Run Level A) (hp : r.AllPaid (fun j paid => paid = (List.range' 0 n).filter (hit j))) :
    firstPaid i.val r = (checkedLevels r).find? (fun j => hit j i.val) := by
  induction r with
  | finished | overrun => rfl
  | completed j paid reply more ih =>
    obtain ⟨rfl,hp⟩ := hp
    have hpool : i.val ∈ List.range' 0 n := List.mem_range'.2 ⟨i.val,i.isLt,by simp⟩
    by_cases hb : hit j i.val = true <;> simp [firstPaid,checkedLevels,hpool,hb,ih hp]

omit [Fintype H] in
private theorem firstPaid_of_check (i : Fin n) (run : Run (Fin (k+1)) (Reply H κ n))
    (q : H × Fin (k+1)) (hq : q ∈ rowChecks i run) : ∃ a, firstPaid i.val run = some a := by
  induction run with
  | finished | overrun => simp [rowChecks] at hq
  | completed j paid reply more ih =>
    by_cases hi : i.val ∈ paid
    · exact ⟨j,by simp [firstPaid,hi]⟩
    · have hn := mt (mem_retained paid i).1 hi
      simp only [rowChecks, ite_eq_right hn, List.nil_append] at hq
      simpa [firstPaid,hi] using ih hq

variable [Nonempty H] [DecidableEq H]

/-- On the live gap run, the band remembered at first paid occurrence is precisely the band
used by the integer comparator, and was paid no later than the current requested level. -/
theorem live_firstPaid (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, ∀ i : Fin n, ∀ q ∈ rowChecks i (liveTrace input δ₀ k z),
      ∃ birth, firstPaid i.val (liveTrace input δ₀ k z) = some birth ∧
        z.1 ∈ entered p k birth i ∧ birth ≤ q.2 := by
  let p := input.prepare δ₀
  filter_upwards [freshRun_eq_full p k (fun z => control p input.value
    (completeTest p input.weight (assembled p n k z))) (initial n),
    almostSure_gapAgrees n (cutoffs p n k) (valid_cutoffs p n k)] with z hrun hgap
  intro i q hq
  let u := assembled p n k z
  let hit := tapeEnvelope (k := k) p u
  let r := liveTrace input δ₀ k z
  have hp : r.AllPaid (fun j paid => paid = (List.range' 0 n).filter (hit j)) := by
    dsimp only [r,liveTrace]; rw [hrun]
    exact full_paid ..
  have hls : (checkedLevels r).IsPrefix (List.finRange (k+1)) := by
    dsimp only [r,liveTrace]; rw [hrun]
    exact completed_prefix ..
  obtain ⟨a,ha⟩ := firstPaid_of_check i r q hq
  have hfound := hls.find?_eq_some ((firstPaid_find hit i r hp).symm.trans ha)
  have ha' := (List.find?_ofFn_eq_some_of_injective (Function.injective_id (α := Fin (k+1)))).1 hfound
  have hh : u i ≤ levelCut p n k a ∧ ∀ j < a, ¬ u i ≤ levelCut p n k j :=
    ⟨(tapeHit_fin _ _ _).1 ha'.1, fun j hj => mt (tapeHit_fin _ _ i).2 (ha'.2 j hj)⟩
  refine ⟨a,ha,(entered_iff_first p k z hgap a i).2 hh, ?_⟩
  exact le_of_not_gt fun h => hh.2 q.2 h (rowChecks_eligible u i r hp q hq)

end
end KVReads.SharedMarks.ChargedSeedCall
