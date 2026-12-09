module

public import KVReads.SharedMarks.ChargedBitsBudget
public import KVReads.SharedMarks.ChargedMarkWork

/-! An integer gap request derives its decision and its bill from one
pass over the cached uniform prefix. -/

@[expose] public section

open Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedBits

open ChargedSeedCall ChargedRefinement ChargedMarkWork ChargedLevelArithmetic ChargedWorkMeasure

def gapPacketStage (q : ℚ) (m b : ℕ) (code : ℤ) : Option ℕ × ℕ :=
  let (answer, fee) := packedStage q m b code
  (answer, fee + prefixTariff b)

def readMeteredGap (q : ℚ) (n m : ℕ) (bits : ℕ → Bool) (fuel : ℕ) :
    Option (ℕ × ℕ) :=
  if m = 0 ∨ q = 0 then some (0, 0)
  else if q = 1 then some (m, 0)
  else
    let b := 2*addressBits n+5
    let cache : PrefixCache := ⟨b, readPrefix bits b⟩
    (meteredRefine (gapPacketStage q m) bits fuel cache).map
      fun answer => (answer.1, answer.2.2)

private theorem refine_projection {X : Type*} (stage : ℕ → ℤ → Option X × ℕ)
    (bits : ℕ → Bool) (fuel : ℕ) (cache : PrefixCache) :
    (meteredRefine stage bits fuel cache).map (fun r => (r.1, r.2.1.width)) =
    refine (fun r c => (stage r c).1) bits cache.width cache.code fuel := by
  induction fuel generalizing cache with
  | zero => rfl
  | succ fuel ih =>
    rcases h : stage cache.width cache.code with ⟨decision, fee⟩
    cases decision with
    | none =>
      simp only [meteredRefine, refine, h, Option.map_map, Function.comp_def]
      exact ih (cache.append (bits cache.width))
    | some answer => simp [meteredRefine, refine, h]

private theorem gapPacketStage_value (q : ℚ) (m b : ℕ) (code : ℤ) :
    (gapPacketStage q m b code).1 = packedAnswer q m b code :=
  packedStage_value q m b code

theorem readMeteredGap_projection (q : ℚ) (n m : ℕ)
    (bits : ℕ → Bool) (fuel : ℕ) :
    (readMeteredGap q n m bits fuel).map Prod.fst = readGap q n m bits fuel := by
  by_cases he : m = 0 ∨ q = 0
  · simp [readMeteredGap, readGap, he]
  by_cases hq : q = 1
  · simp only [readMeteredGap, readGap, ite_eq_right he, ite_eq_left hq, Option.map_some]
  let b := 2*addressBits n+5
  let cache : PrefixCache := ⟨b, readPrefix bits b⟩
  have h := congrArg (Option.map Prod.fst) (refine_projection (gapPacketStage q m) bits fuel cache)
  simpa only [readMeteredGap, readGap, he, hq, ite_false, Option.map_map, Function.comp_def,
    refineFrom, gapPacketStage_value, b, cache] using h

private theorem stages_executed (q : ℚ) (m : ℕ) (w : ℝ) (b fuel : ℕ)
    {result : ℕ × PrefixCache × ℕ}
    (h : meteredRefine (gapPacketStage q m) (uniformBit w) fuel
      ⟨b, prefixWord b w⟩ = some result) :
    ∃ t, result.2.1.width = b+t ∧
      result.2.2 = ∑ r ∈ Finset.range (t+1), gapStageCost q m (b+r) w ∧
      ∀ r < t, refine (packedAnswer q m) (uniformBit w) b (prefixWord b w) (r+1) = none := by
  induction fuel generalizing b result with
  | zero => simp [meteredRefine] at h
  | succ fuel ih =>
    rcases hs : gapPacketStage q m b (prefixWord b w) with ⟨decision, fee⟩
    have hd : packedAnswer q m b (prefixWord b w) = decision := by
      rw [← gapPacketStage_value, hs]
    have hf : gapStageCost q m b w = fee := by
      rw [← show (gapPacketStage q m b (prefixWord b w)).2 = fee from congrArg Prod.snd hs]
      rfl
    cases decision with
    | some a =>
      simp only [meteredRefine, hs, Option.some.injEq] at h
      subst result
      exact ⟨0, by simp, by simpa using hf.symm, by simp⟩
    | none =>
      simp only [meteredRefine, hs, PrefixCache.append, append_uniformBit,
        Option.map_eq_some_iff] at h
      obtain ⟨tail, ht, rfl⟩ := h
      obtain ⟨t, hwidth, hsum, hfail⟩ := ih (b+1) ht
      refine ⟨t+1, by simpa only [Nat.add_assoc, Nat.add_comm 1] using hwidth, ?_, ?_⟩
      · rw [Finset.sum_range_succ']
        simp only [Nat.add_zero, hf]
        change fee + tail.2.2 = _ + fee
        rw [Nat.add_comm fee, hsum]
        congr 1
        apply Finset.sum_congr rfl
        intro s _
        congr 1
        omega
      · intro r hr
        cases r with
        | zero => simp [refine, hd]
        | succ r =>
          rw [refine, hd, append_uniformBit]
          exact hfail r (by omega)

theorem readMeteredGap_cost (n K k : ℕ) (j : Fin (k+1)) (m fuel : ℕ) (w : ℝ)
    (hw : w ∈ Ioc (0:ℝ) 1) {gap fee : ℕ}
    (h : readMeteredGap (survival n K k j) n m (uniformBit w) fuel = some (gap, fee)) :
    (fee : ℝ≥0∞) ≤ bitGapCharge n K k j m w := by
  let q := survival n K k j
  let b := 2*addressBits n+5
  change readMeteredGap q n m (uniformBit w) fuel = _ at h
  by_cases he : m=0 ∨ q=0
  · simp [readMeteredGap, he] at h
    rw [← h.2, Nat.cast_zero]
    exact zero_le
  by_cases hq : q=1
  · simp only [readMeteredGap, ite_eq_right he, ite_eq_left hq, Option.some.injEq,
      Prod.mk.injEq] at h
    rw [← h.2, Nat.cast_zero]
    exact zero_le
  simp only [readMeteredGap, he, hq, ite_false, readPrefix_uniform w hw,
    Option.map_eq_some_iff] at h
  obtain ⟨result, hresult, happ⟩ := h
  have hfee : result.2.2 = fee := congrArg Prod.snd happ
  obtain ⟨t, _, hs, hfail⟩ := stages_executed q m w b fuel hresult
  let step (r : ℕ) : ℝ≥0∞ :=
    if readGap q n m (uniformBit w) (r+1)=none
    then gapStageCost q m (b+(r+1)) w else 0
  have hf (r : ℕ) (hr : r < t) :
      step r = (gapStageCost q m (b+(r+1)) w : ℝ≥0∞) := by
    unfold step
    simp [readGap, he, hq, refineFrom, b, readPrefix_uniform w hw, hfail r hr]
  have hn : ¬(m=0 ∨ q=0 ∨ q=1) := fun h => h.elim (fun hm => he (.inl hm)) (fun hz => hz.elim (fun hh => he (.inr hh)) hq)
  change _ ≤ if m=0 ∨ q=0 ∨ q=1 then 0 else
    (gapStageCost q m b w : ℝ≥0∞) + ∑' r, step r
  rw [ite_eq_right hn, ← hfee, hs, Nat.cast_sum, Finset.sum_range_succ', Nat.add_zero, add_comm]
  refine add_le_add le_rfl ?_
  refine le_trans ?_ (sum_le_tsum (Finset.range t))
  exact (Finset.sum_congr rfl (fun r hr => (hf r (Finset.mem_range.mp hr)).symm)).le

def meteredDraw (n K k fuel : ℕ) (bits : Fin (k+1) → Fin (n+1) → ℕ → Bool)
    (level : Fin (k+1)) (_old : List ℕ) (serial m : ℕ) : Option (ℕ × ℕ) :=
  if hs : serial < n+1 then
    readMeteredGap (survival (n+1) K k level) (n+1) m (bits level ⟨serial,hs⟩) fuel
  else none

theorem meteredDraw_projection (n K k fuel : ℕ) (bits : Fin (k+1) → Fin (n+1) → ℕ → Bool)
    (level : Fin (k+1)) (old : List ℕ) (serial m : ℕ) :
    (meteredDraw n K k fuel bits level old serial m).map Prod.fst =
      if hs : serial < n+1 then
        readGap (survival (n+1) K k level) (n+1) m (bits level ⟨serial,hs⟩) fuel
      else none := by
  by_cases hs : serial < n+1 <;> simp [meteredDraw, hs, readMeteredGap_projection]

end KVReads.SharedMarks.ChargedBits
