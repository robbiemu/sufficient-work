module

public import KVReads.SharedMarks.ChargedBitsRequests
public import KVReads.SharedMarks.ChargedExecutionBudget

/-! Sum of the charges of exactly the gap requests reached by the reader. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedBits

open ChargedDiscovery ChargedRefinement ChargedWorkMeasure ChargedLevelArithmetic

private theorem refine_none {X : Type*} (step : ℕ → ℤ → Option X) (w : ℝ) (b fuel : ℕ) :
    refine step (uniformBit w) b (prefixWord b w) fuel = none ↔
      ∀ i : Fin fuel, step (b+i.val) (prefixWord (b+i.val) w) = none := by
  induction fuel generalizing b with
  | zero => simp [refine]
  | succ fuel ih =>
    cases h : step b (prefixWord b w) with
    | some x =>
      simp only [refine,h,reduceCtorEq,false_iff]
      exact fun hh => by simpa [h] using hh 0
    | none =>
      rw [refine,h,append_uniformBit,ih (b+1)]
      constructor
      · intro hall i
        refine Fin.cases (by simpa using h) (fun j => ?_) i
        simpa only [Fin.val_succ,Nat.add_succ,Nat.succ_add] using hall j
      · intro hall i
        simpa only [Fin.val_succ,Nat.add_succ,Nat.succ_add] using hall i.succ

/-- A retry is billed precisely when the integer fair-bit machine has
exhausted the preceding fuel without an answer. Deterministic cases are free. -/
noncomputable def bitGapCharge (n K k : ℕ) (j : Fin (k+1)) (m : ℕ) (w : ℝ) : ℝ≥0∞ :=
  let q := survival n K k j
  let b := 2*addressBits n+5
  if m=0 ∨ q=0 ∨ q=1 then 0 else
    (gapStageCost q m b w : ℝ≥0∞) + ∑' r : ℕ,
      if readGap q n m (uniformBit w) (r+1) = none then
        (gapStageCost q m (b+(r+1)) w : ℝ≥0∞) else 0

theorem bitGapCharge_le (n K k : ℕ) (j : Fin (k+1)) (m : ℕ) (w : ℝ)
    (hw : w ∈ Ioc (0:ℝ) 1) : bitGapCharge n K k j m w ≤ gapCharge n K k j m w := by
  let q := survival n K k j
  let b := 2*addressBits n+5
  by_cases h : m=0 ∨ q=0 ∨ q=1
  · exact (show bitGapCharge n K k j m w = 0 from ite_eq_left h).trans_le zero_le
  have h₁ : ¬ (m=0 ∨ q=0) := by grind
  have h₂ : q ≠ 1 := by grind
  let E (r : ℕ) := {x | gapStage q m (b+r) (prefixWord (b+r) x) = none}
  have hretry (r : ℕ) : readGap q n m (uniformBit w) (r+1) = none ↔ w ∈ retryEvent E r := by
    simp only [readGap, h₁, h₂, ↓reduceIte, Option.map_eq_none_iff, packedAnswer_eq,
      refineFrom, readPrefix_uniform w hw, refine_none, retryEvent, mem_iInter, E, mem_ofPred_eq, b]
  apply le_of_eq
  change (if m=0 ∨ q=0 ∨ q=1 then _ else _) = _
  rw [ite_eq_right h]
  unfold gapCharge executedCharge
  congr 1
  apply tsum_congr
  intro r
  change (if readGap q n m (uniformBit w) (r+1) = none then _ else _) =
    (retryEvent E r).indicator (fun x => (gapStageCost q m (b+(r+1)) x : ℝ≥0∞)) w
  by_cases hr : w ∈ retryEvent E r
  · rw [ite_eq_left ((hretry r).mpr hr),Set.indicator_of_mem hr]
  · rw [ite_eq_right (mt (hretry r).mp hr),Set.indicator_of_notMem hr]

private theorem charge_injection {X I : Type*} [DecidableEq I] (key : X → I)
    (fee : X → ℝ≥0∞) (budget : I → ℝ≥0∞) (xs : List X) (s : Finset I)
    (hn : (xs.map key).Nodup) (ha : ∀ x ∈ xs, key x ∈ s)
    (hc : ∀ x ∈ xs, fee x ≤ budget (key x)) :
    (xs.map fee).sum ≤ ∑ i ∈ s, budget i := by
  induction xs generalizing s with
  | nil => simp
  | cons x xs ih =>
    have hn' := List.nodup_cons.mp hn
    have hx := ha x List.mem_cons_self
    rw [← Finset.add_sum_erase s budget hx, List.map_cons,List.sum_cons]
    refine add_le_add (hc x List.mem_cons_self) (ih _ hn'.2 ?_ (fun a h => hc a (List.mem_cons_of_mem _ h)))
    intro a ha'
    refine Finset.mem_erase.mpr ⟨?_, ha a (List.mem_cons_of_mem _ ha')⟩
    intro h
    exact hn'.1 (h ▸ List.mem_map_of_mem ha')

/-- Charge every reached triple at its actual suffix size. No random prefix
is billed twice under the slot budget, including at an overrun. -/
theorem runRequests_sum_le {Level State Reply : Type*} [Fintype Level]
    (n cap : ℕ) (d : Level → List ℕ → ℕ → ℕ → ℕ) (ctl : PaidControl Level State Reply)
    (levels : List Level) (hn : levels.Nodup) (st : State) (old : List ℕ)
    (fee : Level × ℕ × ℕ → ℝ≥0∞) (budget : Level → Fin (min (n+1) (cap+1)) → ℝ≥0∞)
    (hc : ∀ l i (hi : i < min (n+1) (cap+1)) m, m ≤ n → fee (l,i,m) ≤ budget l ⟨i,hi⟩) :
    ((runRequests n cap d ctl levels st old).map fee).sum ≤ ∑ l, ∑ i, budget l i := by
  classical
  let B := min (n+1) (cap+1)
  have hB : 0 < B := lt_min (by omega) (by omega)
  let xs := runRequests n cap d ctl levels st old
  let key (r : Level × ℕ × ℕ) : Level × Fin B := (r.1, ⟨r.2.1 % B,Nat.mod_lt _ hB⟩)
  let proj (x : Level × Fin B) := (x.1,x.2.val)
  have hsame : xs.map (proj ∘ key) = xs.map (fun r => (r.1,r.2.1)) := by
    apply List.map_congr_left
    intro r hr
    exact Prod.ext rfl (Nat.mod_eq_of_lt (runRequests_bounds _ _ _ _ _ _ _ _ hr).2.1)
  have huniq : (xs.map key).Nodup := by
    apply List.Nodup.of_map proj
    rw [List.map_map,hsame]
    exact runRequests_nodup _ _ _ _ _ _ _ hn
  calc
    _ ≤ ∑ x : Level × Fin B, budget x.1 x.2 := by
      apply charge_injection key fee (fun x => budget x.1 x.2) xs Finset.univ huniq (by simp)
      intro r hr
      obtain ⟨_,hslot,hm⟩ := runRequests_bounds _ _ _ _ _ _ _ _ hr
      have he : (key r).2 = ⟨r.2.1,hslot⟩ := Fin.ext (Nat.mod_eq_of_lt hslot)
      rw [he]
      exact hc _ _ hslot _ hm
    _ = _ := Fintype.sum_prod_type _

end KVReads.SharedMarks.ChargedBits

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBits ChargedGrid ChargedLevelArithmetic ChargedReader ChargedDiscovery ChargedWorkMeasure

noncomputable section

variable {H State Reply : Type*} [Fintype H]

/-- The budget charge for each attempted stage of every reached request. The
retry event uses this request's actual remaining count and its actual uniform. -/
def freshGapCharge (p : Parameters H) (n k : ℕ) (z : Seeds p n k)
    (ctl : PaidControl (Fin (k+1)) State Reply) (st : State) : ℝ≥0∞ :=
  let seed := fun j => z.1 (cutoffIndex p n k j)
  let q := survival (n+1) (target p k) k
  let xs := runRequests n (addressCap (n+1) (target p k))
    (freshDraw (fun j => (q j : ℝ)) seed) ctl (List.finRange (k+1)) st []
  (xs.map (fun r => bitGapCharge (n+1) (target p k) k r.1 r.2.2 (tapeAt (seed r.1) r.2.1))).sum

theorem freshGapCharge_le (p : Parameters H) (n k : ℕ) (z : Seeds p n k)
    (ctl : PaidControl (Fin (k+1)) State Reply) (st : State)
    (hs : ∀ j i, z.1 (cutoffIndex p n k j) i ∈ Ioc (0:ℝ) 1) :
    freshGapCharge p n k z ctl st ≤ 644 * gapBudget p n k (7*addressBits (n+1)+k+21) 4 z := by
  let B := slotCount p n k
  let width := (7*(addressBits (n+1) : ℝ)+k+21)
  let F (j : Fin (k+1)) (i : Fin B) := stageBudget
    (ChargedRefinement.gapAmbiguity (survival (n+1) (target p k) k j) (n+1))
    width 4 (z.1 (cutoffIndex p n k j) (i.castLE (Nat.min_le_left _ _)))
  calc
    _ ≤ ∑ j, ∑ i : Fin B, 644 * F j i := by
      apply runRequests_sum_le _ _ _ _ _ (List.nodup_finRange _) _ _ _
      intro j i hi m hm
      let a : Fin (n+1) := ⟨i,hi.trans_le (Nat.min_le_left _ _)⟩
      have hu := hs j a
      have hseed : tapeAt (z.1 (cutoffIndex p n k j)) i = z.1 (cutoffIndex p n k j) a := by
        have hsmall : i < n+1 := hi.trans_le (Nat.min_le_left _ _)
        rw [tapeAt, dite_eq_left hsmall]
        exact ite_eq_left hu
      simp only [hseed]
      exact (bitGapCharge_le (n+1) (target p k) k j m _ hu).trans
        (gapCharge_le_budget (n+1) (target p k) k j (hm.trans (Nat.le_succ n)) _ hu)
    _ = _ := by simp only [B,gapBudget,F,width,Finset.mul_sum]

theorem ae_freshGapCharge_le (p : Parameters H) (n k : ℕ) :
    ∀ᵐ z ∂seedMeasure p n k, ∀ (ctl : PaidControl (Fin (k+1)) State Reply) (st : State),
      freshGapCharge p n k z ctl st ≤ 644 * gapBudget p n k (7*addressBits (n+1)+k+21) 4 z := by
  have hu : ∀ᵐ w ∂intervalLaw 0 1, w ∈ Ioc (0:ℝ) 1 := by
    have he : intervalLaw 0 1 = volume.restrict (Ioc (0:ℝ) 1) := by
      simp [intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
    rw [he]
    exact ae_restrict_mem measurableSet_Ioc
  have hvalid : ∀ᵐ z ∂seedMeasure p n k, ∀ j i, z.1 (cutoffIndex p n k j) i ∈ Ioc (0:ℝ) 1 :=
    ae_all_iff.2 fun j => ae_all_iff.2 fun i => (evalGap_preserving p n k j i).quasiMeasurePreserving.ae hu
  filter_upwards [hvalid] with z hz ctl st
  exact freshGapCharge_le _ _ _ _ _ _ hz

end
end KVReads.SharedMarks.ChargedSeedCall
