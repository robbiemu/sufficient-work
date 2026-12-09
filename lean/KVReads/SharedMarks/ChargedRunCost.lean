module

public import KVReads.SharedMarks.ChargedCounts
public import KVReads.SharedMarks.ChargedDiscovery
import Mathlib.Data.List.FinRange

/-!
# Original reads on the addressed trace

The length of the retained key list counts distinct purchases. Dense completion
may reread every original row, even the reference. An unfunded proposal never
contributes to the row count.
-/

@[expose] public section

open MeasureTheory Set
open scoped unitInterval

namespace KVReads.SharedMarks.ChargedRunCost

open ChargedCounts ChargedDiscovery ChargedGrid
open ChargedAccuracy (tapeLaw unitIntervalProbability)

variable {Level State Reply : Type*}

/-- Total keys fetched, including rows already bought at the start of this suffix.
The reference purchase is added outside this counter. -/
def keyPurchases (denseRows : ℕ) (oldCount : ℕ) : Run Level Reply → ℕ
  | .finished => oldCount
  | .completed _ paid _ tail => keyPurchases denseRows paid.length tail
  | .overrun _ old bought _ => old.length + bought.length + denseRows

private theorem fund_dense_lengths {fresh bought : List ℕ} {budget trigger : ℕ}
    (h : fund fresh budget = .dense bought trigger) :
    bought.length = budget ∧ budget < fresh.length := by
  by_cases hle : fresh.length ≤ budget
  · rw [fund_complete hle] at h
    contradiction
  · have hlt := Nat.lt_of_not_ge hle
    rw [fund_overrun hlt] at h
    injection h with heq _
    subst bought
    simp [List.length_take, Nat.min_eq_left hlt.le, hlt]

private theorem fund_complete_length {fresh bought : List ℕ} {budget : ℕ}
    (h : fund fresh budget = .complete bought) : fresh.length ≤ budget := by
  by_contra! hlt
  rw [fund_overrun hlt] at h
  contradiction

private theorem filter_count_mono {rows : List ℕ} {p q : ℕ → Bool}
    (h : ∀ i, p i = true → q i = true) : (rows.filter p).length ≤ (rows.filter q).length := by
  have heq : (rows.filter q).filter p = rows.filter p := by
    rw [List.filter_filter]
    congr 1
    funext i
    cases hi : p i <;> simp [hi, h i]
  rw [← heq]
  exact List.filter_sublist.length_le

private theorem filter_counts (rows : List ℕ) {prior hit : ℕ → Bool}
    (h : ∀ i, prior i = true → hit i = true) :
    (rows.filter prior).length + ((rows.filter fun i => !prior i).filter hit).length =
      (rows.filter hit).length := by
  have hp : (rows.filter hit).filter prior = rows.filter prior := by
    rw [List.filter_filter]
    congr 1
    funext i
    cases hi : prior i <;> simp [hi, h i]
  have hf : (rows.filter hit).filter (fun i => !prior i) =
      (rows.filter fun i => !prior i).filter hit := by
    simp [List.filter_filter, Bool.and_comm]
  simpa only [hp, hf, List.length_append] using (List.filter_append_perm prior (rows.filter hit)).length_eq

theorem full_keyPurchases_le (n cap : ℕ) (hit : Level → ℕ → Bool) (limit : ℕ → Bool)
    (control : PaidControl Level State Reply) (levels : List Level) (state : State) (prior : ℕ → Bool)
    (hnest : Nested hit prior levels)
    (hp : ∀ i, prior i = true → limit i = true)
    (hl : ∀ l ∈ levels, ∀ i, hit l i = true → limit i = true)
    (hcap : ((List.range' 0 n).filter prior).length ≤ cap) :
    let finalCount := ((List.range' 0 n).filter limit).length
    let oldCount := ((List.range' 0 n).filter prior).length
    keyPurchases (n + 1) oldCount (runFull n cap hit control levels state prior) ≤
      finalCount + if cap < finalCount then n + 1 else 0 := by
  induction levels generalizing prior state with
  | nil =>
    dsimp [runFull, keyPurchases]
    exact (filter_count_mono hp).trans (Nat.le_add_right _ _)
  | cons l ls ih =>
    let pool := List.range' 0 n
    let old := pool.filter prior
    let fresh := (pool.filter fun i => !prior i).filter (hit l)
    let paid := pool.filter (hit l)
    let final := (pool.filter limit).length
    have hcount : old.length + fresh.length = paid.length := filter_counts pool hnest.1
    have hpaid : paid.length ≤ final := filter_count_mono (hl l (by simp))
    change keyPurchases (n + 1) old.length
      (match fund fresh (cap - old.length) with
      | .dense bought trigger => .overrun l old bought trigger
      | .complete _ =>
        let (reply, next) := control state l paid
        .completed l paid reply (match next with
          | none => .finished
          | some more => runFull n cap hit control ls more (hit l))) ≤ _
    cases hf : fund fresh (cap - old.length) with
    | dense bought trigger =>
      obtain ⟨hb, hx⟩ := fund_dense_lengths hf
      have hfail : cap < final := by
        change old.length ≤ cap at hcap
        omega
      change old.length + bought.length + (n + 1) ≤ final + if cap < final then n + 1 else 0
      rw [ite_eq_left hfail]
      omega
    | complete bought =>
      have hfit := fund_complete_length hf
      have hnew : paid.length ≤ cap := by
        change old.length ≤ cap at hcap
        omega
      rcases hc : control state l paid with ⟨reply, next⟩
      simp only [keyPurchases]
      cases next with
      | none => exact hpaid.trans (Nat.le_add_right _ _)
      | some next =>
        exact ih next (hit l) hnest.2 (hl l (by simp)) (fun j hj => hl j (by simp [hj])) hnew

noncomputable def tapeHit {n : ℕ} (u : Fin n → ℝ) (t : ℝ) (i : ℕ) : Bool := by
  classical
  exact if hi : i < n then decide (u ⟨i, hi⟩ ≤ t) else false

@[simp] theorem tapeHit_fin {n : ℕ} (u : Fin n → ℝ) (t : ℝ) (i : Fin n) :
    tapeHit u t i = true ↔ u i ≤ t := by
  classical
  simp [tapeHit, i.isLt]

theorem tapeHit_mono {n : ℕ} (u : Fin n → ℝ) {s t : ℝ} (h : s ≤ t) :
    ∀ i, tapeHit u s i = true → tapeHit u t i = true := by
  intro i hi
  by_cases hi' : i < n
  · let row : Fin n := ⟨i, hi'⟩
    exact (tapeHit_fin u t row).2 (((tapeHit_fin u s row).1 hi).trans h)
  · simp [tapeHit, hi'] at hi

theorem tapeHit_count {n : ℕ} (u : Fin n → ℝ) (p : I) :
    ((List.range' 0 n).filter (tapeHit u p)).length = finalCount p u := by
  classical
  have hr : (List.finRange n).map Fin.val = List.range' 0 n := by
    apply List.ext_getElem
    · simp
    · intro i hi hi'
      simp
  rw [← hr, List.filter_map, List.length_map, finalCount, Set.ncard_eq_toFinset_card]
  let good := (List.finRange n).filter (tapeHit u p ∘ Fin.val)
  change good.length = _
  have heq : good.toFinset = (hitSet p u).toFinite.toFinset := by
    ext i
    simp [good, hitSet, Function.comp_apply]
  rw [← heq, List.toFinset_card_of_nodup ((List.nodup_finRange n).filter _)]

/-- The sparse trace charge is pointwise dominated by the full-horizon count plus
one dense pass if the cap was overrun. No probability is used in this reduction. -/
theorem sparse_keyPurchases_le {n : ℕ} (K : ℕ) (u : Fin n → ℝ) (p : I)
    (t : Level → ℝ) (control : PaidControl Level State Reply) (levels : List Level) (state : State)
    (hnest : Nested (fun j => tapeHit u (t j)) (fun _ => false) levels)
    (ht : ∀ l ∈ levels, t l ≤ p) :
    let cap := addressCap (n + 1) K
    let hit := fun l => tapeHit u (t l)
    let run := runSparse cap (coupledGaps n hit) control levels state []
    (1 + keyPurchases (n + 1) 0 run : ℕ) ≤ rowBudget (n + 1) K p u := by
  dsimp only
  have heq := sparse_run_eq n (addressCap (n + 1) K) (fun j => tapeHit u (t j))
    control levels state (fun _ => false) hnest
  simp only [List.filter_false] at heq
  rw [heq]
  have h := full_keyPurchases_le n (addressCap (n + 1) K) (fun j => tapeHit u (t j)) (tapeHit u p)
    control levels state (fun _ => false) hnest (by simp)
    (fun j hj => tapeHit_mono u (ht j hj)) (by simp)
  simp only [List.filter_false, List.length_nil, tapeHit_count] at h
  have hc : ((1 + keyPurchases (n + 1) 0 (runFull n (addressCap (n + 1) K)
      (fun l => tapeHit u (t l)) control levels state (fun _ => false)) : ℕ) : ℝ) ≤
      ((1 + (finalCount p u + if addressCap (n + 1) K < finalCount p u then n + 1 else 0) : ℕ) : ℝ) :=
    Nat.cast_le.mpr (Nat.add_le_add_left h 1)
  by_cases hcap : addressCap (n + 1) K < finalCount p u
  · simpa [rowBudget, hcap, add_assoc] using hc
  · simpa [rowBudget, hcap] using hc

end KVReads.SharedMarks.ChargedRunCost
