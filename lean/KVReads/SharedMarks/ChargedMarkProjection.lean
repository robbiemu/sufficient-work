module

public import KVReads.SharedMarks.ChargedLiveMarkBill
public import KVReads.SharedMarks.ChargedBitsOnlineRows

/-! Operational projections for one paid mark visit and for a row's successive
bands. The same prefix is threaded across each chronological band boundary. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedMarkWork ChargedRefinement ChargedScores ChargedReader ChargedBF16Call ChargedDiscovery

def unmeter {α : Type*} (r : α × PrefixCache × ℕ) : α × PrefixCache := (r.1,r.2.1)

theorem meteredRefine_project {X : Type*} (stage : ℕ → ℤ → Option X × ℕ)
    (bits : ℕ → Bool) (fuel : ℕ) (c : PrefixCache) :
    (meteredRefine stage bits fuel c).map unmeter =
      cachedRefine (fun b z => (stage b z).1) bits fuel c := by
  induction fuel generalizing c with
  | zero => rfl
  | succ f ih =>
    rcases hs : stage c.width c.code with ⟨decision,fee⟩
    cases decision with
    | some x => simp [meteredRefine,cachedRefine,hs,unmeter]
    | none =>
      simp only [meteredRefine,cachedRefine,hs]
      rw [← ih]
      cases meteredRefine stage bits f (c.append (bits c.width)) with
      | none => rfl
      | some r => rfl

theorem meteredChecks_project {Q X : Type*} (stage : Q → ℕ → ℤ → Option X × ℕ)
    (bits : ℕ → Bool) (R : ℕ) (qs : List Q) (c : PrefixCache) :
    (meteredChecks stage bits R qs c).map unmeter =
      cachedChecks (fun q b z => (stage q b z).1) bits R qs c := by
  induction qs generalizing c with
  | nil => rfl
  | cons q qs ih =>
    simp only [meteredChecks,cachedChecks]
    rw [← meteredRefine_project]
    cases h : meteredRefine (stage q) bits (R+1-c.width) c with
    | none => rfl
    | some first =>
      rcases first with ⟨x,next,fee⟩
      dsimp only [Option.map,unmeter,bind,Option.bind]
      rw [← ih]
      cases meteredChecks stage bits R qs next with
      | none => rfl
      | some last => rfl

theorem meteredChecks_map {Q T X : Type*} (f : Q → T) (stage : T → ℕ → ℤ → Option X × ℕ)
    (bits : ℕ → Bool) (R : ℕ) (qs : List Q) (c : PrefixCache) :
    meteredChecks stage bits R (qs.map f) c = meteredChecks (fun q => stage (f q)) bits R qs c := by
  induction qs generalizing c with
  | nil => rfl
  | cons q qs ih =>
    simp only [List.map_cons,meteredChecks]
    cases h : meteredRefine (stage (f q)) bits (R+1-c.width) c with
    | none => rfl
    | some first => simp [ih]

theorem meteredChecks_append {Q X : Type*} (stage : Q → ℕ → ℤ → Option X × ℕ)
    (bits : ℕ → Bool) (R : ℕ) (qs more : List Q) (c : PrefixCache) :
    meteredChecks stage bits R (qs ++ more) c = (do
      let first ← meteredChecks stage bits R qs c
      let last ← meteredChecks stage bits R more first.2.1
      pure (first.1 ++ last.1,last.2.1,first.2.2 + last.2.2)) := by
  induction qs generalizing c with
  | nil =>
    simp only [List.nil_append,meteredChecks]
    dsimp only [bind,Option.bind]
    cases meteredChecks stage bits R more c with
    | none => rfl
    | some r => simp
  | cons q qs ih =>
    simp only [List.cons_append,meteredChecks]
    cases h : meteredRefine (stage q) bits (R+1-c.width) c with
    | none => rfl
    | some first =>
      rcases first with ⟨x,next,fee⟩
      dsimp only [bind,Option.bind]
      rw [ih]
      cases hq : meteredChecks stage bits R qs next with
      | none => rfl
      | some middle =>
        rcases middle with ⟨xs,c',charge⟩
        dsimp only
        cases hm : meteredChecks stage bits R more c' with
        | none => simp [hm]
        | some last => simp [hm,Nat.add_assoc]

variable {H κ : Type*} {n d k : ℕ}

/-- The paid score table is computed once for this row/head batch. Only the
local mark refinements enter this result's fee. -/
def askPaidRowMetered (input : Data H κ n d) (p : Parameters H) (j : Fin (k+1)) (i : Fin n)
    (heads : List H) (h : RowHandle k) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    Option (List Bool × RowHandle k × ℕ) :=
  let scores := (paidScores input.query (input.poolKey i) input.refKey heads).1
  let stages := fun (entry : H × ChargedExp.Dyadic) =>
    meteredMark d (fixedCap d) k entry.2 h.birth j (p.upper entry.1)
  (meteredChecks stages (bits h.birth i) R scores h.cache).map fun (answers,c,fee) =>
    (answers,⟨h.birth,c⟩,fee)

theorem askPaidRowMetered_project (input : Data H κ n d) (p : Parameters H) (j : Fin (k+1)) (i : Fin n)
    (heads : List H) (h : RowHandle k) (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    (askPaidRowMetered input p j i heads h bits R).map (fun r => (r.1,r.2.1)) =
      askPaidRow input p j i heads h bits R := by
  dsimp only [askPaidRowMetered,askPaidRow]
  rw [← meteredChecks_project (fun (e : H × ChargedExp.Dyadic) =>
    meteredMark d (fixedCap d) k e.2 h.birth j (p.upper e.1))]
  simp [Option.map_map,Function.comp_def,unmeter]

theorem askPaidRowMetered_checks (input : Data H κ n d) (p : Parameters H)
    (j : Fin (k+1)) (i : Fin n) (heads : List H) (h : RowHandle k)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    askPaidRowMetered input p j i heads h bits R =
      (meteredChecks (fun q : H × Fin (k+1) =>
          meteredMark d (fixedCap d) k (input.numerator q.1 i) h.birth q.2 (p.upper q.1))
        (bits h.birth i) R (heads.map fun x => (x,j)) h.cache).map
          fun (answers,c,fee) => (answers,⟨h.birth,c⟩,fee) := by
  rw [askPaidRowMetered,(paidScores_spec input.query (input.poolKey i) input.refKey heads).1,
    meteredChecks_map,meteredChecks_map]
  rfl

def serveRowMetered [Fintype H] (input : Data H κ n d) (p : Parameters H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (j : Fin (k+1)) (heads : List H) (i : Fin n) : Option (RowRecord n k × ℕ) :=
  let h := (st.handles i).getD (RowHandle.install j)
  (askPaidRowMetered input p j i heads h bits R).map fun r =>
    (⟨i,r.2.1,r.1⟩,r.2.2)

theorem serveRowMetered_project [Fintype H] (input : Data H κ n d) (p : Parameters H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (j : Fin (k+1)) (heads : List H) (i : Fin n) :
    (serveRowMetered input p bits R st j heads i).map Prod.fst = serveRow input p bits R st j heads i := by
  dsimp only [serveRowMetered,serveRow]
  rw [← askPaidRowMetered_project]
  simp [Option.map_map,Function.comp_def]

section Chronological

variable [DecidableEq H]

/-- Run the concrete paid-row comparisons in their actual band-sized batches,
threading the same handle into the next paid band and recording each stage fee. -/
def rowVisitFees (input : Data H κ n d) (p : Parameters H) (order : List H) (i : Fin n)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) :
    Run (Fin (k+1)) (Reply H κ n) → RowHandle k → Option (List Bool × RowHandle k × ℕ)
  | .finished, h | .overrun .., h => some ([],h,0)
  | .completed j paid reply tail, h =>
    if i ∈ retained n paid then do
      let batch ← askPaidRowMetered input p j i (order.filter (fun a => a ∈ reply.checked)) h bits R
      let rest ← rowVisitFees input p order i bits R tail batch.2.1
      pure (batch.1 ++ rest.1, rest.2.1, batch.2.2 + rest.2.2)
    else rowVisitFees input p order i bits R tail h

theorem rowVisitFees_checks (input : Data H κ n d) (p : Parameters H) (order : List H) (i : Fin n)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (run : Run (Fin (k+1)) (Reply H κ n))
    (h : RowHandle k) :
    rowVisitFees input p order i bits R run h =
      (meteredChecks (fun q : H × Fin (k+1) =>
          meteredMark d (fixedCap d) k (input.numerator q.1 i) h.birth q.2 (p.upper q.1))
        (bits h.birth i) R (orderedRowChecks order i run) h.cache).map
          fun (answers,c,fee) => (answers,⟨h.birth,c⟩,fee) := by
  induction run generalizing h with
  | finished | overrun => rfl
  | completed j paid reply tail ih =>
    by_cases hm : i ∈ retained n paid
    · simp only [rowVisitFees,orderedRowChecks,ite_eq_left hm,askPaidRowMetered_checks,
        meteredChecks_append]
      generalize he : meteredChecks _ _ R (List.map _ (List.filter _ order)) h.cache = first
      cases first with
      | none => rfl
      | some a =>
        obtain ⟨xs,c,fee⟩ := a
        dsimp only [Option.map,bind,Option.bind]
        rw [ih]
        cases meteredChecks _ _ R (orderedRowChecks order i tail) c with
        | none => rfl
        | some r => rfl
    · simpa only [rowVisitFees,orderedRowChecks,ite_eq_right hm,List.nil_append] using ih h

variable [Fintype H] [Nonempty H]

/-- Any successful finite row execution has precisely the fee used in the
expectation theorem. Failed precision bounds contribute infinity to the infimum. -/
theorem liveMarkRowBill_eq_visit (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (order : List H)
    (z : Seeds (input.prepare δ₀) n k) (birth : Fin (k+1)) (i : Fin n) (R : ℕ)
    {answers h fee}
    (good : rowVisitFees input (input.prepare δ₀) order i (seedLocalBits (input.prepare δ₀) k z) R
      (liveTrace input δ₀ k z) (RowHandle.install birth) = some (answers,h,fee)) :
    liveMarkRowBill input δ₀ k order z birth i = (fee : ℝ≥0∞) := by
  rw [rowVisitFees_checks, Option.map_eq_some_iff] at good
  obtain ⟨⟨xs,c,bill⟩,hR,he⟩ := good
  obtain rfl : bill = fee := congrArg (fun x : List Bool × RowHandle k × ℕ => x.2.2) he
  unfold liveMarkRowBill
  dsimp only [RowHandle.install,seedLocalBits] at hR
  apply le_antisymm
  · exact (iInf_le _ R).trans_eq (by simp [hR])
  · apply le_iInf
    intro f
    cases hf : meteredChecks _ _ f _ PrefixCache.empty with
    | none => exact le_top
    | some out =>
      have hh := checks_agree _ _ _ _ _ _ hR hf
      rw [← hh]
      rfl

end Chronological

end KVReads.SharedMarks.ChargedSeedCall

