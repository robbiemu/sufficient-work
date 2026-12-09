module

public import KVReads.SharedMarks.ChargedBitsOnlineRows
public import KVReads.SharedMarks.ChargedTraceChecks

/-! The concrete head enumeration on the paid transcript. The source of each
comparison and its cached predecessor are retained in their execution order. -/

@[expose] public section

open MeasureTheory

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedDiscovery ChargedReader ChargedBF16Call

variable {H κ : Type*} [DecidableEq H] {n k d : ℕ}

def orderedRowChecks (order : List H) (i : Fin n) : Run (Fin (k+1)) (Reply H κ n) → List (H × Fin (k+1))
  | .finished | .overrun .. => []
  | .completed j paid reply tail =>
    (if i ∈ retained n paid then (order.filter (fun h => h ∈ reply.checked)).map (fun h => (h,j)) else []) ++
      orderedRowChecks order i tail

theorem orderedRowChecks_mem (order : List H) (i : Fin n) (run : Run (Fin (k+1)) (Reply H κ n))
    {q : H × Fin (k+1)} (hq : q ∈ orderedRowChecks order i run) : q ∈ rowChecks i run := by
  induction run with
  | finished | overrun => simp [orderedRowChecks] at hq
  | completed j paid reply tail ih =>
    by_cases he : i ∈ retained n paid
    · simp only [orderedRowChecks,rowChecks,ite_eq_left he,List.mem_append] at hq ⊢
      rcases hq with h|h
      · obtain ⟨a,ha,rfl⟩ := List.mem_map.mp h
        exact Or.inl (List.mem_map.mpr ⟨a,Finset.mem_toList.mpr (of_decide_eq_true (List.mem_filter.mp ha).2),rfl⟩)
      · exact Or.inr (ih h)
    · simp only [orderedRowChecks,ite_eq_right he,List.nil_append] at hq
      simpa only [rowChecks,ite_eq_right he,List.nil_append] using ih hq

theorem orderedRowChecks_nodup (order : List H) (ho : order.Nodup) (i : Fin n)
    (run : Run (Fin (k+1)) (Reply H κ n)) (h : (checkedLevels run).Nodup) :
    (orderedRowChecks order i run).Nodup := by
  induction run with
  | finished | overrun => simp [orderedRowChecks]
  | completed j paid reply tail ih =>
    obtain ⟨hnext,hlevels⟩ := List.nodup_cons.mp h
    by_cases he : i ∈ retained n paid
    · simp only [orderedRowChecks,ite_eq_left he,List.nodup_append]
      have hinj : Function.Injective (fun a : H => (a,j)) := fun _ _ heq => congrArg Prod.fst heq
      refine ⟨(ho.filter _).map hinj,ih hlevels,?_⟩
      intro q hq x hx heq
      obtain ⟨a,_,rfl⟩ := List.mem_map.mp hq
      subst x
      exact hnext (rowChecks_level i tail (orderedRowChecks_mem order i tail hx))
    · simpa only [orderedRowChecks,ite_eq_right he,List.nil_append] using ih hlevels

theorem orderedRowChecks_perm (order : List H) (ho : order.Nodup) (allHeads : ∀ h, h ∈ order)
    (i : Fin n) (run : Run (Fin (k+1)) (Reply H κ n)) :
    (orderedRowChecks order i run).Perm (rowChecks i run) := by
  induction run with
  | finished | overrun => exact .nil
  | completed j paid reply tail ih =>
    by_cases he : i ∈ retained n paid
    · simp only [orderedRowChecks,rowChecks,ite_eq_left he]
      apply List.Perm.append _ ih
      apply List.Perm.map
      exact (List.perm_ext_iff_of_nodup (ho.filter _) reply.checked.nodup_toList).mpr
        (fun h => by simp [allHeads h])
    · simpa only [orderedRowChecks,rowChecks,ite_eq_right he,List.nil_append] using ih

theorem live_orderedChecks_entered [Fintype H] [Nonempty H] (input : Data H κ n d) (δ₀ : ℚ)
    (k : ℕ) (order : List H) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, ∀ i : Fin n, ∀ q ∈ orderedRowChecks order i (liveTrace input δ₀ k z),
      ∃ j, z.1 ∈ entered p k j i := by
  filter_upwards [live_rowChecks_entered input δ₀ k] with z hz i q hq
  exact hz i q (orderedRowChecks_mem order i _ hq)

end KVReads.SharedMarks.ChargedSeedCall
