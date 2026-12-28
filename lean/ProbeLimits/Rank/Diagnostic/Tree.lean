module

public import ProbeLimits.Rank.Diagnostic.Law
public import ProbeLimits.Rank.Diagnostic.Game

/-! The two-half sample as a decision tree. Only the requested replies enter the
pair comparisons, even if unobserved scores are tied. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Rank.Diagnostic

open Finset MeasureTheory

open FullPanels Neighbors

attribute [local instance] sampleSpace
attribute [local irreducible] draws halfMass drawWeight

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

def sampleRows (e : Ranking 16 48) (d : Rank.Draw) : Finset Neighbors.Id :=
  (positions d).map e.symm.toEmbedding

def agree (e : Ranking 16 48) (d : Rank.Draw) (q : EuclideanSpace ℝ ι)
    (priority : Ranking 16 48) (rows : Oracle (EuclideanSpace ℝ ι)) : Prop :=
  independent (inversions (e.symm.trans (orderBy priority (fun i ↦ cosine q (rows i))))) (positions d)

open Classical in
def diagnostic (readout : κ ↪ ι) : RuleOn Rank.Draw ι κ :=
  fun d obs ↦
    if d ∈ draws then
      let e := obs.readoutRank readout
      readInto (sampleRows e d).toList (fun _ ↦ 0)
        (fun rows ↦ decide (agree e d obs.q obs.priority rows))
    else .stop false

private theorem agree_congr {e : Ranking 16 48} {d : Rank.Draw} {q : EuclideanSpace ℝ ι}
    {priority : Ranking 16 48} {rows rows' : Oracle (EuclideanSpace ℝ ι)}
    (h : ∀ i ∈ sampleRows e d, rows i = rows' i) :
    agree e d q priority rows ↔ agree e d q priority rows' := by
  rw [agree,agree, independent_iff_agree, independent_iff_agree]
  simp only [Equiv.trans_apply, orderBy_lt]
  refine forall_congr' fun i ↦ forall_congr' fun hi ↦ forall_congr' fun j ↦
    forall_congr' fun hj ↦ ?_
  rw [h (e.symm i) (mem_map.mpr ⟨i,hi,rfl⟩),h (e.symm j) (mem_map.mpr ⟨j,hj,rfl⟩)]

theorem sample_spec (readout : κ ↪ ι) (p : Panel ι) {d : Rank.Draw} (hd : d ∈ draws) :
    let tree := diagnostic readout d (p.observations readout)
    (FullPanels.queried tree p.rows).card = 14 ∧
    ((view tree p.rows).approve = true ↔ independent (inversions (order readout p)) (positions d)) := by
  classical
  let obs := p.observations readout
  let e := obs.readoutRank readout
  obtain ⟨queries,answer⟩ := readInto_spec (sampleRows e d).toList (fun _ ↦ 0) p.rows
    (fun rows ↦ decide (agree e d obs.q obs.priority rows))
  simp only [diagnostic,hd,↓reduceIte]
  constructor
  · rw [queries,toList_toFinset,sampleRows,card_map]
    exact (sample_card hd).1
  · rw [answer,decide_eq_true_eq]
    change _ ↔ agree e d obs.q obs.priority p.rows
    exact agree_congr (fun i hi ↦ ite_eq_left (mem_toList.mpr hi))

/-- The normalized product weights are the actual probabilities of the tree.
In particular draws outside the finite support cannot affect this risk. -/
theorem approval_probability (readout : κ ↪ ι) (p : Panel ι) :
    law.real (approvals readout (diagnostic readout) p) =
      (rankRisk (inversions (order readout p)) : ℝ) :=
  risk _ _ fun _ hd ↦ (sample_spec readout p hd).2

theorem sufficient {root : ℚ} (upper : UpperCertificate root) (readout : κ ↪ ι) :
    Meets readout law (diagnostic readout) 14 where
  capped p _ d := by
    by_cases hd : d ∈ draws
    · exact (sample_spec readout p hd).1.le
    · simp [diagnostic,hd]
  measurable _ _ := MeasurableSpace.measurableSet_top
  perfect p _ h := by
    have h₀ : order readout p = Equiv.refl Row := by
      unfold order
      rw [h,Equiv.symm_trans_self]
    rw [approval_probability,h₀,perfect_rank_risk,Rat.cast_one]
  safe p _ h := by
    rw [approval_probability]
    have bound := (fourteen_upper upper _ h).trans (by norm_num : (496927925/10000000000 : ℚ) ≤ 1/20)
    simpa using (Rat.cast_le (K := ℝ)).mpr bound

end ProbeLimits.Rank.Diagnostic
