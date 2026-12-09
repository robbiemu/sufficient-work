module

public import KVReads.SharedMarks.ChargedGrid
public import KVReads.SharedMarks.ChargedAccuracyRows
import Mathlib.MeasureTheory.MeasurableSpace.NCard

/-! The final-envelope proposal count on the reader's complete tape. -/

@[expose] public section

open MeasureTheory MeasureTheory.Measure ProbabilityTheory Set
open scoped ProbabilityTheory unitInterval

namespace KVReads.SharedMarks.ChargedCounts

open ChargedAccuracy (tapeLaw unitIntervalProbability unitHit_probability)

private theorem preimage_true (p : I) :
    (fun x : ℝ => x ≤ (p : ℝ)) ⁻¹' ({True} : Set Prop) = Iic (p : ℝ) := by
  ext x
  simp

private theorem measurable_cut (p : I) : Measurable (fun x : ℝ => x ≤ (p : ℝ)) := by
  apply measurable_to_prop
  rw [preimage_true]
  exact measurableSet_Iic

private theorem cut_law (p : I) :
    (intervalLaw 0 1).map (fun x : ℝ => x ≤ (p : ℝ)) = Ber(True, False, p) := by
  apply ext_of_measureReal_singleton
  intro b
  rw [map_measureReal_apply (measurable_cut p) (MeasurableSet.singleton _)]
  by_cases hb : b
  · have heq : b = True := propext ⟨fun _ => trivial, fun _ => hb⟩
    have hfalse : False ∉ ({True} : Set Prop) := fun h => (Set.mem_singleton_iff.mp h).mpr True.intro
    rw [heq, bernoulliMeasure_real_apply_of_mem_of_notMem p (by simp) (by simp) hfalse]
    rw [preimage_true]
    exact unitHit_probability p.2.1 p.2.2
  · have heq : b = False := propext ⟨hb, False.elim⟩
    rw [heq, bernoulliMeasure_real_apply_of_notMem_of_mem p (by simp)
      (by simp only [mem_singleton_iff, true_ne_false, not_false_eq_true]) (by simp)]
    have hpre : (fun x : ℝ => x ≤ (p : ℝ)) ⁻¹' ({False} : Set Prop) = (Iic (p : ℝ))ᶜ := by
      ext x
      simp
    rw [hpre, measureReal_compl measurableSet_Iic, probReal_univ, unitHit_probability p.2.1 p.2.2]

/-- Precisely the eligible addresses at the final cutoff. -/
def hitSet {ι : Type*} (p : I) (u : ι → ℝ) : Set ι := {i | u i ≤ (p : ℝ)}

theorem measurable_hitSet {ι : Type*} (p : I) : Measurable (@hitSet ι p) := by
  change Measurable (fun u : ι → ℝ => MeasurableEquiv.setOfPred (fun i => u i ≤ (p : ℝ)))
  exact MeasurableEquiv.setOfPred.measurable.comp <|
    Measurable.of_eval fun i => (measurable_cut p).comp (measurable_pi_apply i)

theorem hitSet_law {ι : Type*} [Fintype ι] (p : I) :
    (tapeLaw ι).map (hitSet p) = setBer((univ : Set ι), p) := by
  let f : (ι → ℝ) → (ι → Prop) := fun u i => u i ≤ (p : ℝ)
  have hm : Measurable f :=
    Measurable.of_eval fun i => (measurable_cut p).comp (measurable_pi_apply i)
  change (tapeLaw ι).map (MeasurableEquiv.setOfPred ∘ f) = _
  rw [← map_map MeasurableEquiv.setOfPred.measurable hm, setBernoulli_eq_map, infinitePi_eq_pi]
  have hmap := Measure.pi_map_pi (ι := ι) (μ := fun _ => intervalLaw 0 1)
    (fun _ => (measurable_cut p).aemeasurable)
  change (tapeLaw ι).map f = _ at hmap
  rw [hmap]
  simp only [cut_law, mem_univ]
  rfl

noncomputable def finalCount {ι : Type*} (p : I) (u : ι → ℝ) : ℕ := (hitSet p u).ncard

theorem measurable_finalCount {ι : Type*} [Fintype ι] (p : I) : Measurable (@finalCount ι p) :=
  measurable_ncard.comp (measurable_hitSet p)

theorem finalCount_law {ι : Type*} [Fintype ι] (p : I) :
    (tapeLaw ι).map (finalCount p) = Bin(Fintype.card ι, p) := by
  change (tapeLaw ι).map (Set.ncard ∘ hitSet p) = _
  rw [← map_map measurable_ncard (measurable_hitSet p), hitSet_law]
  apply ext_of_measureReal_singleton
  intro k
  rw [map_ncard_setBernoulli_real_singleton Set.finite_univ]
  simp [ProbabilityTheory.binomial_real_singleton]

theorem finalCount_mean {ι : Type*} [Fintype ι] (p : I) :
    ∫ u, (finalCount p u : ℝ) ∂tapeLaw ι = (p : ℝ) * Fintype.card ι := by
  have hl : HasLaw (fun u => (finalCount p u : ℝ)) Bin(ℝ, Fintype.card ι, p) (tapeLaw ι) := by
    refine ⟨(Measurable.of_discrete.comp (measurable_finalCount p)).aemeasurable, ?_⟩
    change (tapeLaw ι).map ((Nat.cast : ℕ → ℝ) ∘ finalCount p) = _
    rw [← map_map Measurable.of_discrete (measurable_finalCount p), finalCount_law]
  exact integral_of_hasLaw_binomial hl

theorem finalCount_integrable {ι : Type*} [Fintype ι] (p : I) :
    Integrable (fun u => (finalCount p u : ℝ)) (tapeLaw ι) := by
  have hi := integrable_binomial (n := Fintype.card ι) (p := p) (fun k => (k : ℝ))
  rw [← finalCount_law (ι := ι) p] at hi
  exact hi.comp_measurable (measurable_finalCount p)

theorem finalCount_cap {ι : Type*} [Fintype ι] (n K : ℕ) (p : I)
    (hp : (Fintype.card ι : ℝ) * (p : ℝ) ≤ 2 * K) :
    (tapeLaw ι).real {u | ChargedGrid.addressCap n K < finalCount p u} ≤ 1 / (n + 1)^3 := by
  have hs : MeasurableSet {k : ℕ | ChargedGrid.addressCap n K < k} :=
    (Set.to_countable _).measurableSet
  change (tapeLaw ι).real (finalCount p ⁻¹' {k : ℕ | ChargedGrid.addressCap n K < k}) ≤ _
  rw [← map_measureReal_apply (measurable_finalCount p) hs, finalCount_law]
  exact ChargedGrid.cap_probability (Fintype.card ι) n K p hp

/-- The integrable charge dominating either original-row count. -/
noncomputable def rowBudget {ι : Type*} (n K : ℕ) (p : I) (u : ι → ℝ) : ℝ :=
  1 + finalCount p u + ({v | ChargedGrid.addressCap n K < finalCount p v} : Set (ι → ℝ)).indicator
    (fun _ => (n : ℝ)) u

private theorem measurable_overCap {ι : Type*} [Fintype ι] (n K : ℕ) (p : I) :
    MeasurableSet {u : ι → ℝ | ChargedGrid.addressCap n K < finalCount p u} :=
  measurableSet_lt measurable_const (measurable_finalCount p)

theorem integrable_rowBudget {ι : Type*} [Fintype ι] (n K : ℕ) (p : I) :
    Integrable (rowBudget n K p) (tapeLaw ι) :=
  ((integrable_const _).add (finalCount_integrable p)).add
    ((integrable_const _).indicator (measurable_overCap n K p))

theorem expected_rowBudget {ι : Type*} [Fintype ι] (n K : ℕ) (p : I)
    (hp : (Fintype.card ι : ℝ) * (p : ℝ) ≤ 2 * K) :
    ∫ u : ι → ℝ, rowBudget n K p u ∂tapeLaw ι ≤ 1 + 2 * K + n / (n + 1)^3 := by
  unfold rowBudget
  let stage := {u : ι → ℝ | ChargedGrid.addressCap n K < finalCount p u}
  change (∫ u, (1 + finalCount p u : ℝ) + stage.indicator (fun _ => (n : ℝ)) u
    ∂tapeLaw ι) ≤ _
  have hi : Integrable (stage.indicator (fun _ => (n : ℝ))) (tapeLaw ι) :=
    (integrable_const _).indicator (measurable_overCap n K p)
  have hf : Integrable (fun u : ι → ℝ => (1 + finalCount p u : ℝ)) (tapeLaw ι) :=
    (integrable_const _).add (finalCount_integrable p)
  have htail := finalCount_cap n K p hp
  have hind : (tapeLaw ι).real stage * n ≤ (n : ℝ) / (n + 1)^3 := by
    unfold stage
    rw [mul_comm, ← mul_one_div]
    exact mul_le_mul_of_nonneg_left htail (Nat.cast_nonneg n)
  calc
    _ = (∫ u : ι → ℝ, (1 + finalCount p u : ℝ) ∂tapeLaw ι) +
         ∫ u, stage.indicator (fun _ => (n : ℝ)) u ∂tapeLaw ι := integral_add hf hi
    _ = 1 + (p : ℝ) * Fintype.card ι + (tapeLaw ι).real stage * n := by
      congr 1
      · calc
          _ = (∫ _ : ι → ℝ, (1 : ℝ) ∂tapeLaw ι) +
              ∫ u, (finalCount p u : ℝ) ∂tapeLaw ι :=
            integral_add (integrable_const _) (finalCount_integrable p)
          _ = _ := by rw [integral_const, probReal_univ, one_smul, finalCount_mean p]
      · exact (integral_indicator_const _ (measurable_overCap n K p)).trans (smul_eq_mul ..)
    _ ≤ _ := by linarith only [mul_comm (p : ℝ) (Fintype.card ι : ℝ), hp, hind]

end KVReads.SharedMarks.ChargedCounts
