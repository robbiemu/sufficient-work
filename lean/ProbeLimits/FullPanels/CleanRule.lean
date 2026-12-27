module

public import ProbeLimits.FullPanels.Rule
public import Mathlib.Probability.UniformOn

/-! Realize the clean-test upper bounds by a probe tree. A private draw consists of
independent uniform subsets from the two strata. On this draw only the listed
replies are read, after which every sampled cross-stratum pair is compared. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors MeasureTheory ProbabilityTheory

variable {Reply : Type*}

/-- Store the requested replies before applying a deterministic decision to the table. -/
def readInto (ids : List Id) (known : Oracle Reply) (decision : Oracle Reply → Bool) : Policy Reply :=
  match ids with
  | [] => .stop (decision known)
  | i :: rest => .ask i (fun reply ↦ readInto rest (Function.update known i reply) decision)

theorem readInto_spec (ids : List Id) (known oracle : Oracle Reply) (decision : Oracle Reply → Bool) :
    queried (readInto ids known decision) oracle = ids.toFinset ∧
    (view (readInto ids known decision) oracle).approve =
      decision (fun j ↦ if j ∈ ids then oracle j else known j) := by
  induction ids generalizing known with
  | nil => simp [readInto, view, ProbeTree.run]
  | cons i rest ih =>
    obtain ⟨probes, answer⟩ := ih (Function.update known i (oracle i))
    constructor
    · simp only [readInto, queried_ask, probes, List.toFinset_cons]
    · refine answer.trans (congrArg decision ?_)
      funext j
      by_cases hr : j ∈ rest <;> by_cases hi : j = i <;> simp [hr, hi, Function.update]

abbrev Draw := Finset (Fin 16) × Finset (Fin 48)

def support (s t : ℕ) : Finset Draw := samples 16 s ×ˢ samples 48 t

def passesSample (d : Draw) (priority : Ranking 16 48) (key : Id → Reply → ℝ)
    (rows : Oracle Reply) : Prop :=
  ∀ i ∈ d.1, ∀ o ∈ d.2,
    ¬(key (.inl i) (rows (.inl i)) < key (.inr o) (rows (.inr o)) ∨
      key (.inl i) (rows (.inl i)) = key (.inr o) (rows (.inr o)) ∧ priority (.inr o) < priority (.inl i))

/-- After the public relabeling, the scalar key at each queried ID depends on its own
full reply. The unused slots of the table start at a fixed dummy reply. -/
def sampleTree (d : Draw) (priority : Ranking 16 48) (key : Id → Reply → ℝ)
    (dummy : Reply) : Policy Reply := by
  classical
  exact readInto (d.1.disjSum d.2).toList (fun _ ↦ dummy)
    (fun rows ↦ decide (passesSample d priority key rows))

theorem sampleTree_spec (d : Draw) (priority : Ranking 16 48) (key : Id → Reply → ℝ)
    (dummy : Reply) (g : Oracle Reply) :
    queried (sampleTree d priority key dummy) g = d.1.disjSum d.2 ∧
    ((view (sampleTree d priority key dummy) g).approve = true ↔
      ∀ i ∈ d.1, ∀ o ∈ d.2, ¬orderBy priority (fun k ↦ key k (g k)) (.inr o) <
        orderBy priority (fun k ↦ key k (g k)) (.inl i)) := by
  classical
  unfold sampleTree
  obtain ⟨probes, answer⟩ := readInto_spec (d.1.disjSum d.2).toList (fun _ ↦ dummy) g
    (fun rows ↦ decide (passesSample d priority key rows))
  refine ⟨probes.trans (toList_toFinset _), ?_⟩
  rw [answer, decide_eq_true_eq]
  simp only [passesSample, orderBy_lt]
  refine forall_congr' fun i ↦ forall_congr' fun hi ↦ forall_congr' fun o ↦ forall_congr' fun ho ↦ ?_
  simp [hi, ho]

@[instance_reducible] def drawSpace : MeasurableSpace Draw := ⊤
attribute [local instance] drawSpace

def drawLaw (s t : ℕ) : Measure Draw := uniformOn (support s t : Set Draw)

theorem draw_probability (s t : ℕ) (hs : s ≤ 16) (ht : t ≤ 48) : IsProbabilityMeasure (drawLaw s t) := by
  apply isProbabilityMeasure_uniformOn' (support s t).finite_toSet _ MeasurableSpace.measurableSet_top
  change (support s t).Nonempty
  apply card_pos.mp
  rw [support, card_product, samples_card, samples_card]
  exact Nat.mul_pos (Nat.choose_pos hs) (Nat.choose_pos ht)

def sampled (s t : ℕ) (d : Draw) (priority : Ranking 16 48) (key : Id → Reply → ℝ)
    (dummy : Reply) : Policy Reply :=
  if d ∈ support s t then sampleTree d priority key dummy else .stop false

theorem sampled_cap (s t : ℕ) (d : Draw) (priority : Ranking 16 48) (key : Id → Reply → ℝ)
    (dummy : Reply) (g : Oracle Reply) : (queried (sampled s t d priority key dummy) g).card ≤ s+t := by
  by_cases h : d ∈ support s t
  · rw [sampled, ite_eq_left h, (sampleTree_spec d priority key dummy g).1, card_disjSum]
    obtain ⟨hi,ho⟩ := mem_product.mp h
    exact (congrArg₂ Nat.add (mem_powersetCard.mp hi).2 (mem_powersetCard.mp ho).2).le
  · simp [sampled, h]

/-- The approval probability on the actual probe tree is the cardinal ratio in the
clean-sample theorem, for any row-local score and public tie priority. -/
theorem sampled_risk (s t : ℕ) (priority : Ranking 16 48) (key : Id → Reply → ℝ)
    (dummy : Reply) (g : Oracle Reply) :
    (drawLaw s t).real {d | (view (sampled s t d priority key dummy) g).approve = true} =
      (cleanRisk s t (fun i o ↦ orderBy priority (fun k ↦ key k (g k)) (.inr o) <
        orderBy priority (fun k ↦ key k (g k)) (.inl i)) : ℝ) := by
  classical
  let rank := orderBy priority (fun k ↦ key k (g k))
  let yes := (support s t).filter fun d ↦ ∀ i ∈ d.1, ∀ o ∈ d.2, ¬rank (.inr o) < rank (.inl i)
  have events : {d | (view (sampled s t d priority key dummy) g).approve = true} = (yes : Set Draw) := by
    ext d
    by_cases h : d ∈ support s t
    · simp [yes, sampled, h, (sampleTree_spec d priority key dummy g).2, rank]
    · simp [yes, sampled, h, view, ProbeTree.run]
  rw [events, measureReal_def, drawLaw,
    uniformOn_apply_finset' (s := support s t) (t := yes)
      (show MeasurableSet (support s t : Set Draw) from MeasurableSpace.measurableSet_top)
      (show MeasurableSet (yes : Set Draw) from MeasurableSpace.measurableSet_top),
    inter_eq_right.mpr (filter_subset _ _)]
  simp [support, cleanRisk, rank]

end ProbeLimits.FullPanels
