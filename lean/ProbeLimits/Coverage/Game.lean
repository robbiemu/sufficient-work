module

public import ProbeLimits.FullPanels.CleanRule

/-! A stronger direction guarantee on the original real-gradient panels.
The second input to the rule is public priority in the original game. Giving the
full ranking there makes the lower bound stronger. The exact reader ignores it. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage

open Finset Neighbors FullPanels MeasureTheory

variable {ι κ Ω : Type*} [Fintype ι] [Fintype κ] (readout : κ ↪ ι)

def excellent (p : Panel ι) : Prop :=
  999/1000 < cosine (center (p.selected readout) p.rows) (center p.winners p.rows)

abbrev Rule (Ω ι κ : Type*) [Fintype ι] [Fintype κ] :=
  Ω → Observations ι κ → Ranking 16 48 → Policy (EuclideanSpace ℝ ι)

def tree (giveOrder : Bool) (rule : Rule Ω ι κ) (p : Panel ι) (ω : Ω) :=
  rule ω (p.observations readout) (if giveOrder then p.fullRank else p.priority)

def approved (giveOrder : Bool) (rule : Rule Ω ι κ) (p : Panel ι) : Set Ω :=
  {ω | ((tree readout giveOrder rule p ω).run p.rows).2 = true}

/-- Safety and coverage are tested on each fixed panel, with no distribution on
the inputs. Only the probability of approval has to be defined. -/
structure Meets {Ω : Type*} [MeasurableSpace Ω] (giveOrder requirePerfect : Bool)
    (μ : Measure Ω) (rule : Rule Ω ι κ) (b : ℕ) : Prop where
  capped : ∀ p, Target.direction.Domain readout p → ∀ ω,
    (queried (tree readout giveOrder rule p ω) p.rows).card ≤ b
  measurable : ∀ p, Target.direction.Domain readout p →
    MeasurableSet (approved readout giveOrder rule p)
  safe : ∀ p, Target.direction.Domain readout p → ¬Target.direction.Passes readout p →
    μ.real (approved readout giveOrder rule p) ≤ 1/20
  covered : ∀ p, Target.direction.Domain readout p → excellent readout p →
    1/10 ≤ μ.real (approved readout giveOrder rule p)
  perfect : requirePerfect = true → ∀ p, Target.direction.Domain readout p →
    p.winners = p.selected readout → μ.real (approved readout giveOrder rule p) = 1

def possible (giveOrder requirePerfect : Bool) (b : ℕ) : Prop :=
  ∀ (ι κ : Type) [Fintype ι] [Fintype κ] (r : κ ↪ ι),
    ∃ (Ω : Type) (m : MeasurableSpace Ω) (μ : @Measure Ω m),
      IsProbabilityMeasure μ ∧ ∃ rule : Rule Ω ι κ, Meets r giveOrder requirePerfect μ rule b

/-- Read every gradient once. Public observations supply the query and tie priority. -/
def exactReader : Rule Unit ι κ := by
  classical
  exact fun _ obs _ ↦ readInto univ.toList (fun _ ↦ 0)
    fun rows ↦ decide (Target.direction.Passes readout ⟨obs.q, rows, obs.priority⟩)

theorem exact_event (giveOrder : Bool) (p : Panel ι) :
    approved readout giveOrder (exactReader readout) p =
      { _u : Unit | Target.direction.Passes readout p } := by
  classical
  ext ω
  have h := (readInto_spec univ.toList (fun _ ↦ 0) p.rows
    (fun rows ↦ decide (Target.direction.Passes readout ⟨p.q, rows, p.priority⟩))).2
  change (view (tree readout giveOrder (exactReader readout) p ω) p.rows).approve = true ↔
    Target.direction.Passes readout p
  simpa [tree, exactReader, Panel.observations] using! (iff_of_eq (congrArg (· = true) h))

theorem exact_solution (giveOrder requirePerfect : Bool) :
    possible giveOrder requirePerfect 64 := by
  intro ι κ _ _ r
  let μ := Measure.dirac ()
  refine ⟨Unit, inferInstance, μ, inferInstance, exactReader r, ?_⟩
  constructor
  · intro p _ ω
    simpa using card_le_univ (queried (tree r giveOrder (exactReader r) p ω) p.rows)
  · intro p _
    rw [exact_event]
    by_cases h : Target.direction.Passes r p <;> simp [h]
  · intro p _ h
    simp [exact_event, h]
  · intro p _ h
    have pass : Target.direction.Passes r p := by
      unfold excellent at h
      exact le_trans (by norm_num : (4:ℝ)/5 ≤ 999/1000) h.le
    simp [exact_event, pass, Measure.real]
    norm_num
  · intro _ p dom eq
    have nz := norm_ne_zero_iff.mpr (dom.2 rfl).1
    have pass : Target.direction.Passes r p := by
      simp only [Target.Passes, eq, cosine, real_inner_self_eq_norm_sq, sq,
        div_self (mul_ne_zero nz nz)]
      norm_num
    simp [exact_event, pass, Measure.real]

end ProbeLimits.Coverage
