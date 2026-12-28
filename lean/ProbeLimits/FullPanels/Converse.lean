module

public import ProbeLimits.FullPanels.Family
public import ProbeLimits.FullPanels.Relabel

/-! Transfer the two finite adaptive lower bounds to one realized classifier.
A fixed failing gradient panel is selected before the private seed is drawn. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors MeasureTheory

set_option maxRecDepth 2048

/-- Supply the actual query and candidate loss gradients at this setting. -/
def specimen (priority : Ranking 16 48) (tau : Id → ℝ) : GradientPanel :=
  ⟨gradient (loss (basisInput (.inr ()))) (setting tau),
    fun i ↦ gradient (loss (basisInput (.inl i))) (setting tau), priority⟩

theorem specimen_eq (priority : Ranking 16 48) (tau : Id → ℝ) :
    specimen priority tau = ⟨query, panel tau, priority⟩ := by
  simp [specimen, query_gradient, candidate_gradient]
  rfl

theorem specimen_rows (priority : Ranking 16 48) (tau : Id → ℝ) :
    (specimen priority tau).rows = panel tau := congrArg Panel.rows (specimen_eq priority tau)

theorem specimen_winners (priority : Ranking 16 48) (tau : Id → ℝ) :
    (specimen priority tau).winners = fullTop (orderBy priority (score (panel tau))) := by
  rw [specimen_eq]
  rfl

def common (priority : Ranking 16 48) : PublicData :=
  ⟨query, fun i ↦ WithLp.toLp 2 (headRow i), fun _ ↦ 1, priority⟩

theorem common_observations (priority : Ranking 16 48) (tau : Id → ℝ) (hr : InRange tau) :
    (specimen priority tau).publicData = common priority := by
  rw [specimen_eq]
  unfold Panel.publicData Panel.observations common
  congr 1
  exact funext fun i ↦ row_unit i (hr i)

theorem specimen_selected (priority : Ranking 16 48) (tau : Id → ℝ) :
    (specimen priority tau).selected classifierReadout = insiders := by
  rw [specimen_eq]
  exact head_winners priority tau

theorem specimen_domain (priority : Ranking 16 48) (tau : Id → ℝ) (hr : InRange tau) (t : Target) :
    t.Domain classifierReadout (specimen priority tau) := by
  rw [specimen_eq]
  refine ⟨⟨?_,?_,?_⟩, fun _ ↦ ⟨update_defined tau _,update_defined tau _⟩⟩
  · intro h
    change query = 0 at h
    have hq := query_norm
    norm_num [h] at hq
  · intro h
    have y := congrArg (fun z : Head ↦ z 1) h
    change (1/2 : ℝ) = 0 at y
    norm_num at y
  · intro i
    constructor
    · intro h
      have hu := row_unit i (hr i)
      change row i (tau i) = 0 at h
      simp [h] at hu
    · intro h
      have y := congrArg (fun z : Head ↦ z 2) h
      change delta = 0 at y
      norm_num [delta] at y

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
variable {D : Diagnostic Ω} {t : Target} {b : ℕ}

def numerical (D : Diagnostic Ω) (priority : Ranking 16 48) (budget : ℕ) (hb : budget ≤ 64)
    (seed : Ω) : Policy ℕ := padded budget hb (onLevels (D seed (common priority)))

private theorem decision_eq (c : Conditions μ D t b) (priority : Ranking 16 48) (budget : ℕ)
    (hb : budget ≤ 64) (hc : b ≤ budget) (levels : Oracle ℕ) (hr : InRange (assignment levels))
    (seed : Ω) :
    (view (numerical D priority budget hb seed) levels).approve =
      (view (D seed (specimen priority (assignment levels)).publicData)
        (specimen priority (assignment levels)).rows).approve := by
  let p := specimen priority (assignment levels)
  have obs := common_observations priority (assignment levels) hr
  have cap := (c.capped p (specimen_domain priority _ hr t) seed).trans hc
  change (queried (D seed (specimen priority (assignment levels)).publicData)
    (specimen priority (assignment levels)).rows).card ≤ budget at cap
  rw [obs, specimen_rows] at cap ⊢
  obtain ⟨ids, decision⟩ := onLevels_spec (D seed (common priority)) levels
  exact ((padded_spec budget hb _ levels).2 (ids ▸ cap)).trans decision

private theorem event_eq (c : Conditions μ D t b) (priority : Ranking 16 48) (budget : ℕ)
    (hb : budget ≤ 64) (hc : b ≤ budget) (levels : Oracle ℕ) (hr : InRange (assignment levels)) :
    {seed | (view (numerical D priority budget hb seed) levels).approve = true} =
      event D (specimen priority (assignment levels)) := by
  ext seed
  exact congrArg (· = true) (decision_eq c priority budget hb hc levels hr seed) |>.to_iff

private theorem family_promises {L r : ℕ} (count : 64 + 2*r*L ≤ 1064) (c : Conditions μ D t b)
    (priority : Ranking 16 48) (budget : ℕ) (hb : budget ≤ 64) (hc : b ≤ budget) :
    let policy := numerical D priority budget hb
    RandomPolicy.MeasurableApprovals (scores L r) policy ∧ RandomPolicy.Padded policy budget ∧
    RandomPolicy.CoversPerfect (scores L r) policy μ 1 := by
  refine ⟨?_, padded_counts budget hb _, ?_⟩
  · intro index
    let levels := indexedPanel (scores L r) index
    change MeasurableSet {seed | (view (numerical D priority budget hb seed) levels).approve = true}
    rw [event_eq c _ _ hb hc levels (family_range count index)]
    exact c.measurable _ (specimen_domain priority _ (family_range count index) t)
  · intro cut w
    let levels := (scores L r).perfect w cut
    have hr : InRange (assignment levels) := family_range count (.inl (cut,w))
    rw [event_eq c priority budget hb hc levels hr]
    have top := (specimen_winners priority (assignment levels)).trans (perfect_top count priority w cut)
    exact (c.perfect _ (specimen_domain priority _ hr t) (top.trans (specimen_selected priority _).symm)).ge

variable [IsProbabilityMeasure μ]

/-- For every adaptive diagnostic meeting the perfect-set promise with at most 30
distinct probes, a fixed strict five-exchange classifier setting has adverse risk. -/
theorem recall_adverse (c : Conditions μ D t b) (hb : b ≤ 30) (priority : Ranking 16 48) :
    ∃ tau : Id → ℝ, InRange tau ∧ Function.Injective tau ∧
      (∀ i, ∃ n < 1064, tau i = encode n) ∧ (specimen priority tau).winners.toLeft.card = 11 ∧
      (2422406483/48382401600 : ℝ) ≤ μ.real (event D (specimen priority tau)) := by
  let chain := scores 100 5
  have count : 64 + 2*5*100 ≤ 1064 := by decide
  obtain ⟨meas, pad, cover⟩ := family_promises count c priority 30 (by decide) hb
  obtain ⟨j,w,h⟩ := RandomPolicy.recall_fixed (numerical D priority 30 (by decide)) μ chain meas pad cover
  let tau := assignment (chain.bad w j)
  have hr : InRange tau := family_range count (.inr (j,w))
  refine ⟨tau, hr, family_distinct (.inr (j,w)), fun i ↦ ⟨_, bad_level_lt w j i, rfl⟩, ?_, ?_⟩
  · rw [specimen_winners]
    rw [show fullTop (orderBy priority (score (panel tau))) = badWinners w j from bad_top count priority w j]
    exact (bad_winners w j).2.1
  · rwa [event_eq c priority 30 (by decide) hb (chain.bad w j) hr] at h

/-- At most 61 probes leave one fixed single exchange which fails both exact
membership and the centered cosine comparison, with probability at least 5/96
of approval by the given diagnostic. All the public observations are common. -/
theorem exchange_adverse (c : Conditions μ D t b) (hb : b ≤ 61) (priority : Ranking 16 48) :
    ∃ (tau : Id → ℝ) (i : Fin 16) (o : Fin 48), InRange tau ∧ Function.Injective tau ∧
      (∀ k, ∃ n < 76, tau k = encode n) ∧ (specimen priority tau).winners = exchanged i o ∧
      |cosine (center insiders (specimen priority tau).rows)
        (center (exchanged i o) (specimen priority tau).rows)| < 4/5 ∧
      (5/96 : ℝ) ≤ μ.real (event D (specimen priority tau)) := by
  let chain := scores 6 1
  have count : 64 + 2*1*6 ≤ 1064 := by decide
  obtain ⟨meas, pad, cover⟩ := family_promises count c priority 61 (by decide) hb
  obtain ⟨j,w,h⟩ := RandomPolicy.exact_fixed (numerical D priority 61 (by decide)) μ chain meas pad cover
  let tau := assignment (chain.bad w j)
  have hr : InRange tau := family_range count (.inr (j,w))
  obtain ⟨i,o,hx⟩ := one_bad_exchange w j
  refine ⟨tau,i,o,hr,family_distinct (.inr (j,w)), fun k ↦ ⟨_, bad_level_lt w j k, rfl⟩,
    (specimen_winners priority tau).trans ((bad_top count priority w j).trans hx), ?_, ?_⟩
  · rw [specimen_rows]
    exact (one_exchange tau hr i o).2.2
  rwa [event_eq c priority 61 (by decide) hb (chain.bad w j) hr] at h

theorem necessary (c : Meets μ D t b) : t.cap ≤ b := by
  let priority : Ranking 16 48 := finSumFinEquiv
  by_contra! small
  cases t with
  | «recall» =>
    obtain ⟨tau, hr, _, _, hits, risk⟩ := recall_adverse c.toConditionsOn
      (show b ≤ 30 by change b < 31 at small; omega) priority
    have bad : ¬Target.recall.Passes classifierReadout (specimen priority tau) := by
      unfold Target.Passes
      rw [specimen_selected, inter_insiders, hits]
      exact (by decide : ¬12 ≤ 11)
    linarith only [risk, c.safe _ (specimen_domain _ _ hr _) bad]
  | exactSet =>
    obtain ⟨tau,i,o,hr,_,_,win,_,risk⟩ := exchange_adverse c.toConditionsOn
      (show b ≤ 61 by change b < 62 at small; omega) priority
    have bad : ¬Target.exactSet.Passes classifierReadout (specimen priority tau) := by
      unfold Target.Passes
      rw [specimen_selected]
      intro h
      have outsider : (Sum.inr o : Id) ∈ (specimen priority tau).winners := by simp [win, exchanged]
      simp [h, insiders, headSet] at outsider
    linarith only [risk, c.safe _ (specimen_domain _ _ hr _) bad]
  | direction =>
    obtain ⟨tau,i,o,hr,_,_,win,gap,risk⟩ := exchange_adverse c.toConditionsOn
      (show b ≤ 61 by change b < 62 at small; omega) priority
    have bad : ¬Target.direction.Passes classifierReadout (specimen priority tau) := by
      unfold Target.Passes
      rw [specimen_selected, win]
      exact (lt_of_le_of_lt (le_abs_self _) gap).not_ge
    linarith only [risk, c.safe _ (specimen_domain _ _ hr _) bad]

end ProbeLimits.FullPanels
