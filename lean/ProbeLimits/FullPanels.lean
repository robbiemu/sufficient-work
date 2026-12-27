module

public import ProbeLimits.FullPanels.CleanRule
public import ProbeLimits.FullPanels.Converse
public import ProbeLimits.FullPanels.ExchangeClassifier

/-! The three set and centered-direction rows of the sharp diagnostic theorem.
For arbitrary finite-dimensional gradients the two upper rules use only public
information and their sampled replies. The converse uses a single binary classifier
with common heads, query, lengths, dataset and forward function. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors MeasureTheory

attribute [local instance] drawSpace

/-- The independent insider and outsider sample sizes. -/
def Target.samples : Target → ℕ × ℕ
  | .recall => (9,22)
  | .exactSet | .direction => (16,46)

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

def cleanDiagnostic (readout : κ ↪ ι) (t : Target) : RuleOn Draw ι κ :=
  fun d info ↦
    let e := relabel (info.readoutRank readout)
    rename e (sampled t.samples.1 t.samples.2 d (e.trans info.priority) (fun _ g ↦ cosine info.q g) 0)

/-- The full ranking in readout order, for computing the risk of the rule on a fixed panel. -/
def relabeledRank (readout : κ ↪ ι) (p : Panel ι) : Ranking 16 48 :=
  (relabel ((p.observations readout).readoutRank readout)).trans p.fullRank

theorem clean_probability (readout : κ ↪ ι) (t : Target) (p : Panel ι) :
    (drawLaw t.samples.1 t.samples.2).real (approvals readout (cleanDiagnostic readout t) p) =
      (cleanRisk t.samples.1 t.samples.2 (fun i o ↦
        relabeledRank readout p (.inr o) < relabeledRank readout p (.inl i)) : ℝ) := by
  let e := relabel ((p.observations readout).readoutRank readout)
  let key : Id → EuclideanSpace ℝ ι → ℝ := fun _ g ↦ cosine p.q g
  let tree := fun d ↦ sampled t.samples.1 t.samples.2 d (e.trans p.priority) key 0
  have events : approvals readout (cleanDiagnostic readout t) p =
      {d | (view (tree d) (p.rows ∘ e)).approve = true} := by
    ext d
    exact (congrArg (· = true) (rename_spec e (tree d) p.rows).2).to_iff
  rw [events, sampled_risk]
  let rank := orderBy (e.trans p.priority) (fun k ↦ key k ((p.rows ∘ e) k))
  have same : (fun (i : Fin 16) (o : Fin 48) ↦ rank (.inr o) < rank (.inl i)) =
      (fun i o ↦ relabeledRank readout p (.inr o) < relabeledRank readout p (.inl i)) := by
    funext i o
    exact propext ((orderBy_lt _ _ _ _).trans (orderBy_lt p.priority (fun j ↦ cosine p.q (p.rows j))
      (e (.inr o)) (e (.inl i))).symm)
  change (cleanRisk t.samples.1 t.samples.2 (fun i o ↦ rank (.inr o) < rank (.inl i)) : ℝ) = _
  simp only [same]

theorem clean_meets (readout : κ ↪ ι) (t : Target) :
    MeetsOn readout (drawLaw t.samples.1 t.samples.2) (cleanDiagnostic readout t) t t.cap := by
  obtain ⟨hs,ht,cost⟩ : t.samples.1 ≤ 16 ∧ t.samples.2 ≤ 48 ∧ t.samples.1 + t.samples.2 = t.cap :=
    by cases t <;> decide
  constructor
  · constructor
    · intro p _ d
      let obs := p.observations readout
      let e := relabel (obs.readoutRank readout)
      let tree := sampled t.samples.1 t.samples.2 d (e.trans p.priority) (fun _ g ↦ cosine p.q g) 0
      change (queried (rename e tree) p.rows).card ≤ t.cap
      rw [(rename_spec e tree p.rows).1, card_map]
      exact (sampled_cap _ _ _ _ _ _ _).trans_eq cost
    · intro _ _
      exact MeasurableSpace.measurableSet_top
    · intro p _ perfect
      rw [clean_probability, perfect_rank_accepts (relabeledRank readout p)
        ((relabeled_perfect _ _).mpr perfect) hs ht, Rat.cast_one]
  · intro p dom failure
    rw [clean_probability]
    let h := (p.observations readout).readoutRank readout
    have incorrect (ne : p.winners ≠ p.selected readout) :
        fullTop (relabeledRank readout p) ≠ insiders := (relabeled_perfect h p.fullRank).not.mpr ne
    cases t with
    | «recall» =>
      have hits : (fullTop (relabeledRank readout p)).toLeft.card < 12 := by
        rw [show relabeledRank readout p = (relabel h).trans p.fullRank from rfl, relabeled_hits]
        exact lt_of_not_ge failure
      have bound := recall_upper _ hits
      simpa [Target.samples] using (Rat.cast_le (K := ℝ)).mpr
        (bound.trans (by norm_num : (1683/39104 : ℚ) ≤ 1/20))
    | exactSet =>
      have bound := exact_upper _ (incorrect failure)
      simpa [Target.samples] using (Rat.cast_le (K := ℝ)).mpr
        (bound.trans (by norm_num : (1/24 : ℚ) ≤ 1/20))
    | direction =>
      have ne : p.winners ≠ p.selected readout := by
        intro perfect
        apply failure
        change 4/5 ≤ cosine (center (p.selected readout) p.rows) (center p.winners p.rows)
        rw [perfect]
        exact (aligned_self (by norm_num) (dom.2 rfl).1).2.2
      have bound := exact_upper _ (incorrect ne)
      simpa [Target.samples] using (Rat.cast_le (K := ℝ)).mpr
        (bound.trans (by norm_num : (1/24 : ℚ) ≤ 1/20))

theorem attainable_cap (t : Target) : Attainable t t.cap :=
  fun _ _ _ _ readout ↦ ⟨Draw, drawSpace, drawLaw t.samples.1 t.samples.2,
    draw_probability _ _ (by cases t <;> decide) (by cases t <;> decide),
    cleanDiagnostic readout t, clean_meets readout t⟩

/-- Minimum worst-case distinct probes for each of the three perfect-set promises.
Any finite real gradient space and readout coordinate projection are allowed. The
impossibility already holds for the fixed classifier coordinates in the construction. -/
theorem minimum_cap (t : Target) : IsLeast {b | Attainable t b} t.cap := by
  refine ⟨attainable_cap t, ?_⟩
  intro b possible
  obtain ⟨Ω,m,μ,prob,diagnostic,meets⟩ := possible Coord (Fin 3) classifierReadout
  let : IsProbabilityMeasure μ := prob
  exact necessary meets

theorem sharp_set_direction_caps :
    IsLeast {b | Attainable .recall b} 31 ∧
    IsLeast {b | Attainable .exactSet b} 62 ∧
    IsLeast {b | Attainable .direction b} 62 :=
  ⟨minimum_cap .recall, minimum_cap .exactSet, minimum_cap .direction⟩

end ProbeLimits.FullPanels
