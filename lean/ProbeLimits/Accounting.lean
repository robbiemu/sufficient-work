module

public import ProbeLimits.FullPanels
public import ProbeLimits.Rank.Diagnostic.Tree
public import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Tactic.Ring

/-! Distinct full rows after fallback and the corresponding candidate backward-block visits. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Accounting

open MeasureTheory FullPanels Neighbors

variable {Ω : Type*}

open Classical in
/-- Reuse the queried rows on refusal and complete the whole panel. -/
def fullRows (approve : Set Ω) (N : Ω → ℕ) (seed : Ω) : ℕ :=
  if seed ∈ approve then N seed else 64

variable [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]

/-- The expectation needs only the measurable, bounded count on approval. -/
theorem expected_full_rows {approve : Set Ω} {N : Ω → ℕ} {b : ℕ}
    (ha : MeasurableSet approve)
    (hm : Measurable (approve.indicator fun seed ↦ (N seed : ℝ)))
    (cap : ∀ seed ∈ approve, N seed ≤ b) :
    let total := fun seed ↦ (fullRows approve N seed : ℝ)
    let R := ∫ seed, total seed ∂μ
    Integrable total μ ∧
      R = 64 * (1 - μ.real approve) + (∫ seed, approve.indicator (fun s ↦ (N s : ℝ)) seed ∂μ) ∧
      R ≤ 64 - (64 - (b : ℝ)) * μ.real approve := by
  let count := approve.indicator fun seed ↦ (N seed : ℝ)
  let limit := approve.indicator fun _ : Ω ↦ (b : ℝ)
  let refusal := approveᶜ.indicator fun _ : Ω ↦ (64 : ℝ)
  have bounded : count ≤ limit := fun seed ↦
    Set.indicator_le_indicator' fun h ↦ Nat.cast_le.mpr (cap seed h)
  have hl : Integrable limit μ := (integrable_const _).indicator ha
  have hc : Integrable count μ := hl.mono_nonneg hm.aestronglyMeasurable
    (ae_of_all μ (Set.indicator_nonneg fun _ _ ↦ Nat.cast_nonneg _)) (ae_of_all μ bounded)
  have hr : Integrable refusal μ := (integrable_const _).indicator ha.compl
  have split : (fun seed ↦ (fullRows approve N seed : ℝ)) = fun seed ↦ refusal seed + count seed := by
    funext seed
    by_cases h : seed ∈ approve <;> simp [fullRows, count, refusal, h]
  dsimp only
  rw [split]
  have identity : (∫ seed, refusal seed + count seed ∂μ) =
      64 * (1 - μ.real approve) + (∫ seed, count seed ∂μ) := by
    rw [integral_add hr hc, integral_indicator_const _ ha.compl, measureReal_compl ha]
    simp [smul_eq_mul, mul_comm]
  refine ⟨hr.add hc, identity, ?_⟩
  have upper := integral_mono hc hl bounded
  rw [integral_indicator_const _ ha, smul_eq_mul] at upper
  rw [identity]
  calc
    _ ≤ 64 * (1 - μ.real approve) + μ.real approve * b := add_le_add le_rfl upper
    _ = _ := by ring

/-- If every approval reads exactly the cap, its weighted count is automatically measurable. -/
theorem fixed_sample_expectation {approve : Set Ω} {N : Ω → ℕ} {b : ℕ}
    (ha : MeasurableSet approve) (fixed : ∀ seed ∈ approve, N seed = b) :
    Measurable (approve.indicator fun seed ↦ (N seed : ℝ)) ∧
      (∫ seed, (fullRows approve N seed : ℝ) ∂μ) = 64 - (64 - (b : ℝ)) * μ.real approve := by
  have same : (approve.indicator fun seed ↦ (N seed : ℝ)) =
      approve.indicator (fun _ : Ω ↦ (b : ℝ)) :=
    Set.indicator_congr fun seed h ↦ congrArg Nat.cast (fixed seed h)
  have hm : Measurable (approve.indicator fun seed ↦ (N seed : ℝ)) := by
    rw [same]
    exact measurable_const.indicator ha
  refine ⟨hm, ?_⟩
  rw [(expected_full_rows μ ha hm fun seed h ↦ (fixed seed h).le).2.1, same,
    integral_indicator_const _ ha, smul_eq_mul]
  ring

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Count the distinct IDs in the actual adaptive transcript. -/
def probeCount (readout : κ ↪ ι) (rule : RuleOn Ω ι κ) (panel : Panel ι) (seed : Ω) : ℕ :=
  (queried (rule seed (panel.observations readout)) panel.rows).card

/-- All draws on support read the specified number of distinct IDs, including refusals. -/
theorem clean_sample_count (readout : κ ↪ ι) (t : Target) (panel : Panel ι)
    (seed : FullPanels.Draw) (hd : seed ∈ support t.samples.1 t.samples.2) :
    probeCount readout (cleanDiagnostic readout t) panel seed = t.cap := by
  let e := relabel ((panel.observations readout).readoutRank readout)
  let tree := sampled t.samples.1 t.samples.2 seed (e.trans panel.priority)
    (fun _ g ↦ cosine panel.q g) 0
  change (queried (rename e tree) panel.rows).card = _
  rw [(rename_spec e tree panel.rows).1, Finset.card_map]
  rw [show tree = _ from ite_eq_left hd, (sampleTree_spec ..).1, Finset.card_disjSum]
  obtain ⟨inside, outside⟩ := Finset.mem_product.mp hd
  rw [(Finset.mem_powersetCard.mp inside).2, (Finset.mem_powersetCard.mp outside).2]
  cases t <;> rfl

/-- Expected full candidates for one fixed panel under the policy's private seed law. -/
def expectedPolicyRows (readout : κ ↪ ι) (rule : RuleOn Ω ι κ) (panel : Panel ι) : ℝ :=
  ∫ seed, (fullRows (approvals readout rule panel) (probeCount readout rule panel) seed : ℝ) ∂μ

attribute [local instance] drawSpace in
theorem clean_expected_rows (readout : κ ↪ ι) (t : Target) (panel : Panel ι) :
    let law := drawLaw t.samples.1 t.samples.2
    let rule := cleanDiagnostic readout t
    expectedPolicyRows law readout rule panel =
      64 - (64 - (t.cap : ℝ)) * law.real (approvals readout rule panel) := by
  let := draw_probability t.samples.1 t.samples.2 (by cases t <;> decide) (by cases t <;> decide)
  apply (fixed_sample_expectation _ MeasurableSpace.measurableSet_top ?_).2
  intro seed yes
  apply clean_sample_count
  by_contra miss
  simp [approvals, cleanDiagnostic, sampled, miss, rename, view, ProbeTree.run] at yes

attribute [local irreducible] Rank.draws in
theorem rank_count_on_approval (readout : κ ↪ ι) (panel : Panel ι) (seed : Rank.Draw)
    (yes : seed ∈ approvals readout (Rank.Diagnostic.diagnostic readout) panel) :
    probeCount readout (Rank.Diagnostic.diagnostic readout) panel seed = 14 := by
  by_cases hd : seed ∈ Rank.draws
  · exact (Rank.Diagnostic.sample_spec readout panel hd).1
  · change (view (Rank.Diagnostic.diagnostic readout seed _) panel.rows).approve = true at yes
    simp [Rank.Diagnostic.diagnostic, hd, view, ProbeTree.run] at yes

attribute [local instance] Rank.Diagnostic.sampleSpace in
attribute [local irreducible] Rank.Diagnostic.law in
theorem rank_expected_rows (readout : κ ↪ ι) (panel : Panel ι) :
    let rule := Rank.Diagnostic.diagnostic readout
    expectedPolicyRows Rank.Diagnostic.law readout rule panel =
      64 - (64 - 14) * Rank.Diagnostic.law.real (approvals readout rule panel) := by
  let := Rank.Diagnostic.probability
  exact (fixed_sample_expectation Rank.Diagnostic.law MeasurableSpace.measurableSet_top
    (rank_count_on_approval readout panel)).2

/-- The unqueried IDs are exactly the further rows required on refusal after a complete sample. -/
theorem refusal_costs (sample : Finset Id) :
    (sample.card = 14 → sampleᶜ.card = 50) ∧ (sample.card = 31 → sampleᶜ.card = 33) ∧
    (sample.card = 62 → sampleᶜ.card = 2) := by
  have rest : sampleᶜ.card = 64 - sample.card := by simp [Finset.card_compl]
  exact ⟨fun h ↦ by simp [rest, h], fun h ↦ by simp [rest, h], fun h ↦ by simp [rest, h]⟩

/-- Incomplete rows cost `d` blocks each. A completed row costs `L` with resumption
or `d + L` with restart, including its proxy. -/
theorem expected_block_visits (rows : Ω → ℕ) (d L : ℕ) (hd : d ≤ L)
    (hrows : ∀ seed, rows seed ≤ 64) (hi : Integrable (fun seed ↦ (rows seed : ℝ)) μ) :
    let R := ∫ seed, (rows seed : ℝ) ∂μ
    (∫ seed, (((64 - rows seed) * d + rows seed * L : ℕ) : ℝ) ∂μ) =
        64 * (d : ℝ) + (L - d : ℕ) * R ∧
      (∫ seed, (((64 - rows seed) * d + rows seed * (d + L) : ℕ) : ℝ) ∂μ) =
        64 * (d : ℝ) + L * R := by
  have charge (k : ℕ) : (∫ seed, (((64 - rows seed) * d + rows seed * k : ℕ) : ℝ) ∂μ) =
      64 * (d : ℝ) + ((k : ℝ) - d) * (∫ seed, (rows seed : ℝ) ∂μ) := by
    have per (seed) : (((64 - rows seed) * d + rows seed * k : ℕ) : ℝ) =
        64 * (d : ℝ) + ((k : ℝ) - d) * (rows seed : ℝ) := by
      push_cast [Nat.cast_sub (hrows seed)]
      ring
    simp_rw [per]
    rw [integral_add (integrable_const _) (hi.const_mul _),
      integral_const_mul ((k : ℝ) - d) (fun seed ↦ (rows seed : ℝ))]
    simp
  dsimp only
  rw [charge, charge, Nat.cast_sub hd, Nat.cast_add]
  constructor <;> ring

/-- Both seeds approve, but only the true seed asks a question. The trivial sigma algebra
therefore measures approval while failing to measure its weighted distinct-probe count. -/
theorem approval_without_measurable_count (g : Oracle Unit) :
    ∃ rule : Bool → Policy Unit,
      let a := {seed | (view (rule seed) g).approve = true}
      @MeasurableSet Bool ⊥ a ∧
        ¬@Measurable Bool ℝ ⊥ _ (a.indicator fun seed ↦ ((queried (rule seed) g).card : ℝ)) := by
  let tree : Bool → Policy Unit := fun seed ↦
    if seed then .ask (.inl 0) (fun _ ↦ .stop true) else .stop true
  refine ⟨tree, ?_⟩
  have all : {seed | (view (tree seed) g).approve = true} = Set.univ :=
    Set.eq_univ_iff_forall.mpr fun seed ↦ by cases seed <;> rfl
  dsimp only
  rw [all, Set.indicator_univ]
  refine ⟨MeasurableSet.univ, fun hm ↦ ?_⟩
  let single := (fun seed ↦ ((queried (tree seed) g).card : ℝ)) ⁻¹' {1}
  have hit : true ∈ single := by simp [single, tree, queried_ask]
  have miss : false ∉ single := by simp [single, tree]
  obtain empty | whole := MeasurableSpace.measurableSet_bot_iff.mp (hm (measurableSet_singleton 1))
  · change single = ∅ at empty
    exact Set.notMem_empty _ (empty ▸ hit)
  · change single = Set.univ at whole
    exact miss (whole ▸ Set.mem_univ _)

end ProbeLimits.Accounting
