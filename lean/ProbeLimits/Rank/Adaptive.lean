module

public import ProbeLimits.Rank.Census
public import ProbeLimits.Transcripts
public import ProbeLimits.SplitLaw
public import Mathlib.MeasureTheory.Integral.Lebesgue.Add
public import Mathlib.MeasureTheory.Measure.Typeclasses.Probability
public import Mathlib.MeasureTheory.Measure.Real
import Mathlib.Tactic.NormNum

/-! The transcript and averaging steps for the thirteen-probe lower bound. The seed
space may be infinite; only measurable approval events and almost-sure perfect
coverage are required. Marks have the fixed, seed-independent census law. -/

@[expose] public section

namespace ProbeLimits.Rank

open Finset MeasureTheory
open scoped ENNReal

variable {Reply Seed : Type*}

abbrev Rule (Reply : Type*) := ProbeTree Row Reply Bool

def queried (tree : Rule Reply) (oracle : Row → Reply) : Finset Row :=
  ((tree.run oracle).1.map Prod.fst).toFinset

def approval (trees : Seed → Rule Reply) (oracle : Row → Reply) : Set Seed :=
  {seed | ((trees seed).run oracle).2 = true}

/-- Padding depends only on the perfect path. Repeated IDs and early stops are allowed. -/
theorem pad_path (tree : Rule Reply) (base : Row → Reply) (cap : (queried tree base).card ≤ 13) :
    ∃ padded : Finset Row, queried tree base ⊆ padded ∧ padded.card = 13 :=
  exists_superset_card_eq cap (by decide)

theorem run_of_unmarked_path (tree : Rule Reply) (base changed : Row → Reply)
    {marks padded : Finset Row} (locality : ∀ i ∉ marks, base i = changed i)
    (path : queried tree base ⊆ padded) (miss : marks ⊆ paddedᶜ) :
    tree.run base = tree.run changed := by
  apply tree.run_eq_of_miss base changed (· ∈ marks) locality
  intro pair hp hm
  have hq : pair.1 ∈ queried tree base := by
    exact List.mem_toFinset.mpr (List.mem_map.mpr ⟨pair, hp, rfl⟩)
  exact mem_compl.mp (miss hm) (path hq)

/-- For a fixed accepting seed, every missed marked subset is counted among approvals. -/
theorem seed_approval_mass (census : LowerCensus) (tree : Rule Reply)
    (base : Row → Reply) (changed : Finset Row → Row → Reply)
    (locality : ∀ marks i, i ∉ marks → base i = changed marks i)
    (cap : (queried tree base).card ≤ 13) (perfect : (tree.run base).2 = true) :
    231449819300 ≤ ∑ marks ∈ (univ : Finset Row).powerset,
      if (tree.run (changed marks)).2 = true then markWeight marks else 0 := by
  obtain ⟨padded, hpath, hcard⟩ := pad_path tree base cap
  calc
    231449819300 ≤ mass paddedᶜ := missed_mass census hcard
    _ = ∑ marks ∈ paddedᶜ.powerset,
        if (tree.run (changed marks)).2 = true then markWeight marks else 0 := by
      apply sum_congr rfl
      intro marks hm
      have same := run_of_unmarked_path tree base (changed marks) (locality marks) hpath
        (mem_powerset.mp hm)
      rw [← same, ite_eq_left perfect]
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg (powerset_mono.mpr (subset_univ _))
      (fun _ _ _ ↦ Nat.zero_le _)

private def support : Finset (Finset Row) :=
  (univ : Finset Row).powerset.filter (fun marks ↦ 0 < markWeight marks)

private theorem sum_support {A : Type*} [AddCommMonoid A] (f : Finset Row → A)
    (zero : ∀ marks, markWeight marks = 0 → f marks = 0) :
    ∑ marks : support, f marks = ∑ marks ∈ (univ : Finset Row).powerset, f marks := by
  rw [sum_coe_sort, support, sum_filter]
  apply sum_congr rfl
  intro marks _
  by_cases h : 0 < markWeight marks
  · rw [ite_eq_left h]
  · rw [ite_eq_right h, zero marks (Nat.eq_zero_of_not_pos h)]

section Probability

variable [MeasurableSpace Seed] (μ : Measure Seed) [IsProbabilityMeasure μ]

/-- Exchange the seed integral and the finite mark sum. The returned probabilities
are the measures of each fixed panel's own approval event. -/
private theorem integrate_approval_mass (events : Finset Row → Set Seed)
    (meas : ∀ marks, MeasurableSet (events marks))
    (lower : ∀ᵐ seed ∂μ, 231449819300 ≤ ∑ marks ∈ (univ : Finset Row).powerset,
      (events marks).indicator (fun _ ↦ markWeight marks) seed) :
    (231449819300 : ℝ) ≤ ∑ marks ∈ (univ : Finset Row).powerset,
      (markWeight marks : ℝ) * μ.real (events marks) := by
  classical
  let panels := (univ : Finset Row).powerset
  let f (marks : Finset Row) := (events marks).indicator (fun _ : Seed ↦ (markWeight marks : ℝ≥0∞))
  have hpoint : ∀ᵐ seed ∂μ, (231449819300 : ℝ≥0∞) ≤ ∑ marks ∈ panels, f marks seed := by
    filter_upwards [lower] with seed h
    have hc := (Nat.cast_le (α := ℝ≥0∞)).mpr h
    simpa only [f, panels, Set.indicator_apply, Nat.cast_sum, apply_ite, Nat.cast_zero,
      Nat.cast_ofNat] using hc
  have he : (231449819300 : ℝ≥0∞) ≤ ∑ marks ∈ panels, (markWeight marks : ℝ≥0∞) * μ (events marks) := by
    calc
      (231449819300 : ℝ≥0∞) = ∫⁻ _ : Seed, (231449819300 : ℝ≥0∞) ∂μ := by simp
      _ ≤ ∫⁻ seed, ∑ marks ∈ panels, f marks seed ∂μ := lintegral_mono_ae hpoint
      _ = _ := by
        rw [lintegral_finsetSum panels (fun m _ ↦ measurable_const.indicator (meas m))]
        exact sum_congr rfl fun m _ ↦ lintegral_indicator_const (meas m) _
  have hfin (m : Finset Row) : (markWeight m : ℝ≥0∞) * μ (events m) ≠ ⊤ :=
    ENNReal.mul_ne_top (ENNReal.natCast_ne_top _) (measure_ne_top _ _)
  have hreal := ENNReal.toReal_mono (ENNReal.sum_ne_top.mpr fun m _ ↦ hfin m) he
  simpa only [panels, ENNReal.toReal_sum (fun m _ ↦ hfin m), ENNReal.toReal_mul,
    ENNReal.toReal_natCast, ENNReal.toReal_ofNat, measureReal_def] using hreal

/-- A normalized prior supported on genuinely bad inputs yields one fixed bad panel.
Only the complete replies on unmarked IDs must agree with the perfect oracle. -/
theorem fixed_bad_panel (census : LowerCensus) (trees : Seed → Rule Reply)
    (base : Row → Reply) (changed : Finset Row → Row → Reply)
    (locality : ∀ marks i, i ∉ marks → base i = changed marks i)
    (cap : ∀ seed, (queried (trees seed) base).card ≤ 13)
    (perfect : ∀ᵐ seed ∂μ, seed ∈ approval trees base)
    (meas : ∀ marks, MeasurableSet (approval trees (changed marks))) :
    ∃ marks, kendall (movedKey marks) < 1 / 2 ∧
      (231449819300 / 4611371862904 : ℝ) ≤ μ.real (approval trees (changed marks)) := by
  classical
  let risk (marks : Finset Row) := μ.real (approval trees (changed marks))
  have hmass := integrate_approval_mass μ (fun marks ↦ approval trees (changed marks)) meas
    (perfect.mono fun seed h ↦ by
      simpa only [Set.indicator_apply, approval, Set.mem_ofPred_eq] using
        seed_approval_mass census (trees seed) base changed locality (cap seed) h)
  have ht : (∑ marks : support, (markWeight marks : ℝ)) = 4611371862904 := by
    rw [sum_support (fun m ↦ (markWeight m : ℝ)) (fun m hm ↦ by simp [hm]), ← Nat.cast_sum]
    exact_mod_cast total_mass census
  let prior (marks : support) : ℝ := markWeight marks / 4611371862904
  have hprior : ∑ m, prior m = 1 := by
    simp only [prior, ← sum_div, ht]
    norm_num
  obtain ⟨marks, hmax⟩ := exists_bad_panel prior (fun m ↦ risk m) (fun _ ↦ by
    dsimp [prior]; positivity) hprior
  refine ⟨marks, positive_mark_bad (mem_filter.mp marks.property).2, le_trans ?_ hmax⟩
  calc
    (231449819300 / 4611371862904 : ℝ)
        ≤ (∑ m ∈ (univ : Finset Row).powerset, (markWeight m : ℝ) * risk m) / 4611371862904 :=
      div_le_div_of_nonneg_right hmass (by norm_num)
    _ = ∑ m : support, prior m * risk m := by
      rw [← sum_support (fun m ↦ (markWeight m : ℝ) * risk m) (fun m hm ↦ by simp [hm]), sum_div]
      exact sum_congr rfl fun _ _ ↦ by simp only [prior, div_mul_eq_mul_div]

end Probability

end ProbeLimits.Rank
