module

public import ProbeLimits.Neighbors.Prior
public import ProbeLimits.Neighbors.Scores
public import ProbeLimits.Neighbors.PrivateCoins
import Mathlib.Tactic.Ring

/-! Build the manuscript's split law from the finite moving-cutoff family, and
select an actual fixed bad panel facing the original private-coin distribution. -/

@[expose] public section

namespace ProbeLimits.Neighbors

open Finset

noncomputable section

private theorem mean_left {m : ℕ} (f : ℕ → ℝ) :
    mean (fun j : Fin (m + 1) ↦ f j.val) =
      (f 0 + ∑ j : Fin m, f (j.val + 1)) / (m + 1 : ℝ) := by
  rw [mean, Fin.sum_univ_succ]
  simp

private theorem mean_right {m : ℕ} (f : ℕ → ℝ) :
    mean (fun j : Fin (m + 1) ↦ f (j.val + 1)) =
      ((∑ j : Fin m, f (j.val + 1)) + f (m + 1)) / (m + 1 : ℝ) := by
  rw [mean, Fin.sum_univ_castSucc]
  simp

private theorem coins_mean {Seed A : Type*} [Fintype Seed] [Fintype A]
    (coins : Coins Seed) (f : Seed → A → ℝ) :
    coins.avg (fun seed ↦ mean (f seed)) = mean (fun w ↦ coins.avg (fun seed ↦ f seed w)) := by
  simp only [Coins.avg, mean, ← mul_div_assoc, ← sum_div, mul_sum]
  rw [sum_comm]

private theorem fixed_ge_mean {A : Type*} [Fintype A] [Nonempty A] (f : A → ℝ) :
    ∃ a, mean f ≤ f a := by
  let n : ℝ := Fintype.card A
  have hn : n ≠ 0 := by
    change (Fintype.card A : ℝ) ≠ 0
    exact_mod_cast Fintype.card_ne_zero
  have normalized : ∑ _ : A, 1 / n = 1 := by simp [nsmul_eq_mul, ← show n = (Fintype.card A : ℝ) by rfl, hn]
  obtain ⟨a, ha⟩ := exists_bad_panel (fun _ : A ↦ 1 / n) f
    (fun _ ↦ div_nonneg zero_le_one (Nat.cast_nonneg _)) normalized
  rw [← mul_sum] at ha
  refine ⟨a, ?_⟩
  simpa only [mean, div_eq_mul_inv, one_mul, mul_comm (n⁻¹)] using ha

namespace Trial

variable {Reply Seed : Type*} [Fintype Seed] {m r b : ℕ} (trial : Trial Reply Seed (m + 1) r)

theorem ordinary_budget (hr : r ≤ 16) : ∑ s : Split b, trial.ordinaryMass s ≤ 1 := by
  have h (v : View) : ∑ s : Split b, ind (v.atSplit s) ≤ 1 :=
    v.split_mass_le.trans (by classical unfold ind; split <;> norm_num)
  calc
    _ = mean (fun j ↦ trial.onPanel (fun w ↦ trial.cutoff.ordinary w j)
          (fun v ↦ ∑ s : Split b, ind (v.atSplit s))) := by
      simp only [ordinaryMass, onPanel_sum, mean_sum]
    _ ≤ mean (fun _ : Fin (m + 1) ↦ (1 : ℝ)) := mean_mono fun j ↦
      (trial.onPanel_mono _ h).trans_eq (trial.onPanel_const hr _ 1)
    _ = 1 := mean_const _

/-- No miss mass or overlap inequality is a hypothesis. All four atoms, the endpoints,
the interior, and the ordinary mass are explicit finite expectations. -/
def toSplitLaw (hr : r ≤ 16) : CapLaw ℝ b r m where
  middle j s := trial.perfectMass (j.val + 1) s
  first s := trial.perfectMass 0 s
  last s := trial.perfectMass (m + 1) s
  middle_nonneg _ _ := trial.onPanel_nonneg _ fun _ ↦ ind_nonneg _
  first_nonneg _ := trial.onPanel_nonneg _ fun _ ↦ ind_nonneg _
  last_nonneg _ := trial.onPanel_nonneg _ fun _ ↦ ind_nonneg _
  ordinary := trial.ordinaryMass
  ordinary_nonneg _ := mean_nonneg fun _ ↦ trial.onPanel_nonneg _ fun _ ↦ ind_nonneg _
  ordinary_sum := trial.ordinary_budget hr
  events := trial.atoms
  missI s := by rw [trial.insider_mass hr, mean_right (fun t ↦ trial.perfectMass t s)]
  missO s := by rw [trial.outsider_mass (by omega), mean_left (fun t ↦ trial.perfectMass t s)]
  overlap s := (trial.overlap_mass hr s).le

/-- The chance of approving this fixed labeled panel, over private coins alone. -/
def fixedRisk {L : ℕ} (t : Trial Reply Seed L r) (panel : Oracle Reply) : ℝ :=
  t.coins.avg fun seed ↦ ind ((view (t.policy seed) panel).approve = true)

/-- A padded rule uses exactly the specified number of distinct IDs on each oracle. -/
def Padded {L : ℕ} (t : Trial Reply Seed L r) (cap : ℕ) : Prop :=
  ∀ seed panel, (view (t.policy seed) panel).insiders.card +
    (view (t.policy seed) panel).outsiders.card = cap

/-- The coverage promise on the actual perfect family, with the panel fixed before the coins. -/
def CoversPerfect {L : ℕ} (t : Trial Reply Seed L r) (p : ℝ) : Prop :=
  ∀ (cut : Fin (L + 1)) (w : Schedule L r), p ≤ t.fixedRisk (t.cutoff.perfect w cut.val)

theorem interior_coverage (hr : r ≤ 16) (p : ℝ) (padding : trial.Padded b)
    (cover : trial.CoversPerfect p) (j : Fin m) :
    p ≤ ∑ s, (trial.toSplitLaw (b := b) hr).middle j s := by
  let := marks_nonempty hr
  let := marks_nonempty (show r ≤ 48 by omega)
  let panel := fun w ↦ trial.cutoff.perfect w (j.val + 1)
  calc
    p = mean (fun _ : Schedule (m + 1) r ↦ p) := (mean_const _).symm
    _ ≤ mean (fun w ↦ trial.fixedRisk (panel w)) :=
      mean_mono (cover ⟨j.val + 1, by have := j.isLt; omega⟩)
    _ = trial.onPanel panel (fun v ↦ ind (v.approve = true)) := (coins_mean _ _).symm
    _ = trial.onPanel panel (fun v ↦ ∑ s : Split b, ind (v.atSplit s)) := by
      unfold onPanel
      congr 1
      funext seed
      apply mean_congr
      intro w
      exact ((view (trial.policy seed) (panel w)).split_mass (padding seed (panel w))).symm
    _ = _ := trial.onPanel_sum _ _

/-- Some fixed step and marked schedule attain at least the average split assurance risk.
The expectation on the right still includes all private coins. -/
theorem exists_fixed_bad (hr : r ≤ 16) :
    ∃ (j : Fin (m + 1)) (w : Schedule (m + 1) r),
      (∑ s : Split b, (trial.atoms s).total) ≤ trial.fixedRisk (trial.cutoff.bad w j) := by
  let := marks_nonempty hr
  let := marks_nonempty (show r ≤ 48 by omega)
  let risk := fun z : Fin (m + 1) × Schedule (m + 1) r ↦ trial.fixedRisk (trial.cutoff.bad z.2 z.1)
  have bound : ∑ s : Split b, (trial.atoms s).total ≤ mean risk := by
    calc
      _ = trial.onBad (fun _ v ↦ ∑ s : Split b, ind (v.atSplit s)) := by
        simp only [atoms_total, onBad_sum]
      _ ≤ trial.onBad (fun _ v ↦ ind (v.approve = true)) :=
        trial.onBad_mono fun _ v ↦ v.split_mass_le
      _ = mean risk := by
        conv_rhs => rw [mean_pair]
        apply mean_congr
        intro j
        exact coins_mean _ _
  obtain ⟨⟨j, w⟩, h⟩ := fixed_ge_mean risk
  exact ⟨j, w, bound.trans h⟩

/-- At 30 probes the 100-step, five-exchange family exceeds the five-percent risk limit. -/
theorem recall_fixed (t : Trial Reply Seed 100 5) (padding : t.Padded 30)
    (cover : t.CoversPerfect 1) :
    ∃ (j : Fin 100) (w : Schedule 100 5),
      (2422406483 / 48382401600 : ℝ) ≤ t.fixedRisk (t.cutoff.bad w j) := by
  have h := recall_lower (t.toSplitLaw (m := 99) (by decide))
    (t.interior_coverage (m := 99) (by decide) 1 padding cover)
  obtain ⟨j, w, hw⟩ := t.exists_fixed_bad (m := 99) (b := 30) (by decide)
  exact ⟨j, w, h.trans hw⟩

/-- At 61 probes the six-step, one-exchange family exceeds the five-percent risk limit. -/
theorem exact_fixed (t : Trial Reply Seed 6 1) (padding : t.Padded 61)
    (cover : t.CoversPerfect 1) :
    ∃ (j : Fin 6) (w : Schedule 6 1), (5 / 96 : ℝ) ≤ t.fixedRisk (t.cutoff.bad w j) := by
  have h := exact_lower (t.toSplitLaw (m := 5) (by decide))
    (t.interior_coverage (m := 5) (by decide) 1 padding cover)
  obtain ⟨j, w, hw⟩ := t.exists_fixed_bad (m := 5) (b := 61) (by decide)
  exact ⟨j, w, h.trans hw⟩

end Trial

namespace RandomPolicy

open MeasureTheory

variable {Ω Reply : Type*} [MeasurableSpace Ω] {L r : ℕ}
variable (c : Cutoff Reply L r) (policy : Ω → Policy Reply) (μ : Measure Ω) [IsProbabilityMeasure μ]

/-- The conventional measurability requirement only concerns approval on the finite family. -/
def MeasurableApprovals : Prop :=
  ∀ p, MeasurableSet {seed | Trial.answers c policy seed p = true}

def Padded (b : ℕ) : Prop :=
  ∀ seed panel, (view (policy seed) panel).insiders.card + (view (policy seed) panel).outsiders.card = b

def CoversPerfect (p : ℝ) : Prop :=
  ∀ (cut : Fin (L + 1)) (w : Schedule L r),
    p ≤ μ.real {seed | (view (policy seed) (c.perfect w cut.val)).approve = true}

theorem fixedRisk_eq_measure (meas : MeasurableApprovals c policy) (p : PanelIndex L r) :
    (Trial.fromMeasure c policy μ meas).fixedRisk (indexedPanel c p) =
      μ.real {seed | (view (policy seed) (indexedPanel c p)).approve = true} :=
  Behavior.probability (Trial.answers c policy) μ meas p

private theorem finite_padding (meas : MeasurableApprovals c policy) {b : ℕ} (padded : Padded policy b) :
    (Trial.fromMeasure c policy μ meas).Padded b := fun _ q ↦ padded _ q

private theorem finite_coverage (meas : MeasurableApprovals c policy) {p : ℝ}
    (cover : CoversPerfect c policy μ p) : (Trial.fromMeasure c policy μ meas).CoversPerfect p :=
  fun cut w ↦ (cover cut w).trans_eq (fixedRisk_eq_measure c policy μ meas (.inl (cut, w))).symm

/-- The fixed numerical-panel lower bound for arbitrary private random seeds. -/
theorem recall_fixed (chain : Cutoff Reply 100 5) (meas : MeasurableApprovals chain policy)
    (padded : Padded policy 30) (cover : CoversPerfect chain policy μ 1) :
    ∃ (j : Fin 100) (w : Schedule 100 5), (2422406483 / 48382401600 : ℝ) ≤
      μ.real {seed | (view (policy seed) (chain.bad w j)).approve = true} := by
  obtain ⟨j, w, h⟩ := Trial.recall_fixed (Trial.fromMeasure chain policy μ meas)
    (finite_padding chain policy μ meas padded) (finite_coverage chain policy μ meas cover)
  exact ⟨j, w, h.trans_eq (fixedRisk_eq_measure chain policy μ meas (.inr (j, w)))⟩

/-- The one-exchange fixed-panel lower bound for arbitrary private random seeds. -/
theorem exact_fixed (chain : Cutoff Reply 6 1) (meas : MeasurableApprovals chain policy)
    (padded : Padded policy 61) (cover : CoversPerfect chain policy μ 1) :
    ∃ (j : Fin 6) (w : Schedule 6 1), (5 / 96 : ℝ) ≤
      μ.real {seed | (view (policy seed) (chain.bad w j)).approve = true} := by
  obtain ⟨j, w, h⟩ := Trial.exact_fixed (Trial.fromMeasure chain policy μ meas)
    (finite_padding chain policy μ meas padded) (finite_coverage chain policy μ meas cover)
  exact ⟨j, w, h.trans_eq (fixedRisk_eq_measure chain policy μ meas (.inr (j, w)))⟩

end RandomPolicy

end
end ProbeLimits.Neighbors
