module

public import ProbeLimits.Neighbors.MissEvents
import Mathlib.Tactic.Linarith

/-! Average the four disjoint events on the real bad runs. All perfect, bad, and
ordinary runs use one private-coin distribution, independent of the marked schedule. -/

@[expose] public section

namespace ProbeLimits.Neighbors

open Finset

noncomputable section

/-- The probe model after conditioning on the reserve assignments and on the orders
used within each marked block. The policy's independent private coins have finite support. -/
structure Trial (Reply Seed : Type*) [Fintype Seed] (L r : ℕ) where
  cutoff : Cutoff Reply L r
  coins : Coins Seed
  policy : Seed → Policy Reply

def partition {b r : ℕ} (s : Split b) (marks : MarkPair r) (v : View) : MissAtoms ℝ :=
  let a := v.atSplit s
  let i := Disjoint v.insiders marks.1.val
  let o := Disjoint v.outsiders marks.2.val
  { both := ind (a ∧ i ∧ o), insiderOnly := ind (a ∧ i ∧ ¬o),
    outsiderOnly := ind (a ∧ ¬i ∧ o), neither := ind (a ∧ ¬i ∧ ¬o),
    both_nonneg := ind_nonneg _, insiderOnly_nonneg := ind_nonneg _,
    outsiderOnly_nonneg := ind_nonneg _, neither_nonneg := ind_nonneg _ }

theorem partition_insider {b r : ℕ} (s : Split b) (marks : MarkPair r) (v : View) :
    (partition s marks v).insiderOnly + (partition s marks v).both =
      ind (v.atSplit s ∧ Disjoint v.insiders marks.1.val) := by
  by_cases ha : v.atSplit s <;> by_cases hi : Disjoint v.insiders marks.1.val <;>
    by_cases ho : Disjoint v.outsiders marks.2.val <;> simp [partition, ind, ha, hi, ho]

theorem partition_outsider {b r : ℕ} (s : Split b) (marks : MarkPair r) (v : View) :
    (partition s marks v).outsiderOnly + (partition s marks v).both =
      ind (v.atSplit s ∧ Disjoint v.outsiders marks.2.val) := by
  by_cases ha : v.atSplit s <;> by_cases hi : Disjoint v.insiders marks.1.val <;>
    by_cases ho : Disjoint v.outsiders marks.2.val <;> simp [partition, ind, ha, hi, ho]

theorem partition_total {b r : ℕ} (s : Split b) (marks : MarkPair r) (v : View) :
    (partition s marks v).total = ind (v.atSplit s) := by
  by_cases ha : v.atSplit s <;> by_cases hi : Disjoint v.insiders marks.1.val <;>
    by_cases ho : Disjoint v.outsiders marks.2.val <;> simp [partition, MissAtoms.total, ind, ha, hi, ho]

namespace Trial

variable {Reply Seed : Type*} [Fintype Seed] {L r b : ℕ} (trial : Trial Reply Seed L r)

def onPanel (panel : Schedule L r → Oracle Reply) (f : View → ℝ) : ℝ :=
  trial.coins.avg fun seed ↦ mean fun w ↦ f (view (trial.policy seed) (panel w))

def onStep (j : Fin L) (f : MarkPair r → View → ℝ) : ℝ :=
  trial.coins.avg fun seed ↦ mean fun w ↦ f (w j) (view (trial.policy seed) (trial.cutoff.bad w j))

def onBad (f : MarkPair r → View → ℝ) : ℝ := mean fun j ↦ trial.onStep j f

theorem onPanel_nonneg (panel) {f : View → ℝ} (h : ∀ v, 0 ≤ f v) : 0 ≤ trial.onPanel panel f :=
  trial.coins.avg_nonneg fun _ ↦ mean_nonneg fun _ ↦ h _

theorem onPanel_mono (panel) {f g : View → ℝ} (h : ∀ v, f v ≤ g v) :
    trial.onPanel panel f ≤ trial.onPanel panel g :=
  trial.coins.avg_mono fun _ ↦ mean_mono fun _ ↦ h _

theorem onPanel_sum {A : Type*} [Fintype A] (panel) (f : A → View → ℝ) :
    trial.onPanel panel (fun v ↦ ∑ a, f a v) = ∑ a, trial.onPanel panel (f a) := by
  simp only [onPanel, mean_sum, Coins.avg_sum]

theorem onPanel_const (hr : r ≤ 16) (panel) (c : ℝ) : trial.onPanel panel (fun _ ↦ c) = c := by
  let := marks_nonempty hr
  let := marks_nonempty (show r ≤ 48 by omega)
  simp only [onPanel, mean_const, Coins.avg_const]

theorem onBad_nonneg {f : MarkPair r → View → ℝ} (h : ∀ u v, 0 ≤ f u v) : 0 ≤ trial.onBad f :=
  mean_nonneg fun _ ↦ trial.coins.avg_nonneg fun _ ↦ mean_nonneg fun _ ↦ h _ _

theorem onBad_mono {f g : MarkPair r → View → ℝ} (h : ∀ u v, f u v ≤ g u v) :
    trial.onBad f ≤ trial.onBad g :=
  mean_mono fun _ ↦ trial.coins.avg_mono fun _ ↦ mean_mono fun _ ↦ h _ _

theorem onBad_add (f g : MarkPair r → View → ℝ) :
    trial.onBad (fun u v ↦ f u v + g u v) = trial.onBad f + trial.onBad g := by
  simp only [onBad, onStep, mean_add, Coins.avg_add]

theorem onBad_sum {A : Type*} [Fintype A] (f : A → MarkPair r → View → ℝ) :
    trial.onBad (fun u v ↦ ∑ a, f a u v) = ∑ a, trial.onBad (f a) := by
  simp only [onBad, onStep, mean_sum, Coins.avg_sum]

/-- These four numbers are measured on the same genuine bad-panel prior. -/
def atoms (s : Split b) : MissAtoms ℝ where
  both := trial.onBad (fun u v ↦ (partition s u v).both)
  insiderOnly := trial.onBad (fun u v ↦ (partition s u v).insiderOnly)
  outsiderOnly := trial.onBad (fun u v ↦ (partition s u v).outsiderOnly)
  neither := trial.onBad (fun u v ↦ (partition s u v).neither)
  both_nonneg := trial.onBad_nonneg fun u v ↦ (partition s u v).both_nonneg
  insiderOnly_nonneg := trial.onBad_nonneg fun u v ↦ (partition s u v).insiderOnly_nonneg
  outsiderOnly_nonneg := trial.onBad_nonneg fun u v ↦ (partition s u v).outsiderOnly_nonneg
  neither_nonneg := trial.onBad_nonneg fun u v ↦ (partition s u v).neither_nonneg

theorem atoms_total (s : Split b) :
    (trial.atoms s).total = trial.onBad (fun _ v ↦ ind (v.atSplit s)) := by
  calc
    _ = trial.onBad (fun u v ↦ (partition s u v).total) := by
      simp only [atoms, MissAtoms.total, onBad_add]
    _ = _ := by simp only [partition_total]

def perfectMass (cut : ℕ) (s : Split b) : ℝ :=
  trial.onPanel (fun w ↦ trial.cutoff.perfect w cut) (fun v ↦ ind (v.atSplit s))

def ordinaryMass (s : Split b) : ℝ :=
  mean fun j ↦ trial.onPanel (fun w ↦ trial.cutoff.ordinary w j) (fun v ↦ ind (v.atSplit s))

theorem insider_mass (hr : r ≤ 16) (s : Split b) :
    (trial.atoms s).insiderOnly + (trial.atoms s).both =
      (x r s : ℝ) * mean (fun j : Fin L ↦ trial.perfectMass (j.val + 1) s) := by
  change trial.onBad _ + trial.onBad _ = _
  rw [← onBad_add]
  simp only [partition_insider, onBad, onStep, perfectMass, onPanel, trial.cutoff.step_missI _ hr,
    Coins.avg_mul, mean_mul]

theorem outsider_mass (hr : r ≤ 48) (s : Split b) :
    (trial.atoms s).outsiderOnly + (trial.atoms s).both =
      (y r s : ℝ) * mean (fun j : Fin L ↦ trial.perfectMass j.val s) := by
  change trial.onBad _ + trial.onBad _ = _
  rw [← onBad_add]
  simp only [partition_outsider, onBad, onStep, perfectMass, onPanel, trial.cutoff.step_missO _ hr,
    Coins.avg_mul, mean_mul]

theorem overlap_mass (hr : r ≤ 16) (s : Split b) :
    (trial.atoms s).both = (x r s : ℝ) * (y r s : ℝ) * trial.ordinaryMass s := by
  simp only [atoms, partition, onBad, onStep, ordinaryMass, onPanel,
    trial.cutoff.step_overlap _ hr, Coins.avg_mul, mean_mul]

end Trial

end

end ProbeLimits.Neighbors
