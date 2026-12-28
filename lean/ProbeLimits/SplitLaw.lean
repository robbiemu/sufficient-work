module

public import Mathlib.Algebra.BigOperators.Field
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Miss events on two perfect neighbors and their overlap on the bad panel.
All masses lie in an ordered field, including arbitrary real-valued probabilities. -/

@[expose] public section

namespace ProbeLimits

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- Partition of the probability of assurance on the bad panel at one split. -/
structure MissAtoms (K : Type*) [Zero K] [LE K] where
  both : K
  insiderOnly : K
  outsiderOnly : K
  neither : K
  both_nonneg : 0 ≤ both
  insiderOnly_nonneg : 0 ≤ insiderOnly
  outsiderOnly_nonneg : 0 ≤ outsiderOnly
  neither_nonneg : 0 ≤ neither

def MissAtoms.total (e : MissAtoms K) : K := e.both + e.insiderOnly + e.outsiderOnly + e.neither

/-- A chain with `m + 1` bad steps has `m` interior perfect panels and two endpoints.
The neighbor inequalities and ordinary-stack intersection bound are the probabilistic
inputs from the moving-cutoff construction. No terminal risk inequality is assumed. -/
structure SplitLaw (S : Type*) [Fintype S] (K : Type*) [Field K] [LinearOrder K]
    [IsStrictOrderedRing K] (m : ℕ) (x y : S → K) where
  middle : Fin m → S → K
  first : S → K
  last : S → K
  middle_nonneg : ∀ j s, 0 ≤ middle j s
  first_nonneg : ∀ s, 0 ≤ first s
  last_nonneg : ∀ s, 0 ≤ last s
  ordinary : S → K
  ordinary_nonneg : ∀ s, 0 ≤ ordinary s
  ordinary_sum : ∑ s, ordinary s ≤ 1
  events : S → MissAtoms K
  missI : ∀ s, x s * (((∑ j, middle j s) + last s) / (m + 1 : K)) ≤
    (events s).insiderOnly + (events s).both
  missO : ∀ s, y s * ((first s + ∑ j, middle j s) / (m + 1 : K)) ≤
    (events s).outsiderOnly + (events s).both
  overlap : ∀ s, (events s).both ≤ x s * y s * ordinary s

namespace SplitLaw

variable {S : Type*} [Fintype S] {m : ℕ} {x y : S → K}
variable (law : SplitLaw S K m x y)

def interior (s : S) : K := (∑ j, law.middle j s) / (m + 1 : K)

theorem interior_nonneg (s : S) : 0 ≤ law.interior s := by
  exact div_nonneg (sum_nonneg fun j _ ↦ law.middle_nonneg j s) (by positivity)

theorem interior_coverage (p : K) (cover : ∀ j, p ≤ ∑ s, law.middle j s) :
    (m : K) * p / (m + 1 : K) ≤ ∑ s, law.interior s := by
  calc
    (m : K) * p / (m + 1 : K) = (∑ _ : Fin m, p) / (m + 1 : K) := by simp
    _ ≤ (∑ j, ∑ s, law.middle j s) / (m + 1 : K) :=
      div_le_div_of_nonneg_right (sum_le_sum fun j _ ↦ cover j) (by positivity)
    _ = ∑ s, law.interior s := by rw [sum_comm, sum_div]; rfl

/-- Removing the nonnegative endpoint masses from each neighbor gives the two miss bounds. -/
theorem miss_bounds (s : S) (hx : 0 ≤ x s) (hy : 0 ≤ y s) :
    x s * law.interior s ≤ (law.events s).insiderOnly + (law.events s).both ∧
    y s * law.interior s ≤ (law.events s).outsiderOnly + (law.events s).both := by
  have hd : (0 : K) ≤ m + 1 := by positivity
  constructor
  · apply le_trans _ (law.missI s)
    exact mul_le_mul_of_nonneg_left
      (div_le_div_of_nonneg_right (le_add_of_nonneg_right (law.last_nonneg s)) hd) hx
  · apply le_trans _ (law.missO s)
    exact mul_le_mul_of_nonneg_left
      (div_le_div_of_nonneg_right (le_add_of_nonneg_left (law.first_nonneg s)) hd) hy

/-- One-split interpolation in the finite-keys proof. The two candidate lower bounds
coincide when the interior mass equals `max x y * ordinary`. -/
theorem split_bound (s : S) (A : K) (hx : 0 ≤ x s) (hy : 0 ≤ y s) (hsum : A ≤ x s + y s) :
    A * law.interior s ≤ (law.events s).total +
      max (x s) (y s) * max (A - max (x s) (y s)) 0 * law.ordinary s := by
  let M := max (x s) (y s)
  let e := law.events s
  let μ := law.interior s
  let z := law.ordinary s
  change A * μ ≤ e.total + M * max (A - M) 0 * z
  obtain ⟨hI, hO⟩ := law.miss_bounds s hx hy
  change x s * μ ≤ e.insiderOnly + e.both at hI
  change y s * μ ≤ e.outsiderOnly + e.both at hO
  have hop : e.both ≤ x s * y s * z := law.overlap s
  have hbase : M * μ ≤ e.total := by
    rcases le_total (x s) (y s) with h | h
    · rw [show M = y s from max_eq_right h, MissAtoms.total]
      linarith only [hO, e.insiderOnly_nonneg, e.neither_nonneg]
    · rw [show M = x s from max_eq_left h, MissAtoms.total]
      linarith only [hI, e.outsiderOnly_nonneg, e.neither_nonneg]
  have hu : (x s + y s) * μ - x s * y s * z ≤ e.total := by
    unfold MissAtoms.total
    nlinarith only [hI, hO, hop, e.neither_nonneg]
  by_cases hMA : A ≤ M
  · rw [max_eq_right (sub_nonpos.mpr hMA), mul_zero, zero_mul, add_zero]
    exact (mul_le_mul_of_nonneg_right hMA (law.interior_nonneg s)).trans hbase
  have hAM : 0 ≤ A - M := sub_nonneg.mpr (le_of_not_ge hMA)
  rw [max_eq_left hAM]
  by_cases hμ : μ ≤ M * z
  · nlinarith only [hbase, mul_nonneg hAM (sub_nonneg.mpr hμ)]
  · have hprod : (x s + y s - M) * M = x s * y s := by
      rcases le_total (x s) (y s) with h | h
      · simp [M, max_eq_right h]
      · simp [M, max_eq_left h, mul_comm]
    have hgain := mul_nonneg (sub_nonneg.mpr hsum) (sub_nonneg.mpr (le_of_not_ge hμ))
    nlinarith only [hu, hgain, congrArg (· * z) hprod]

/-- Sum the split inequalities, paying the largest intersection charge only once. -/
theorem risk_bound (A P p : K) (hA : 0 ≤ A) (hP : 0 ≤ P)
    (hx : ∀ s, 0 ≤ x s) (hy : ∀ s, 0 ≤ y s) (hsum : ∀ s, A ≤ x s + y s)
    (charge : ∀ s, max (x s) (y s) * max (A - max (x s) (y s)) 0 ≤ P)
    (cover : ∀ j, p ≤ ∑ s, law.middle j s) :
    A * ((m : K) * p / (m + 1 : K)) - P ≤ ∑ s, (law.events s).total := by
  have h := sum_le_sum (s := (univ : Finset S)) fun s _ ↦ (law.split_bound s A
    (hx s) (hy s) (hsum s)).trans (add_le_add_right
      (mul_le_mul_of_nonneg_right (charge s) (law.ordinary_nonneg s)) _)
  rw [← mul_sum, sum_add_distrib, ← mul_sum] at h
  have hmu := mul_le_mul_of_nonneg_left (law.interior_coverage p cover) hA
  have hz : P * (∑ s, law.ordinary s) ≤ P := by
    simpa using mul_le_mul_of_nonneg_left law.ordinary_sum hP
  linarith only [h, hmu, hz]

theorem square_charge (A M : K) : M * max (A - M) 0 ≤ A ^ 2 / 4 := by
  rcases le_total M A with h | h
  · rw [max_eq_left (sub_nonneg.mpr h)]
    nlinarith only [sq_nonneg (M - A / 2)]
  · rw [max_eq_right (sub_nonpos.mpr h), mul_zero]
    positivity

end SplitLaw

/-- A finite normalized bad-panel prior has a fixed panel meeting its average assurance
probability. Each panel's probability may include arbitrary private coins. -/
theorem exists_bad_panel {Panel : Type*} [Fintype Panel] (weight risk : Panel → K)
    (hw : ∀ i, 0 ≤ weight i) (ht : ∑ i, weight i = 1) :
    ∃ i, (∑ j, weight j * risk j) ≤ risk i := by
  have hnonempty : (univ : Finset Panel).Nonempty := by
    apply Finset.nonempty_iff_ne_empty.mpr
    intro hempty
    rw [hempty, sum_empty] at ht
    exact zero_ne_one ht
  obtain ⟨panel, _, hmax⟩ := exists_max_image (univ : Finset Panel) risk hnonempty
  refine ⟨panel, ?_⟩
  have hub := sum_le_sum (s := (univ : Finset Panel)) fun i _ ↦
    mul_le_mul_of_nonneg_left (hmax i (mem_univ _)) (hw i)
  rw [← sum_mul, ht, one_mul] at hub
  exact hub

end ProbeLimits
