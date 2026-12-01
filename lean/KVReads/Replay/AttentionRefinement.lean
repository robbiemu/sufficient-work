module

public import KVReads.AttentionRefinement.Guard
public import KVReads.AttentionRefinement.SpectralWitness
meta import KVReads.AttentionRefinement.SpectralWitness
public import KVReads.Moments.Parity.Rational
meta import KVReads.Moments.Parity.Rational
public import KVReads.Replay.AttentionRefinement.CenteredPage
meta import KVReads.Replay.AttentionRefinement.CenteredPage
public import KVReads.Replay.AttentionRefinement.SelectedKey
meta import KVReads.Replay.AttentionRefinement.SelectedKey
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic

/-! Exact row, spectral witness, and joint certificate fixtures. The joint fixture
evaluates the guard arithmetic on rational scalars with candidate zero. -/

@[expose] public section

namespace KVReads.Replay.AttentionRefinement

open KVReads.AttentionRefinement KVReads.Moments.Parity
open scoped BigOperators

def levelCounts (r : ℕ) : List ℕ :=
  (List.range (r + 2)).map fun j =>
    (Finset.univ.filter fun i : Row r => level i = j).card

def signedMoment {r : ℕ} (sign : ℤ) (d : ℕ) : ℤ :=
  ∑ i : Row r, keyInteger i ^ d * (sign * valueInteger i)

def negatedNumerator (r : ℕ) : ℤ :=
  ∑ i : Row r, (rationalWeight i : ℤ) * (-valueInteger i)

theorem signedMoment_eq_zero {r d : ℕ} (hd : d ≤ r) :
    signedMoment (r := r) 1 d = 0 := by
  have h := signed_moment_zero hd (1 : ℝ)
  simp only [mul_one] at h
  simp only [signedMoment, one_mul]
  exact_mod_cast h

def radius : Fin 2 → ℚ := ![1, 1 / 2]

def representative : Fin 2 → Fin 2 → ℚ := ![![1, 1], ![1, -1]]

def displacements (x : Fin 2 → ℚ) (i j : Fin 2) : ℚ :=
  representative i j - x j

def gram (x : Fin 2 → ℚ) : Matrix (Fin 2) (Fin 2) ℚ :=
  weightedGram radius (displacements x)

def zeroGram : Matrix (Fin 2) (Fin 2) ℚ :=
  weightedGram (fun _ => 0) (displacements 0)

def estimate : Matrix (Fin 2) (Fin 2) ℚ :=
  !![7 / 4, 3 / 4; 3 / 4, 3 / 2]

def factor : Matrix (Fin 2) (Fin 2) ℚ :=
  !![1, 0; -1 / 2, 1]

theorem spectralBoundary :
    checkSpectralWitness (gram 0) estimate factor 3 (1 / 4) (1 / 2) = true ∧
    checkSpectralWitness (gram 0) estimate factor 3 (1 / 8) (1 / 2) = false ∧
    checkSpectralWitness (gram 0) estimate factor 3 (1 / 4) (1 / 4) = false := by
  repeat' apply And.intro
  all_goals decide +kernel

theorem spectralDegeneracies :
    checkSpectralWitness (gram ![1, 0]) estimate factor 3 (1 / 4) (1 / 2) = false ∧
    checkSpectralWitness zeroGram 0 0 0 0 0 = true := by
  constructor <;> decide +kernel

/-- The accepted exact checker result transfers to the real Gram at candidate zero. -/
theorem spectralFixture_rayleighUpper :
    RayleighUpper
      (weightedGram (fun i => (radius i : ℝ)) (fun i j => (displacements 0 i j : ℝ))) 4 := by
  have h := checked_weightedGram_rayleighUpper radius (displacements 0) estimate factor
    3 (1 / 4) (1 / 2) spectralBoundary.1
  norm_num at h
  exact h

namespace Joint

def trueWeight : Fin 2 → ℚ := ![2, 1]

def midpoint : Fin 2 → ℚ := ![1, 1]

def originalValue : Fin 2 → ℚ := ![1, -1]

def before : Fin 2 → ℚ := ![1 / 2, 0]

def after : Fin 2 → ℚ := Function.update before 1 (-1)

def residualCap (p : Fin 2 → ℚ) (i : Fin 2) : ℚ :=
  trueWeight i * |originalValue i - p i|

def residualTotal (p : Fin 2 → ℚ) : ℚ :=
  ∑ i, residualCap p i

def cachedResidual : ℚ :=
  residualTotal before - residualCap before 1 + residualCap after 1

def representedCap (p : Fin 2 → ℚ) : ℚ :=
  |∑ i, midpoint i * p i|

def keyCap (p : Fin 2 → ℚ) : ℚ :=
  ∑ i, |trueWeight i - midpoint i| * |p i|

/-- The candidate remains zero when the single value page is replaced. -/
def numeratorCap (p : Fin 2 → ℚ) (pageTotal : ℚ) : ℚ :=
  representedCap p + keyCap p + pageTotal

def valueScale : ℚ := max |originalValue 0| |originalValue 1|

def denominator : ℚ := (∑ i, trueWeight i) * valueScale

def normalizedError : ℚ :=
  |(∑ i, trueWeight i * originalValue i) / (∑ i, trueWeight i)| / valueScale

def passes (cap tolerance : ℚ) : Bool :=
  decide (cap ≤ tolerance * denominator)

theorem replaceResidual_eq_recompute : cachedResidual = residualTotal after := by
  have hUpdate : residualCap after =
      Function.update (residualCap before) 1 (residualCap after 1) := by
    funext i
    by_cases h : i = 1
    · subst i
      simp
    · simp [residualCap, after, Function.update_of_ne h]
  unfold cachedResidual residualTotal
  rw [hUpdate, replacePage_eq_recompute]
  simp

theorem thresholdBoundary :
    passes (numeratorCap before (residualTotal before)) (2 / 3) = false ∧
    passes (numeratorCap after cachedResidual) (2 / 3) = true ∧
    passes (numeratorCap after cachedResidual) (1 / 2) = false := by
  repeat' apply And.intro
  all_goals decide +kernel

def realRows (p : Fin 2 → ℚ) (c : Fin 2) (_ : Unit) : ℝ :=
  p c

noncomputable def exactCertificate :
    HeadCertificate (realRows trueWeight) (realRows midpoint) (realRows originalValue)
      (realRows after) (0 : ℝ) where
  representedCap := (representedCap after : ℝ)
  keyCap := (keyCap after : ℝ)
  pageCap i := (residualCap after i : ℝ)
  represented_le := by
    norm_num [representedNumerator, numerator, representedCap, Fin.sum_univ_two,
      realRows, midpoint, after, before, Real.norm_eq_abs, Function.update_of_ne]
  key_le := by
    norm_num [keyNumerator, representedNumerator, numerator, keyCap, Fin.sum_univ_two,
      realRows, trueWeight, midpoint, after, before, Real.norm_eq_abs, Function.update_of_ne]
  page_le := by
    intro i
    fin_cases i <;> norm_num [residualNumerator, residualCap, realRows, trueWeight,
      originalValue, after, before, Real.norm_eq_abs, Function.update_of_ne]

/-- The rational equality check supplies the acceptance premise for the paper's guard. -/
theorem guardFixture_certified :
    ‖denseOutput (realRows trueWeight) (realRows originalValue)‖ ≤
      (2 / 3 : ℝ) * KVReads.AttentionRefinement.valueScale (realRows originalValue) := by
  have hm : mass (realRows trueWeight) = 3 := by
    norm_num [mass, Fin.sum_univ_two, realRows, trueWeight]
  have hy : 1 ≤ ‖realRows originalValue 0 ()‖ := by
    norm_num [realRows, originalValue, Real.norm_eq_abs]
  let den := DenominatorLower.ofParts (zlo := 3) (vlo := 1) (by norm_num) (by norm_num)
    (le_of_eq hm.symm) (hy.trans (norm_le_valueScale (realRows originalValue) 0 ()))
  have hDen : den.lower = (denominator : ℝ) := by
    norm_num [den, DenominatorLower.ofParts, denominator, valueScale, Fin.sum_univ_two,
      trueWeight, originalValue]
  have hTotal : exactCertificate.total = (numeratorCap after cachedResidual : ℝ) := by
    rw [replaceResidual_eq_recompute]
    simp [HeadCertificate.total, exactCertificate, numeratorCap, residualTotal]
  have hRat : numeratorCap after cachedResidual ≤ (2 / 3 : ℚ) * denominator :=
    of_decide_eq_true thresholdBoundary.2.1
  have hp : exactCertificate.total ≤ (2 / 3 : ℝ) * den.lower := by
    rw [hTotal, hDen]
    have hReal := (Rat.cast_le (K := ℝ)).2 hRat
    simpa only [Rat.cast_mul, Rat.cast_div, Rat.cast_ofNat] using hReal
  simpa only [sub_zero] using guard_sound exactCertificate (by rw [hm]; norm_num) den hp

end Joint
end KVReads.Replay.AttentionRefinement

end

public section

open KVReads.AttentionRefinement KVReads.Moments.Parity KVReads.Replay.AttentionRefinement
open scoped BigOperators

private def showList {A : Type*} [ToString A] (xs : List A) : String :=
  String.intercalate "," (xs.map toString)

private def showParity (r : ℕ) : String :=
  let momentDegrees := List.range (r + 1)
  let z := rationalDenominator r
  let n := rationalNumerator r
  let neg := negatedNumerator r
  s!"parity/r={r} rows={Fintype.card (Row r)} levels={showList (levelCounts r)}" ++
    s!" moments={showList (momentDegrees.map (signedMoment (r := r) 1))}" ++
    s!" negated-moments={showList (momentDegrees.map (signedMoment (r := r) (-1)))}" ++
    s!" mass={z} numerator={n} output={rationalOutput r} negated-output={(neg : ℚ) / z}"

private def showMatrix (m : Matrix (Fin 2) (Fin 2) ℚ) : String :=
  let indices := List.finRange 2
  String.intercalate "/" (indices.map fun j => showList (indices.map fun k => m j k))

def main : IO Unit := do
  for r in List.range 7 do
    IO.println (showParity r)
  let base := gram 0
  let changed := gram ![1, 0]
  let shift : ℚ := 3
  let entryCap : ℚ := 1 / 4
  let rowCap : ℚ := 1 / 2
  let baseCheck := checkSpectralWitness base estimate factor shift
  let spectralCap := shift + rowCap + Fintype.card (Fin 2) * entryCap
  IO.println (s!"spectral/base R={∑ i, radius i} gram={showMatrix base}" ++
    s!" defect={showMatrix (gramDefect estimate factor shift)} spectral-cap={spectralCap}")
  IO.println (s!"spectral/enclosure exact-boundary={baseCheck entryCap rowCap}" ++
    s!" smaller-entry-cap={baseCheck (entryCap / 2) rowCap}" ++
    s!" smaller-row-cap={baseCheck entryCap (rowCap / 2)}")
  IO.println (s!"spectral/changed-candidate gram={showMatrix changed}" ++
    s!" stale-enclosure={checkSpectralWitness changed estimate factor shift entryCap rowCap}")
  IO.println s!"spectral/zero-radii gram={showMatrix zeroGram} enclosure={checkSpectralWitness zeroGram 0 0 0 0 0}"
  IO.println (s!"spectral/guard triangle={SelectedKey.triangleCap} accepted-key={SelectedKey.selected SelectedKey.estimate}" ++
    s!" rejected-key={SelectedKey.selected 0}")
  let beforeCap := Joint.residualTotal Joint.before
  let afterCap := Joint.cachedResidual
  let beforeNumerator := Joint.numeratorCap Joint.before beforeCap
  let afterNumerator := Joint.numeratorCap Joint.after afterCap
  IO.println (s!"joint/replace before={beforeCap} old-B={Joint.residualCap Joint.before 1}" ++
    s!" new-B={Joint.residualCap Joint.after 1} cached={afterCap} recomputed={Joint.residualTotal Joint.after}")
  IO.println (s!"joint/guard before-bound={beforeNumerator / Joint.denominator}" ++
    s!" after-bound={afterNumerator / Joint.denominator} normalized-error={Joint.normalizedError}" ++
    s!" before-pass-at-2/3={Joint.passes beforeNumerator (2 / 3)}" ++
    s!" after-pass-at-2/3={Joint.passes afterNumerator (2 / 3)}" ++
    s!" after-pass-at-1/2={Joint.passes afterNumerator (1 / 2)}")
  IO.println (s!"joint/centered-page operator={CenteredPage.spectralCap} endpoint-norm={CenteredPage.endpointNorm}" ++
    s!" interval-cap={CenteredPage.intervalCap} rowwise-cap={CenteredPage.rowwiseCap}" ++
    s!" dense-output={CenteredPage.dense} guard-at-1/3={CenteredPage.guardPass}")
