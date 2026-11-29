module

public import WalshSigns.Prepared
public import WalshSigns.Prefix
public import WalshSigns.Walsh
public import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.Ring

/-! A single merge, including its shared shift, materialized butterfly, and moment invariant. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns

structure SelectedData (K : Type*) (m k : ℕ) where
  maskTable : CubeTable (ZMod 2) k
  spectra : Vector (CubeTable K k) m
  means : Vector K m
  /-- Exact-real operation allowance accumulated during the merges. -/
  work : ℕ

abbrev Selected := SelectedData ℝ

namespace Selected

variable {m k : ℕ}

def mask (a : Selected m k) : Bits k → ZMod 2 := a.maskTable.get

def spectrum (a : Selected m k) (i : Fin m) : Bits k → ℝ := a.spectra[i].get

def mean (a : Selected m k) (i : Fin m) : ℝ := a.means[i]

noncomputable def moments (temperature : ℝ) (a : Selected m k) (i : Fin m) (t : Bits k) : ℝ :=
  Real.cosh (temperature * a.spectrum i t)

end Selected

namespace SelectedData

export Selected (mask spectrum mean moments)

end SelectedData

namespace Selected

variable {m k : ℕ}

def spectrumCache {K : Type*} [Field K] [ScalarOracle K] (temperature : K) : {k : ℕ} →
    CubeTable K k → Prefix.MeanTree K k
  | _, .leaf x => .leaf (ScalarOracle.cosh (temperature * x))
  | _, .branch l r =>
    let left := spectrumCache temperature l
    let right := spectrumCache temperature r
    .branch ((left.root + right.root) / 2) left right

theorem spectrumCache_eq_tabulate (temperature : ℝ) (data : CubeTable ℝ k) :
    spectrumCache temperature data =
      Prefix.MeanTree.tabulate k (fun t => Real.cosh (temperature * data.get t)) := by
  induction data with
  | leaf x => rfl
  | branch l r il ir =>
    simp [spectrumCache, Prefix.MeanTree.tabulate, il, ir]

def prefixCells {K : Type*} [Field K] [ScalarOracle K] (temperature : K) (w : Vector K m)
    (l r : SelectedData K m k) : List (Prefix.Cell K k) := (List.finRange m).map fun i =>
  ⟨w[i], spectrumCache temperature l.spectra[i], spectrumCache temperature r.spectra[i]⟩

def prefixRun {K : Type*} [Field K] [LinearOrder K] [ScalarOracle K] (temperature : K)
    (w : Vector K m) (l r : SelectedData K m k) : Prefix.Run k :=
  Prefix.run k (prefixCells temperature w l r)

theorem prefixCells_length (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    (prefixCells temperature w l r).length = m := by simp [prefixCells]

theorem prefixRun_shift_eq (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    (prefixRun temperature w l r).shift =
      chooseShift k (fun i : Fin m => w[i]) (l.moments temperature) (r.moments temperature) := by
  rw [chooseShift_finRange]
  simp only [prefixRun, prefixCells, Prefix.roots, spectrumCache_eq_tabulate]
  rfl

def butterfly {K : Type*} [Field K] (b : Bits k) (l r : CubeTable K k) : CubeTable K (k + 1) :=
  let shifted := r.translate b
  .branch (l.zipWith (· + ·) shifted) (l.zipWith (· - ·) shifted)

/-- Charge the leaf moments, butterfly and parent means, plus the recorded cost of
cached means and prefix comparisons. -/
def mergeAllowance (m k prefixOps : ℕ) : ℕ := 14 * m * 2 ^ k + prefixOps

def merge {K : Type*} [Field K] [LinearOrder K] [ScalarOracle K] (temperature : K) (w : Vector K m)
    (l r : SelectedData K m k) : SelectedData K m (k + 1) :=
  let cells := prefixCells temperature w l r
  let choice := Prefix.run k cells
  let b := choice.shift
  let mask := CubeTable.branch l.maskTable (r.maskTable.zipWith (· + ·) (CubeTable.parityTable k b))
  let spectra := l.spectra.zipWith (butterfly b) r.spectra
  let means := spectra.map (fun data => data.fold (fun x => ScalarOracle.cosh (temperature * x))
    (fun u v => (u + v) / 2))
  ⟨mask, spectra, means, l.work + r.work + mergeAllowance m k (Prefix.treeBuildOps cells + choice.realOps)⟩

theorem merge_mask_zero (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) (t : Bits k) :
    (merge temperature w l r).mask (bitsCons 0 t) = l.mask t := by
  simp [merge, mask]

theorem merge_mask_one (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) (t : Bits k) :
    (merge temperature w l r).mask (bitsCons 1 t) =
      r.mask t + dot (prefixRun temperature w l r).shift t := by
  simp [merge, mask, prefixRun, CubeTable.get_parityTable]

theorem merge_spectrum_zero (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k)
    (i : Fin m) (t : Bits k) : (merge temperature w l r).spectrum i (bitsCons 0 t) =
      l.spectrum i t + r.spectrum i (t + (prefixRun temperature w l r).shift) := by
  simp [merge, spectrum, butterfly, prefixRun, CubeTable.get_translate]

theorem merge_spectrum_one (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k)
    (i : Fin m) (t : Bits k) : (merge temperature w l r).spectrum i (bitsCons 1 t) =
      l.spectrum i t - r.spectrum i (t + (prefixRun temperature w l r).shift) := by
  simp [merge, spectrum, butterfly, prefixRun, CubeTable.get_translate]

theorem merge_mean (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) (i : Fin m) :
    (merge temperature w l r).mean i = avg ((merge temperature w l r).moments temperature i) := by
  change (merge temperature w l r).means[i.val] = avg (fun t =>
    Real.cosh (temperature * (merge temperature w l r).spectra[i.val].get t))
  simp [merge, CubeTable.fold_avg]

private theorem avg_half (f g : Bits k → ℝ) :
    (avg f + avg g) / 2 = avg (fun t => (f t + g t) / 2) := by
  simp only [avg, div_eq_mul_inv]
  rw [← Finset.sum_mul, Finset.sum_add_distrib]
  ring

private theorem cosh_butterfly (temperature x y : ℝ) :
    (Real.cosh (temperature * (x + y)) + Real.cosh (temperature * (x - y))) / 2 =
      Real.cosh (temperature * x) * Real.cosh (temperature * y) := by
  rw [mul_add, mul_sub, Real.cosh_add, Real.cosh_sub]
  ring

theorem merge_mean_correlation (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k)
    (i : Fin m) : (merge temperature w l r).mean i =
      avg (fun t => l.moments temperature i t *
        r.moments temperature i (t + (prefixRun temperature w l r).shift)) := by
  rw [merge_mean, avgBitsSucc]
  simp only [moments, merge_spectrum_zero, merge_spectrum_one]
  rw [avg_half]
  simp only [cosh_butterfly]

/-- At a fixed outside weight, the greedy merge pays at most the product of the child means. -/
theorem merge_potential_le (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k)
    (hl : ∀ i, l.mean i = avg (l.moments temperature i))
    (hr : ∀ i, r.mean i = avg (r.moments temperature i)) :
    (∑ i : Fin m, w[i] * (merge temperature w l r).mean i) ≤
      ∑ i : Fin m, w[i] * (l.mean i * r.mean i) := by
  simp_rw [merge_mean_correlation, hl, hr, prefixRun_shift_eq]
  exact chooseShift_score_le k (fun i : Fin m => w[i]) (l.moments temperature) (r.moments temperature)

theorem merge_transforms (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k)
    (x : Fin m → Bits (k + 1) → ℝ)
    (hl : ∀ i t, l.spectrum i t = signedWalsh l.mask (fun j => x i (bitsCons 0 j)) t)
    (hr : ∀ i t, r.spectrum i t = signedWalsh r.mask (fun j => x i (bitsCons 1 j)) t)
    (i : Fin m) (t : Bits (k + 1)) :
    (merge temperature w l r).spectrum i t = signedWalsh (merge temperature w l r).mask (x i) t := by
  rw [← bitsCons_head_tail t]
  rcases bit_eq_zero_or_one (t 0) with h | h
  · simp only [h, merge_spectrum_zero, signedWalsh_cons, merge_mask_zero, merge_mask_one,
      bitSign_zero, one_mul, hl, hr, signedWalsh_translate]
  · simp only [h, merge_spectrum_one, signedWalsh_cons, merge_mask_zero, merge_mask_one,
      bitSign_one, neg_one_mul, hl, hr, signedWalsh_translate, sub_eq_add_neg]

theorem prefixRun_pairs (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    (prefixRun temperature w l r).pairsScored = 4 * m * (2 ^ k - 1) := by
  rw [prefixRun, Prefix.pairsScored_eq, prefixCells_length]

theorem prefixRun_ops (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    Prefix.treeBuildOps (prefixCells temperature w l r) + (prefixRun temperature w l r).realOps =
      18 * m * (2 ^ k - 1) + k := by
  rw [prefixRun, Prefix.treeBuildOps_eq, Prefix.realOps_eq, prefixCells_length]
  ring

end Selected

end WalshSigns
