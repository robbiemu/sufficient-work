module

public import WalshSigns.Prepared
public import WalshSigns.Selection.Merge
import Mathlib.Tactic.Ring

/-! The dyadic traversal, with one shared output mask and cached outside row factors. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns

variable {m : ℕ}

/-- Use postorder on the dyadic blocks. While processing the left child, the right
child contributes its singleton product. While processing the right child, the left
child contributes its finished mean. -/
def selectPrepared {K : Type*} [Field K] [LinearOrder K] [ScalarOracle K] (temperature : K) :
    {k : ℕ} → Vector K m → PreparedData K m k → SelectedData K m k
  | _, _, .leaf entries initial => ⟨.leaf 0, entries.map CubeTable.leaf, initial, 0⟩
  | _, w, .branch a b _ =>
    let left := selectPrepared temperature (w.zipWith (· * ·) b.initial) a
    let right := selectPrepared temperature (w.zipWith (· * ·) left.means) b
    let merged := Selected.merge temperature w left right
    { merged with work := merged.work + 2 * m }

/-- The outside weight agrees with removing the two child factors from the paper's
active product. The traversal caches the outside product itself. -/
theorem outside_weight_eq (α g l r : ℝ) (hl : 0 < l) (hr : 0 < r) :
    α * (g * l * r) / (l * r) = α * g := by
  field_simp [hl.ne', hr.ne']

structure SelectionSpec {k : ℕ} (temperature : ℝ) (w : Vector ℝ m)
    (x : Fin m → Bits k → ℝ) (out : Selected m k) : Prop where
  transform : ∀ i t, out.spectrum i t = signedWalsh out.mask (x i) t
  mean_eq : ∀ i, out.mean i = avg (out.moments temperature i)
  potential_le : (∑ i : Fin m, w[i] * out.mean i) ≤
    ∑ i : Fin m, w[i] * ∏ j, Real.cosh (temperature * x i j)

theorem selectPrepared_spec (temperature : ℝ) (k : ℕ) (w : Vector ℝ m) (x : Fin m → Bits k → ℝ) :
    SelectionSpec temperature w x (selectPrepared temperature w (Prepared.ofBank temperature k x)) := by
  induction k generalizing w with
  | zero =>
    constructor
    · intro i t
      simp [selectPrepared, Prepared.ofBank, Selected.spectrum, Selected.mask, signedWalsh_zeroWidth]
    · intro i
      simp [selectPrepared, Prepared.ofBank, Selected.mean, Selected.moments, Selected.spectrum,
        avgBitsZero]
    · simp only [selectPrepared, Prepared.ofBank, Selected.mean, bitsProdZero]
      simp
  | succ k ih =>
    let xLeft (i : Fin m) (t : Bits k) := x i (bitsCons 0 t)
    let xRight (i : Fin m) (t : Bits k) := x i (bitsCons 1 t)
    let a := Prepared.ofBank temperature k xLeft
    let b := Prepared.ofBank temperature k xRight
    let leftWeight := w.zipWith (· * ·) b.initial
    let l := selectPrepared temperature leftWeight a
    let rightWeight := w.zipWith (· * ·) l.means
    let r := selectPrepared temperature rightWeight b
    let out := Selected.merge temperature w l r
    have hl : SelectionSpec temperature leftWeight xLeft l := ih leftWeight xLeft
    have hr : SelectionSpec temperature rightWeight xRight r := ih rightWeight xRight
    change SelectionSpec temperature w x { out with work := out.work + 2 * m }
    constructor
    · exact Selected.merge_transforms temperature w l r x hl.transform hr.transform
    · exact Selected.merge_mean temperature w l r
    · change (∑ i : Fin m, w[i] * out.mean i) ≤ _
      have hLeft (i : Fin m) : leftWeight[i] = w[i] * (∏ j, Real.cosh (temperature * xRight i j)) := by
        simp [leftWeight, b, Prepared.initial_ofBank]
      have hRight (i : Fin m) : rightWeight[i] = w[i] * l.mean i := by
        simp [rightWeight, Selected.mean]
      calc
        (∑ i : Fin m, w[i] * out.mean i) ≤ ∑ i : Fin m, w[i] * (l.mean i * r.mean i) :=
          Selected.merge_potential_le temperature w l r hl.mean_eq hr.mean_eq
        _ = ∑ i : Fin m, rightWeight[i] * r.mean i := by simp [hRight, mul_assoc]
        _ ≤ ∑ i : Fin m, rightWeight[i] * (∏ j, Real.cosh (temperature * xRight i j)) := hr.potential_le
        _ = ∑ i : Fin m, leftWeight[i] * l.mean i := by
          apply Finset.sum_congr rfl
          intro i _
          rw [hLeft, hRight]
          ring
        _ ≤ ∑ i : Fin m, leftWeight[i] * (∏ j, Real.cosh (temperature * xLeft i j)) := hl.potential_le
        _ = ∑ i : Fin m, w[i] * (∏ j, Real.cosh (temperature * x i j)) := by
          apply Finset.sum_congr rfl
          intro i _
          rw [hLeft, bitsProdSucc]
          change w[i] * _ * (∏ j, Real.cosh (temperature * xLeft i j)) =
            w[i] * ((∏ j, Real.cosh (temperature * xLeft i j)) *
              ∏ j, Real.cosh (temperature * xRight i j))
          ring

def select {K : Type*} [Field K] [LinearOrder K] [ScalarOracle K] (temperature : K) (k : ℕ)
    (α : Fin m → K) (x : Fin m → Bits k → K) : SelectedData K m k :=
  selectPrepared temperature (Vector.ofFn α) (Prepared.ofBank temperature k x)

theorem select_spec (temperature : ℝ) (k : ℕ) (α : Fin m → ℝ) (x : Fin m → Bits k → ℝ) :
    SelectionSpec temperature (Vector.ofFn α) x (select temperature k α x) :=
  selectPrepared_spec temperature k (Vector.ofFn α) x

theorem select_moment_le (temperature : ℝ) (k : ℕ) (α : Fin m → ℝ) (x : Fin m → Bits k → ℝ) :
    (∑ i : Fin m, α i * avg (fun t => Real.cosh (temperature *
      signedWalsh (select temperature k α x).mask (x i) t))) ≤
      ∑ i : Fin m, α i * ∏ j, Real.cosh (temperature * x i j) := by
  let out := select temperature k α x
  have hs : SelectionSpec temperature (Vector.ofFn α) x out := select_spec temperature k α x
  have hMean (i : Fin m) : out.mean i = avg (fun t => Real.cosh (temperature *
      signedWalsh out.mask (x i) t)) := by
    rw [hs.mean_eq]
    exact congrArg avg (funext fun t => congrArg (fun z => Real.cosh (temperature * z)) (hs.transform i t))
  simpa [hMean] using hs.potential_le

end WalshSigns
