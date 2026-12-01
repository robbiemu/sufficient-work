module

public import WalshSigns.CubeTable
public import Mathlib.Analysis.Complex.Trigonometric

/-! Input blocks and their cached singleton products, in the tree of dyadic merges. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns

/-- Each leaf stores one coordinate from every row. Each block stores the row products it
contributes before any of its own merges. -/
inductive PreparedData (K : Type*) (m : ℕ) : ℕ → Type _ where
  | leaf (entries initial : Vector K m) : PreparedData K m 0
  | branch {k : ℕ} (left right : PreparedData K m k) (initial : Vector K m) : PreparedData K m (k + 1)

abbrev Prepared := PreparedData ℝ

/-- The scalar primitives beyond field arithmetic used by a fixed-temperature run. -/
class ScalarOracle (K : Type*) where
  cosh : K → K
  sqrt : K → K

noncomputable instance : ScalarOracle ℝ := ⟨Real.cosh, Real.sqrt⟩

@[simp] theorem oracle_cosh_real (a : ℝ) : ScalarOracle.cosh a = Real.cosh a := rfl
@[simp] theorem oracle_sqrt_real (a : ℝ) : ScalarOracle.sqrt a = Real.sqrt a := rfl

namespace PreparedData

def initial {K : Type*} {m : ℕ} : {k : ℕ} → PreparedData K m k → Vector K m
  | _, .leaf _ v => v
  | _, .branch _ _ v => v

end PreparedData

namespace Prepared

variable {m : ℕ}

abbrev initial {k : ℕ} (p : Prepared m k) : Vector ℝ m := PreparedData.initial p

def ofBank {K : Type*} [Field K] [ScalarOracle K] (temperature : K) :
    (k : ℕ) → (Fin m → Bits k → K) → PreparedData K m k
  | 0, x =>
    let entries := Vector.ofFn (fun i => x i 0)
    .leaf entries (entries.map (fun a => ScalarOracle.cosh (temperature * a)))
  | k + 1, x =>
    let left := ofBank temperature k (fun i j => x i (bitsCons 0 j))
    let right := ofBank temperature k (fun i j => x i (bitsCons 1 j))
    .branch left right (left.initial.zipWith (· * ·) right.initial)

theorem initial_ofBank (temperature : ℝ) (k : ℕ) (x : Fin m → Bits k → ℝ) (i : Fin m) :
    (ofBank temperature k x).initial[i.val] = ∏ j, Real.cosh (temperature * x i j) := by
  induction k with
  | zero =>
    rw [bitsProdZero]
    simp [ofBank, PreparedData.initial]
  | succ k ih =>
    let left := ofBank temperature k (fun i j => x i (bitsCons 0 j))
    let right := ofBank temperature k (fun i j => x i (bitsCons 1 j))
    change (left.initial.zipWith (· * ·) right.initial)[i.val] = _
    rw [Vector.getElem_zipWith, bitsProdSucc]
    dsimp only [left, right]
    rw [ih, ih]

end Prepared

end WalshSigns
