module

public import WalshSigns.MomentBounds
public import WalshSigns.Selection

/-! Input normalization, the constructive run, and restoration of the output bank. -/

@[expose] public section

namespace WalshSigns

structure WalshRunData (K : Type*) (m k : ℕ) where
  selected : SelectedData K m k
  transformed : Vector (CubeTable K k) m
  /-- Real-operation allowance, including input normalization and output restoration. -/
  work : ℕ

abbrev WalshRun := WalshRunData ℝ

variable {m : ℕ}

def WalshRun.mask {k : ℕ} (run : WalshRun m k) : Bits k → ZMod 2 := run.selected.mask

def WalshRun.output {k : ℕ} (run : WalshRun m k) (i : Fin m) : Bits k → ℝ :=
  run.transformed[i].get

namespace WalshRunData
export WalshRun (mask output)
end WalshRunData

def inputTables {K : Type*} (k : ℕ) (x : Fin m → Bits k → K) : Vector (CubeTable K k) m :=
  Vector.ofFn (fun i => CubeTable.ofFn k (x i))

def inputNorms {K : Type*} [Field K] [ScalarOracle K] {k : ℕ}
    (tables : Vector (CubeTable K k) m) : Vector K m :=
  tables.map (fun data => ScalarOracle.sqrt (data.fold (fun v => v * v) (· + ·)))

theorem inputNorms_eq (k : ℕ) (x : Fin m → Bits k → ℝ) (i : Fin m) :
    (inputNorms (inputTables k x))[i.val] = Real.sqrt (energy (x i)) := by
  simp [inputNorms, inputTables, CubeTable.fold_sum, energy, pow_two]

/-- Cache the reciprocal once per nonzero row. The zero row skips the division. -/
def inverseNorms {K : Type*} [Field K] [DecidableEq K] (norms : Vector K m) : Vector K m :=
  norms.map (fun n => if n = 0 then 0 else 1 / n)

def normalizedInput {K : Type*} [Mul K] {k : ℕ} (tables : Vector (CubeTable K k) m)
    (inverses : Vector K m) (i : Fin m) (j : Bits k) : K := tables[i].get j * inverses[i]

theorem normalizedInput_eq (k : ℕ) (x : Fin m → Bits k → ℝ) (i : Fin m) (j : Bits k) :
    normalizedInput (inputTables k x) (inverseNorms (inputNorms (inputTables k x))) i j =
      normalizedRow (x i) j := by
  change (inputTables k x)[i.val].get j *
    (inverseNorms (inputNorms (inputTables k x)))[i.val] = _
  rw [inverseNorms, Vector.getElem_map, inputNorms_eq]
  have hx : (inputTables k x)[i.val].get j = x i j := by simp [inputTables]
  rw [hx]
  by_cases h : Real.sqrt (energy (x i)) = 0 <;>
    simp [normalizedRow, h, div_eq_mul_inv]

/-- In addition to the merges, pay for the norms, reciprocal checks and divisions,
input multiplications, singleton products, and the output factors and products.
The width uses one square root. -/
def inputOutputWork (m k : ℕ) : ℕ :=
  2 * m * 2 ^ k + 2 * m + m * 2 ^ k + (2 * m * 2 ^ k + m * (2 ^ k - 1)) + m * (2 ^ k + 1) + 1

def runWalshWith {K : Type*} [Field K] [LinearOrder K] [ScalarOracle K] (temperature : K)
    (k : ℕ) (α : Fin m → K) (x : Fin m → Bits k → K) : WalshRunData K m k :=
  let tables := inputTables k x
  let norms := inputNorms tables
  let inverses := inverseNorms norms
  let selected := select temperature k α (normalizedInput tables inverses)
  let widthNorm := ScalarOracle.sqrt ((2 ^ k : ℕ) : K)
  let restored := selected.spectra.zipWith (fun data norm =>
    let scale := norm / widthNorm
    data.map (fun z => scale * z)) norms
  ⟨selected, restored, selected.work + inputOutputWork m k⟩

/-- The uniform-weight run used in the shared-Walsh-signs theorem. The temperature
charges one logarithm, one square root, and three real multiplications. -/
noncomputable def runWalsh (k : ℕ) (x : Fin m → Bits k → ℝ) : WalshRun m k :=
  let out := runWalshWith (crestTemperature m (2 ^ k)) k (fun _ => 1) x
  { out with work := out.work + 5 }

theorem runWalshWith_selected (temperature : ℝ) (k : ℕ) (α : Fin m → ℝ) (x : Fin m → Bits k → ℝ) :
    (runWalshWith temperature k α x).selected = select temperature k α (fun i => normalizedRow (x i)) := by
  change select temperature k α (normalizedInput (inputTables k x)
    (inverseNorms (inputNorms (inputTables k x)))) = _
  apply congrArg (select temperature k α)
  funext i j
  exact normalizedInput_eq k x i j

theorem runWalshWith_spectra (temperature : ℝ) (k : ℕ) (α : Fin m → ℝ) (x : Fin m → Bits k → ℝ)
    (i : Fin m) (t : Bits k) : (runWalshWith temperature k α x).selected.spectrum i t =
      signedWalsh (runWalshWith temperature k α x).mask (normalizedRow (x i)) t := by
  rw [WalshRun.mask, runWalshWith_selected]
  exact (select_spec temperature k α (fun j => normalizedRow (x j))).transform i t

/-- The output array of the run is the orthogonally normalized, signed transform. -/
theorem runWalshWith_output (temperature : ℝ) (k : ℕ) (α : Fin m → ℝ) (x : Fin m → Bits k → ℝ)
    (i : Fin m) (t : Bits k) : (runWalshWith temperature k α x).output i t =
      normalizedWalsh (runWalshWith temperature k α x).mask (x i) t := by
  let run := runWalshWith temperature k α x
  have h : run.output i t = (Real.sqrt (energy (x i)) / Real.sqrt ((2 ^ k : ℕ) : ℝ)) *
      run.selected.spectrum i t := by
    simp [run, WalshRun.output, runWalshWith, Selected.spectrum, inputNorms_eq]
  rw [h, runWalshWith_spectra]
  simpa only [cardBits] using (normalizedWalsh_eq_scaled_root run.mask (x i) t).symm

end WalshSigns
