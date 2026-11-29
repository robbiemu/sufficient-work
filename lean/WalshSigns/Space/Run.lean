module

public import WalshSigns.Space
public import WalshSigns.Run

/-! Specialize the structural space bound to the actual inputs, normalized
prepared tree, and materialized outputs of the shared-signs run. -/

@[expose] public section

namespace WalshSigns.Space

noncomputable def preparedInput {m k : ℕ} (temperature : ℝ) (tables : Vector (CubeTable ℝ k) m) :
    Prepared m k :=
  let norms := inputNorms tables
  Prepared.ofBank temperature k (normalizedInput tables (inverseNorms norms))

/-- The selected result tracked in the space proof is the numbered bank's actual
root mask, spectra, row means and selector-work counter. -/
theorem postorder_runWalsh {m : ℕ} (k : ℕ) (x : Fin m → Bits k → ℝ) :
    let temperature := crestTemperature m (2 ^ k)
    (postorder temperature (Vector.ofFn (fun _ : Fin m => 1))
      (preparedInput temperature (inputTables k x))).result = (runWalsh k x).selected := by
  dsimp only
  rw [postorder_result]
  rfl

/-- The input and output tables named here are the buffers of `runWalsh`; the
row norms consumed by its prepared tree come from those very input tables. -/
noncomputable def runWalshSlots {m : ℕ} (k : ℕ) (x : Fin m → Bits k → ℝ) : ℕ :=
  let temperature := crestTemperature m (2 ^ k)
  let tables := inputTables k x
  workingSlots temperature tables (Vector.ofFn (fun _ : Fin m => 1))
    (preparedInput temperature tables) (runWalsh k x).transformed

theorem runWalshSlots_le {m : ℕ} (hm : 0 < m) (k : ℕ) (x : Fin m → Bits k → ℝ) :
    runWalshSlots k x ≤ 452 * m * 2 ^ k :=
  workingSlots_le hm _ _ _ _ _

/-- For the row (1, 3), the two child results and the merge arena set the
postorder peak to 172 slots. The resident buffers occupy another 69 slots. -/
theorem twoCoordinate_slots :
    runWalshSlots (m := 1) 1 (fun _ t => if t 0 = 0 then 1 else 3) = 241 := by
  decide +kernel

end WalshSigns.Space
