module

public import DecisionCertificates.StrictCutoff.MassNearest

/-! A rational replay for the row [0,-256]. The helper is used only on
nonnegative operands in range. Its global nearest-rounding property is
not needed for the fixture. The local obligations are checked directly. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mass.Fixture

/-- Round a nonnegative dyadic or rational to a 53-bit significand.
Choose the even significand when the remainder is exactly half a unit. -/
def rn (x : Rat) : Rat :=
  let n := x.num.natAbs
  let d := x.den
  let e₀ := 52 + d.log2 - n.log2
  let e := min 1074 (if n * 2^e₀ < d * 2^52 then e₀ + 1 else e₀)
  let k := n * 2^e / d
  let s := n * 2^e % d
  let j := if 2*s < d ∨ (2*s = d ∧ k%2 = 0) then k else k+1
  (j : Rat) / 2^e

theorem halfway :
    rn (1 + 1/2^53) = 1 ∧ rn (1 + 3/2^53) = 1 + 1/2^51 := by decide +kernel

theorem span :
    Guarded rn 0 (-256) (-256) ∧ argument rn 0 (-256) = 1/2 ∧ 256 < rn 257 := by
  refine ⟨?_, ?_, ?_⟩
  · refine ⟨?_, ?_, ?_, ?_, ⟨?_, ?_⟩, ?_⟩ <;> decide +kernel
  · decide +kernel
  · decide +kernel

theorem local_steps : KernelSteps rn (1/2) := by
  constructor
  · simp only [HornerSteps, horner, Rounded]
    iterate 8 refine ⟨?_, ?_⟩
    all_goals decide +kernel
  · simp only [horner, Rounded]
    decide +kernel
  · simp only [SquareSteps, squares, horner, Rounded]
    decide +kernel

theorem replay :
    horner rn (1/2) 0 16 = 1856295125090727 / 2^50 ∧
    rn (1 / horner rn (1/2) 0 16) = 2731571253070597 / 2^52 ∧
    mass rn 0 0 = 1 ∧ mass rn 0 (-256) = 1791475246126001 / 2^420 := by
  simp only [mass, argument, horner, squares]
  decide +kernel

end DecisionCertificates.StrictCutoff.Mass.Fixture
