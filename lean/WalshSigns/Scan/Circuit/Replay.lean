module

public import WalshSigns.Scan.Circuit.Run

/-! Exact integer fixtures for the same scalar-generic passes used over the reals. -/

@[expose] public section

namespace WalshSigns.Scan.Circuit.Replay

/-- Compute `x₀+x₁` and then subtract `2x₀` from that signal. The first
gate uses the first input twice and the second gate has a zero edge. -/
def two : ProgramData ℤ 2 :=
  ⟨4, .gate (.gate .inputs [⟨0, 2⟩, ⟨0, -1⟩, ⟨1, 1⟩])
    [⟨2, 1⟩, ⟨0, -2⟩, ⟨1, 0⟩], #v[2, 3]⟩

def weights (i : Fin 2) : ℤ := if i = 0 then 3969 else 1216

/-- The paper's nonsymmetric two-column example distinguishes the two
orientations. Both passes pay for all six incidences. -/
theorem two_columns :
    (forwardRun two weights).out = #v[5185, -2753] ∧
    (transposeRun two weights).out = #v[2753, 5185] ∧
    size two = 19 ∧ setupWork two = 112 ∧
    forwardWork two weights = 128 ∧ transposeWork two weights = 162 := by
  decide +kernel

/-- Two outputs select the same input directly. The remaining output
selects a gate with no edges, and its weight disappears. -/
def repeated : ProgramData ℤ 3 := ⟨4, .gate .inputs [], #v[1, 1, 3]⟩

theorem repeated_direct :
    (forwardRun repeated (fun _ => 7)).out = #v[7, 7, 0] ∧
    (transposeRun repeated (fun i => (i.val : ℤ) + 1)).out = #v[0, 3, 0] := by
  decide +kernel

end WalshSigns.Scan.Circuit.Replay
