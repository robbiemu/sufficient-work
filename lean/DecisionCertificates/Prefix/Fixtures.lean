module

public import DecisionCertificates.Prefix.Proof

/-! Small rational checks for the strict C2 screen and exact restart.
The dense paths can be replayed with ref_path in exact_tc_c2_schur.py
and sample_path in exact_tc_c2_independent.py, with damping 1 except
for `damped`, which uses 1/25. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Fixtures

/-- All six finite boundaries and both outer half-steps in replay_tc_c2.py. -/
theorem half_steps :
    ([-7 / 2, -5 / 2, -3 / 2, -1 / 2, 1 / 2, 3 / 2, 5 / 2, 7 / 2] : List Rat).map code =
      [-3, -2, -2, 0, 0, 2, 2, 3] := by decide +kernel

theorem saturated_margins :
    (Band.mk (-8) 5).StrictMargin ∧ (Band.mk 8 5).StrictMargin ∧
    ¬ (Band.mk (-8) (11 / 2)).StrictMargin ∧ ¬ (Band.mk 8 (11 / 2)).StrictMargin := by
  decide +kernel

/-- First row of the diagonal self-test in replay_tc_c2.py. Only the
initial tie is taken directly, even with zero uncertainty throughout. -/
theorem diagonal_ties :
    let full : Next := fun p => ([1 / 2, 3 / 2, -3 / 2] : List Rat)[p.length]?.getD 0
    let p := screen (1 / 2) (fun q => ⟨full q, 0⟩) 3
    p = [0] ∧ fallback full 3 1 p = [0, 2, -2] := by decide +kernel

/-- The C2a signed pair with ridge 1, weights (1/4, 1/2, 3), Gram
diagonal (1, 1, 4) and only off-diagonal pair G₁₂ = G₂₁ = s ∈ {-1, 1}.
Use columns (1, 0), (s, 0), (0, 2) for replay. The second scalar
depends on the frozen first code q. -/
def signed (s : Rat) : Next
  | [] => 1 / 4
  | [q] => 1 / 2 - s * ((q : Rat) - 1 / 4) / 2
  | _ => 3

theorem ambiguous_second :
    let p := screen (1 / 4) (fun _ => ⟨1 / 2, 1 / 8⟩) 3
    p = [0] ∧ fallback (signed (-1)) 3 1 p = [0, 0, 3] ∧
      fallback (signed 1) 3 1 p = [0, 1, 3] := by decide +kernel

/-- A tighter second band for s = 1, then a third band touching 5/2. -/
def bands : Sketch
  | [_] => ⟨19 / 32, 1 / 32⟩
  | _ => ⟨3, 1 / 2⟩

theorem signed_enclosure : EnclosesFullGram (signed 1) bands 3 := by
  intro k hk hd _ _
  have : k = 1 ∨ k = 2 := by omega
  rcases this with rfl | rfl <;> dsimp only [Band.Contains] <;> decide +kernel

/-- Restart at one even though this row certifies two codes. -/
theorem shared_cut :
    let p := screen (1 / 4) bands 3
    p = [0, 1] ∧ dense (signed 1) 3 = [0, 1, 3] ∧
      fallback (signed 1) 3 1 p = dense (signed 1) 3 := by
  refine ⟨by decide +kernel, by decide +kernel, ?_⟩
  have hp := screen_certified (first := 1 / 4) rfl signed_enclosure
  exact hp.fallback_eq_dense (by decide +kernel)

/-- Same columns and weights as signed, with C2 damping 6/(50·3) = 1/25.
Only the first two coordinates have a summary. The last report abstains
without containing the true third value. -/
def damped : Next
  | [] => 1 / 4
  | [q] => 1 / 2 - ((q : Rat) - 1 / 4) * 25 / 26
  | _ => 3

def capped : Sketch
  | [_] => ⟨3 / 4, 1 / 52⟩
  | _ => ⟨1 / 2, 0⟩

theorem capped_enclosure : EnclosesFullGram damped capped 3 := by
  intro k hk hd _
  have : k = 1 ∨ k = 2 := by omega
  rcases this with rfl | rfl <;> dsimp only [Band.Contains] <;> decide +kernel

theorem restart_at_cap :
    let p := screen (1 / 4) capped 3
    p = [0, 1] ∧ ¬ (capped p).Contains (damped p) ∧
      fallback damped 3 2 p = [0, 1, 3] := by
  dsimp only [Band.Contains]
  decide +kernel

end DecisionCertificates.Prefix.Fixtures
