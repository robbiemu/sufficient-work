module

public import CalibrationInformation.Necessary.RealLoss
public import CalibrationInformation.Necessary.Services
public import CalibrationInformation.Necessary.Offset

/-! Theorem 3 of *What must an exact calibration service remember?*.
The two raw batches are the only source-dependent input to the setup encoder.
The same weights and the same complete A8 fields serve every family member. -/

@[expose] public section

namespace CalibrationInformation.Necessary

variable {g k : ℕ}

/-- An explicit public family at shape (64g) × k, with 32 columns per task. -/
noncomputable def paperBank (hk : 6*g+88 ≤ k) : NativeBank g k := Sparse.full offsetRow hk

/-- Necessary information, including a matching code on the constructed family,
a prefix-free lower bound, and a finite collection of separating queries. -/
theorem necessary_information (hg₀ : 1 ≤ g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) :
    ExactFamily (paperBank hk) :=
  family_of_offset offsetRow hg₀ hg hk

/-- The minimum charged fixed width, for a setup encoder taking both raw matrices. -/
theorem necessary_width (hg₀ : 1 ≤ g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (bits : ℕ) :
    FixedService (paperBank hk) bits ↔ 2*(1038+488*g) + Nat.clog 2 g.factorial ≤ bits :=
  (necessary_information hg₀ hg hk).fixed bits

/-- The same sharp width for self-delimiting packets with a sure length cap. -/
theorem necessary_prefix_width (hg₀ : 1 ≤ g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (bits : ℕ) :
    PrefixService (paperBank hk) bits ↔ 2*(1038+488*g) + Nat.clog 2 g.factorial ≤ bits :=
  (necessary_information hg₀ hg hk).prefix_iff bits

/-- The exact 76,622-bit special-family width in the 4,864 × 896 example. -/
theorem necessary_width_76622 (bits : ℕ) :
    FixedService (paperBank (g := 76) (k := 896) (by decide)) bits ↔ 76622 ≤ bits := by
  simpa only [necessaryBits_76] using
    (necessary_information (g := 76) (k := 896) (by decide) (by decide) (by decide)).fixed bits

end CalibrationInformation.Necessary
