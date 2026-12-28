module

public import CalibrationInformation.Normal.Readers.Upper
public import CalibrationInformation.Normal.Readers.Converse

/-! The three service models have a common minimum for fixed-length and
bounded prefix-free packets, even with zero-error randomization. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

namespace Service

open Filter

variable {s : Service} {k : ℕ}

theorem fixed_mono (h : s.Fixed k) {l : ℕ} (hkl : k ≤ l) : s.Fixed l := by
  obtain ⟨put,read,ok⟩ := h
  let e : Fin (2^k) ↪ Fin (2^l) := Fin.castLEEmb (Nat.pow_le_pow_right (by decide) hkl)
  refine ⟨e ∘ put,read ∘ Function.invFun e,fun x ↦ ?_⟩
  simpa only [Function.comp_apply, Function.leftInverse_invFun e.injective (put x)] using ok x

/-- Pointwise correctness on each individual query suffices.
the tape reduction uses no infinite intersections. -/
structure ExactWidth (s : Service) (width : ℕ) : Prop where
  fixed : ∀ k, s.Fixed k ↔ width ≤ k
  prefixFree : ∀ k, s.Prefix k ↔ width ≤ k
  zeroError : ∀ {Ω : Type} (good : Filter Ω) [good.NeBot], ∀ k, s.ZeroError k good ↔ width ≤ k

theorem exact_width (s : Service) (sep : Separated) (many : ∀ t, Many t) (b : Books) :
    s.ExactWidth s.bits := by
  have upper {k : ℕ} (h : s.bits ≤ k) : s.Fixed k := fixed_mono (fixed_upper s b) h
  have lower {k : ℕ} (h : s.Prefix k) : s.bits ≤ k :=
    zeroError_lower (prefix_zeroError h (⊤ : Filter Unit)) sep many
  exact ⟨fun _ ↦ ⟨fun h ↦ lower (fixed_prefix h),upper⟩,
    fun _ ↦ ⟨lower,fun h ↦ fixed_prefix (upper h)⟩,
    fun good _ _ ↦ ⟨fun h ↦ zeroError_lower h sep many,
      fun h ↦ prefix_zeroError (fixed_prefix (upper h)) good⟩⟩

end Service

end CalibrationInformation.Normal
