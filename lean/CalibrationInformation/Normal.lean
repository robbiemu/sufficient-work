module

public import CalibrationInformation.Normal.Readers
public import CalibrationInformation.Normal.Lower
public import CalibrationInformation.Normal.Upper
import Mathlib.Tactic.Positivity

/-! Theorem 4 of the calibration manuscript. All sources use the same physical
weights and public A8 fields. The upper and lower counts are derived here
from those inputs, with no capacity or separation premises. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

abbrev PhysicalInput := {y : Bool → RationalBatch // ∀ t, RationalConsistent t (y t)}

def asPhysical (x : Input) : PhysicalInput :=
  ⟨fun t ↦ represented (x.val t), (represents_iff _).mpr ⟨x, fun _ ↦ rfl⟩⟩

theorem physical_bijection : Function.Bijective asPhysical := by
  constructor
  · intro x y h
    apply Subtype.ext
    funext t c i
    have e : scalar (x.val t c i) = scalar (y.val t c i) :=
      congrArg (fun z : PhysicalInput ↦ z.val t c i) h
    have e' := (div_left_inj₀ (by positivity : (2:ℚ)^22 ≠ 0)).mp e
    exact_mod_cast e'
  · intro y
    obtain ⟨x,h⟩ := (represents_iff _).mp y.property
    exact ⟨x, Subtype.ext (funext h)⟩

theorem record_real (x : Input) (s : Finset Tile) :
    ((record x).first s : ℝ) = realFrobeniusLoss ((asPhysical x).val false) s ∧
    ((record x).second s : ℝ) = realFrobeniusLoss ((asPhysical x).val true) s := by
  simp only [Table.first,Table.second,record_losses,ofLex_toLex,real_frobenius,asPhysical,and_self]

/-- All three minima hold for fixed length, bounded prefix-free packets,
and pointwise zero-error protocols with a sure cap. -/
theorem fixed_bank :
    Service.losses.ExactWidth 15928 ∧ Service.priced.ExactWidth 15928 ∧
    Service.value.ExactWidth 15559 := by
  obtain ⟨b⟩ := books
  exact ⟨Service.losses.exact_width separated many b,
    Service.priced.exact_width separated many b,Service.value.exact_width separated many b⟩

end CalibrationInformation.Normal
