module

public import WalshSigns.Scan.Access.Correct
public import WalshSigns.Scan.Circuit.Encode
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/-! # A circuit instead of the matrix entries

Load the description once, then encode the matrix axis by the reverse
pass. The size of the supplied circuit replaces the scan term. The cost
of obtaining the description will be added separately, once.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open Outer (Table)
open CappedEnergy (IsSign)
open Circuit (Program Computes size)

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

def fromCircuit (b : Bool) (c : Program d) : Access m d :=
  let loaded := Circuit.prepare c
  ⟨d, le_trans (by omega) (Setup.fits hm hd), loaded.work,
    Evaluate.packMatrix (Setup.cap hm hd) (Circuit.encoder b loaded.out)⟩

include hm hd

private theorem circuit_area (c : Program d) :
    Evaluate.span d d (2*m) (128 * size c) ≤ 512 * (size c + m*d) := by
  have hw := Padding.width_le hd
  have hm' := Nat.le_mul_of_pos_right m hd
  have hd' := Nat.le_mul_of_pos_left d hm
  have := Nat.mul_pos hm hd
  refine le_trans (b := Packing.area d (2*m) (2*d) (2*d) (128 * size c)) ?_ ?_
  · unfold Evaluate.span Packing.area
    gcongr
  · unfold Packing.area
    ring_nf at *
    omega

theorem circuit_valid {A : Table d} {b : Bool} {c : Program d}
    (hA : ∀ k j, IsSign (A k j)) (hc : Computes c (supplied A b)) :
    Access.Valid hm hd (fromCircuit hm hd b c) A (size c + m*d) := by
  have hf : d ≤ 2 ^ Setup.inputBits m d := le_trans (by omega) (Setup.fits hm hd)
  refine ⟨Nat.le_add_left .., le_rfl, ?_, _, circuit_area hm hd c, ?_⟩
  · exact (Circuit.setupWork_le c).trans (by omega)
  · simp only [fromCircuit, Circuit.prepare_eq, Access.engine]
    exact Evaluate.matrix_spec hm hd hA b _ (Evaluate.primes hf)
      (Circuit.encoder_spec hd hA hc)

end WalshSigns.Scan
