module

public import WalshSigns.Scan.Access

/-! # Composing the walk with its independent check

First use the packed direction to obtain the strict margin. The degree-one
query then succeeds. Its soundness theorem applies to any proposed mask and
restores the original norms, including zero norms.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Access

open CappedEnergy (IsSign)
open Outer (Bank Table)
open Parameters (params L)
open Setup (cap degree)

variable {m d area : ℕ} {r : Access m d} {A : Table d}
  (hm : 0 < m) (hd : 0 < d) (hA : ∀ k j, IsSign (A k j))
  (he : Evaluate.Correct (cap hm hd) A r.engine r.rows area)

def localWork (m d : ℕ) :=
  2 ^ 199 * L m d ^ 39 * (m * d) * (300 + 4 * (32 * (256 * L m d + 1)))

def walkWork (m d area : ℕ) :=
  localWork m d + (params m d).T * Direction.work m d area

def certWork (m d area : ℕ) :=
  m * d * (4096 * (L m d + 1)^2) + Evaluate.work m d 1 area

def work (r : Access m d) (area : ℕ) :=
  r.setup + walkWork m d area + certWork m d area

include he hA

theorem walk (x : Bank m d) :
    let ans := Outer.Meter.run (Parameters.compute m d).value
      (Direction.routine hm hd r.engine) (unitBank x)
    Margin A (unitBank x) ans.out ∧
      ans.Within (walkWork m d area) (Direction.peak m d r.rows) := by
  rw [Parameters.compute_eq hm hd]
  have good := Direction.good hm hd he
  have hu := unitBank_energy x
  have hp := Parameters.valid hm hd
  constructor
  · rw [Outer.Meter.run_out]
    exact Outer.run_spec hm hd hp hA hu good
  · exact (Outer.Meter.run_within hp hm hd hA hu good (Direction.within hm hd he)).mono
      (Nat.add_le_add_right (Parameters.localCost_le hm hd _ _) _) le_rfl

theorem check (x : Bank m d) (s : Fin d → ℝ) :
    let test := Certificate.run r.engine (unitBank x) s
    (Margin A (unitBank x) s → test.out = true) ∧
    (test.out = true → Meets A x s) ∧
      test.Within (certWork m d area) (Direction.peak m d r.rows) := by
  have hu := unitBank_energy x
  obtain ⟨hr, hw, hb⟩ := Certificate.ready hm hd hu
  have h := he _ _ _ hr hw hb (Certificate.request s)
  have hz : (Certificate.call r.engine (unitBank x) s).out =
      Certificate.answer (cap hm hd) A (unitBank x) s := h.1
  have hk : 1 ≤ 2 * (cap hm hd).N := by have := (cap hm hd).degree; omega
  refine ⟨Certificate.run_of_margin hm hd hA hz, Certificate.meets_of_run hm hd hA hz, ?_⟩
  exact Certificate.run_within hm hd hu (h.2.mono le_rfl (Evaluate.peak_mono hk))

theorem run (x : Bank m d) :
    let ans := select hm hd r x
    Verified A x ans.out ∧ ans.Within (r.work area) (Direction.peak m d r.rows) := by
  obtain ⟨hmargin, hw⟩ := walk hm hd hA he x
  obtain ⟨success, sound, hc⟩ := check hm hd hA he x (select hm hd r x).out.signs
  have ok := success hmargin
  exact ⟨⟨sound ok, ok⟩, ⟨Nat.add_le_add (Nat.add_le_add_left hw.work _) hc.work,
    max_le hw.peak hc.peak⟩⟩

end WalshSigns.Scan.Access
