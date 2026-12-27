module

import ProbeLimits
import CalibrationInformation
import SharedAxes

/-! Use the results with just the public hypotheses. A proof of an implication
from extra certificates can pass a dependency audit. The assignments here
also require the conclusions themselves at the stated parameters. -/

section Selection

open ProbeLimits

example : Rank.LowerCensus := Rank.lowerCensus
example : Rank.UpperCertificate (13987277527518 / 281474976710656) :=
  Rank.Bound.upperCertificate

example :
    IsLeast {b | Rank.Diagnostic.Attainable b} 14 ∧
    IsLeast {b | FullPanels.Attainable .recall b} 31 ∧
    IsLeast {b | FullPanels.Attainable .exactSet b} 62 ∧
    IsLeast {b | FullPanels.Attainable .direction b} 62 :=
  sharp_probe_limits

example (giveOrder requirePerfect : Bool) :
    IsLeast {b | Coverage.possible giveOrder requirePerfect b} 64 :=
  Coverage.sharp_coverage giveOrder requirePerfect

example (rank : Equiv.Perm Rank.Row) :
    (Rank.kendall rank = 1 → Pilot.approvalProbability rank = 1) ∧
    (Rank.kendall rank < 1/2 →
      Pilot.approvalProbability rank ≤ 1185067062696872321 / 23824113832253676942) ∧
    (1185067062696872321 / 23824113832253676942 : ℚ) < 4975 / 100000 :=
  Pilot.uniform_pilot rank

end Selection

section Calibration

open CalibrationInformation CalibrationInformation.Payload.Native

example (m k : ℕ) :
    Fintype.card (Message m k) = 2 ^ bits m k ∧
    ∀ z : Source m k, (∀ s, let v := ofLex (read (setup z) s)
      (v.1 : ℝ) = frobenius z true s ∧ (v.2 : ℝ) = frobenius z false s) ∧
      ∀ order : List (Mask m), (∀ s, s ∈ order) →
        Serves (directTable z) (optimize (setup z) order) :=
  sufficiency m k

example : bits 4864 896 = 83792 := shape

example (width : ℕ) :
    Necessary.FixedService (Necessary.paperBank (g := 76) (k := 896) (by decide)) width ↔
      76622 ≤ width :=
  Necessary.necessary_width_76622 width

example :
    Normal.Service.losses.ExactWidth 15928 ∧
    Normal.Service.priced.ExactWidth 15928 ∧
    Normal.Service.value.ExactWidth 15559 :=
  Normal.fixed_bank

end Calibration

section Geometry

open SharedAxes Matrix

variable {m k a b : ℕ} (A : Matrix (Fin m) (Fin k) ℝ)
  (B : Matrix (Fin k) (Fin a) ℝ) (D : Matrix (Fin k) (Fin b) ℝ)

example (hB : Contraction (A * B)) (hD : Contraction (A * D)) :
    (∃ π : Policy A B D, π.lossOne = nuclearFloor (A * B) ∧
      π.lossTwo = nuclearFloor (A * D)) ↔ Commute (gram (A * B)) (gram (A * D)) :=
  simultaneous_floors_iff A B D hB hD

example : Fintype.card (Fields.Packet m k a b) = 2 ^ (2 * k * (m + a + b)) :=
  Fields.packet_card m k a b

example :
    IsGreatest {c | Gap.Universal (fun M ↦ nuclearNorm M) c} (Real.sqrt 2 - 1) ∧
    IsGreatest {c | Gap.Universal (fun M ↦ Gap.frobenius M) c} (2 - Real.sqrt 2) :=
  Gap.sharp_constants

example (hB : Contraction (A * B)) (hD : Contraction (A * D)) :
    (∃ π : Policy A B D, π.lossTwo = nuclearFloor (A * D) ∧
      π.lossOne = Endpoint.lower (A * B) (A * D)) ↔ Endpoint.Compatible (A * B) (A * D) :=
  Endpoint.private_basis_iff hB hD

open SharedAxes.Plane in
example (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (hr : jointRank (A * B) (A * D) ≤ 2) (hn : ¬ Commute (gram (A * B)) (gram (A * D))) :
    ∃ (f : Frame (A * B) (A * D)) (s : Spectrum (f.Uᵀ * (A * B)))
      (t : Spectrum (f.Uᵀ * (A * D))), s.b < s.a ∧ t.b < t.a ∧
        Tradeoff A B D (d s.a s.b) (d t.a t.b) (gap s.axes t.axes) :=
  plane_tradeoff hB hD hr hn

end Geometry
