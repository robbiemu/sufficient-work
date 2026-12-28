module

public import CalibrationInformation.Payload.Native.Packet
public import CalibrationInformation.ExactReader
public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Rat.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The universal payload theorem on the actual BF16 matrices. The rational
losses cast to the real Frobenius losses. An arbitrary common deterministic
rule, including any fixed tie order, observes the same objective function. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Payload.Native

open Finset

open Necessary

variable {m k : ℕ}

def realResidual (w x : Row k) (b : Bool) : ℝ :=
  (∑ i, (values w i : ℝ) * (values x i : ℝ)) -
    ∑ i, (atCode (encode (if b then 7 else 8) 7 (values w)) i : ℝ) *
      (atCode (encode 127 127 (values x)) i : ℝ)

def frobenius (z : Source m k) (t : Bool) (s : Mask m) : ℝ :=
  ∑ i, ∑ j, (realResidual (z.weight i) (z.input t j) (decide (owner (i,j) ∈ s)))^2

theorem physical_loss (z : Source m k) (t : Bool) (s : Mask m) :
    (squaredLoss owner (errors z t) s : ℝ) = frobenius z t s := by
  simp only [squaredLoss,Fintype.sum_prod_type,errors,residual,frobenius,realResidual,
    Rat.cast_sum,pow_two,Rat.cast_sub,Rat.cast_mul]

theorem tie_agreement {α : Type*} (choose : (Mask m → LossPair) → α) (z : Source m k) :
    choose (read (setup z)) = choose (direct z) := congrArg choose (read_setup z)

def optimize (p : Message m k) (order : List (Mask m)) (budget : ℚ) :
    Option (Mask m × ℚ) :=
  let feasible := order.filter fun t ↦ decide ((ofLex (read p t)).1 ≤ budget)
  let first (s) := (ofLex (read p s)).2
  (feasible.argmin first).map fun w ↦ (w,first w)

def directTable (z : Source m k) : Table (Tile m) :=
  Table.calibrated owner (errors z false) (errors z true)

theorem directTable_losses (z : Source m k) : (directTable z).losses = direct z :=
  funext (Table.calibrated_losses _ _ _)

theorem optimize_serves (z : Source m k) (order : List (Mask m)) (all : ∀ s, s ∈ order) :
    Serves (directTable z) (optimize (setup z) order) := by
  have h : optimize (setup z) order = scan (directTable z) order := by
    funext budget
    simp only [optimize, read_setup, ← directTable_losses]
    rfl
  rw [h]
  exact scan_serves _ _ all

/-- The same finite public packet type works on every input and every mask. -/
theorem sufficiency (m k : ℕ) :
    Fintype.card (Message m k) = 2^bits m k ∧
    ∀ z : Source m k, (∀ s, let v := ofLex (read (setup z) s)
      (v.1 : ℝ) = frobenius z true s ∧ (v.2 : ℝ) = frobenius z false s) ∧
      ∀ order : List (Mask m), (∀ s, s ∈ order) →
        Serves (directTable z) (optimize (setup z) order) := by
  refine ⟨size m k,fun z ↦ ⟨?_,optimize_serves z⟩⟩
  intro s
  rw [read_setup]
  exact ⟨physical_loss z true s,physical_loss z false s⟩

end CalibrationInformation.Payload.Native
