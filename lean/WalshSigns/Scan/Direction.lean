module

public import WalshSigns.Scan.Evaluate
public import WalshSigns.Scan.Outer.Meter
public import WalshSigns.Scan.Hash.Cache
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Ring

/-! # One complete direction call

The requests in the trace determine the charges of the packed routines.
The counters are annotations. They do not trigger a second evaluation of
a query. The result arrays and decisions are exactly those of Blocks.run.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Direction

open Outer (Row Table)
open Padding (height)
open Parameters (L params)
open Setup (q cap degree)
open Evaluate (Engine Request Correct)
open Packing (Run)

variable {m d a area : ℕ} {A : Table d} {e : Engine m d}

def charges {ι α : Type} (r : ι → Run α) : List ι → ℕ × ℕ
  | [] => (0, 0)
  | i :: rest =>
    let t := charges r rest
    ((r i).work + t.1, max (r i).peak t.2)

theorem charges_le {ι α : Type} {r : ι → Run α} {W B : ℕ}
    (h : ∀ i, (r i).Within W B) (xs : List ι) :
    (charges r xs).1 ≤ xs.length * W ∧ (charges r xs).2 ≤ B := by
  induction xs with
  | nil => simp [charges]
  | cons i xs ih =>
    rw [charges, List.length_cons, Nat.succ_mul, add_comm (xs.length * W)]
    exact ⟨Nat.add_le_add (h i).work ih.1, max_le (h i).peak ih.2⟩

/-- Materialize both zero-padded integer channels and retain only the
original d signs after the descent. -/
def extra (m d : ℕ) :=
  32 * (2 * m * (2 ^ height d) + d + 1) + Hash.buildWork (q m d) (height d)

def calls (m d : ℕ) :=
  height d * Blocks.Work.levelCalls (L m d) (q m d) + 2

def work (m d area : ℕ) :=
  extra m d + (2 * m * d + 2 ^ height d + 1) *
    Blocks.Work.factor (L m d) (q m d) (height d) +
    calls m d * Evaluate.work m d (2 * degree m d) area

def peak (m d a : ℕ) := Evaluate.peak m d (2 * degree m d) a

variable (hm : 0 < m) (hd : 0 < d)

def routine (e : Engine m d) : Outer.Meter.Routine m d :=
  fun U V R w =>
    let ask := e U V R
    let out := Blocks.run (L m d) (Hash.levels hm hd) (fun s => (ask s).out) w
    let bill := charges ask out.calls
    ⟨Padding.direction d out, extra m d + out.work + bill.1, bill.2⟩

theorem good (h : Correct (cap hm hd) A e a area) :
    Outer.Good (Outer.Meter.oracle (routine hm hd e)) A (params m d) := by
  intro U V R w hR hpos hUV ha _ _
  simp only [Outer.Meter.oracle, routine, Hash.levels_eq]
  apply Padding.transport
  apply Setup.direction
  · intro s _
    exact (h U V R hpos (hR ▸ Setup.denominator_le hm hd) hUV s).1
  · intro r
    rw [Padding.energy_pad]
    exact ha r

theorem within (h : Correct (cap hm hd) A e a area) :
    Outer.Meter.CostBound (params m d) (routine hm hd e) (work m d area) (peak m d a) := by
  intro U V R w hR hpos hUV
  let ask := e U V R
  let query := fun s => (ask s).out
  let out := Blocks.run (L m d) (Hash.levels hm hd) query w
  have hb (s : Request d) :
      (ask s).Within (Evaluate.work m d (2 * degree m d) area) (peak m d a) := by
    have hk := Evaluate.polynomial_degree (cap hm hd) s.op
    exact (h U V R hpos (hR ▸ Setup.denominator_le hm hd) hUV s).2.mono
      (Evaluate.work_mono hk) (Evaluate.peak_mono hk)
  obtain ⟨hw,hp⟩ := charges_le hb out.calls
  refine ⟨?_, hp⟩
  have hc : out.calls.length = calls m d := Blocks.run_calls ..
  rw [hc] at hw
  apply Nat.add_le_add (Nat.add_le_add_left _ _) hw
  have hr := Blocks.run_work (L m d) (Hash.levels hm hd) query w
  rwa [show Fintype.card (Row m d) = 2*m*d by
    simp [Row, Outer.Label, Fintype.card_prod, mul_comm m 2]] at hr

end WalshSigns.Scan.Direction
