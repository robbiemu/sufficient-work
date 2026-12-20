module

public import WalshSigns.Scan.Outer
public import WalshSigns.Scan.Packing.Division

/-! # Accounting for direction calls on the actual walk

The routine returns the common direction together with its work and peak
integer magnitude. Each invocation uses the state reached by the previous
choices. We accumulate the returned work and take the maximum of the returned
peaks. The peak field here tracks integer data inside the nested routines.
The walk's local work includes the comparison searches and both proposals.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer.Meter

open CappedEnergy (energy IsSign)
open Packing (Run)

abbrev Routine (m d : ℕ) :=
  Cells m d → Cells m d → ℕ → (Row m d → ℝ) → Run (Direction m d)

variable {m d : ℕ}

def oracle (r : Routine m d) : Oracle m d := fun U V R w => (r U V R w).out

def invoke (p : Params) (r : Routine m d) (u : Bank m d) (st : State m d) : Run (Direction m d) :=
  let t := prepare p u st.y
  r t.U t.V (p.R d) (normalize st.W)

/-- The measured run calls the routine exactly once per stage. Its output
chooses the next point, and hence the next pair of input tables. -/
def trace (p : Params) (r : Routine m d) (u : Bank m d) : ℕ → Run (State m d)
  | 0 => ⟨start m d, setupCost m d, 0⟩
  | t + 1 =>
    let prev := trace p r u t
    let call := invoke p r u prev.out
    let st := prev.out.orient p (call.out.scaled p)
    ⟨st, prev.work + call.work + stepCost p m d, max prev.peak call.peak⟩

def run (p : Params) (r : Routine m d) (u : Bank m d) : Run (Fin d → ℝ) :=
  let final := trace p r u p.T
  ⟨final.out.y, final.work + d, final.peak⟩

theorem trace_out (p : Params) (r : Routine m d) (u : Bank m d) (t : ℕ) :
    (trace p r u t).out = evolve p (oracle r) u t := by
  induction t with
  | zero => rfl
  | succ _ ih => exact congrArg (step p (oracle r) u) ih

theorem run_out (p : Params) (r : Routine m d) (u : Bank m d) :
    (run p r u).out = Outer.run p (oracle r) u := by
  change (trace p r u p.T).out.y = (evolve p (oracle r) u p.T).y
  rw [trace_out]

/-- Only the prescribed denominator and the two bounded tables need a
work guarantee. In particular the computation can use their known width. -/
abbrev CostBound (p : Params) (r : Routine m d) (W B : ℕ) : Prop :=
  ∀ U V R w, R = p.R d → 0 < R →
    (∀ l j, |U l j| ≤ (R : ℤ) ∧ |V l j| ≤ (R : ℤ)) → (r U V R w).Within W B

variable {p : Params} {r : Routine m d} {u : Bank m d} {A : Table d} {W B : ℕ}

theorem trace_within (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1)
    (good : Good (oracle r) A p) (hw : CostBound p r W B) (t : ℕ) :
    (trace p r u t).Within ((evolve p (oracle r) u t).localCost + t * W) B := by
  induction t with
  | zero =>
    constructor
    · simp [trace, evolve, start]
    · exact Nat.zero_le _
  | succ t ih =>
    let prev := trace p r u t
    let call := invoke p r u prev.out
    have hy : ∀ j, Grid.On p.K (prev.out.y j) := by
      dsimp only [prev]
      rw [trace_out]
      exact (evolve_spec hp hm hd hA hu good t).1.grid
    let input := prepare p u prev.out.y
    have hc : call.Within W B :=
      hw input.U input.V (p.R d) (normalize prev.out.W) rfl (hp.R_pos hd)
        (prepare_bounds hp hu hy)
    constructor
    · change prev.work + call.work + stepCost p m d ≤ _
      rw [evolve, (step_work _ _ _ _).1, Nat.succ_mul]
      have hprev : prev.work ≤ (evolve p (oracle r) u t).localCost + t * W := ih.work
      have hcall := hc.work
      omega
    · exact max_le ih.peak hc.peak

theorem run_within (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1)
    (good : Good (oracle r) A p) (hw : CostBound p r W B) :
    (run p r u).Within ((execute p (oracle r) u).localCost + p.T * W) B := by
  have h := trace_within hp hm hd hA hu good hw p.T
  refine ⟨?_, h.peak⟩
  change (trace p r u p.T).work + d ≤ (evolve p (oracle r) u p.T).localCost + d + p.T * W
  rw [add_right_comm _ d]
  exact Nat.add_le_add_right h.work d

end WalshSigns.Scan.Outer.Meter
