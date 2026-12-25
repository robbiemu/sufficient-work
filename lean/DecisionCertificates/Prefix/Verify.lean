module

public import DecisionCertificates.Prefix.Solves

/-! Executable verification of a decoded rational packet. The witness is
needed during construction or audit, never during prefix readout. A failed
verification gives no authority to use the packet. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients

variable {n d : Nat}

/-- The trial key is h/D. The rounding allowance is α and the remaining
allowance is charged to the trial residual. -/
structure Proposal (n : Nat) where
  h : Vec n
  D : Rat
  α : Rat

def Table.checkAt (table : Table) (A : Columns n d) (trial : Nat → Proposal n)
    (j : Fin d) : Bool :=
  if j.val = 0 then true else
  match table.entry j.val with
  | none => true
  | some r =>
    let F := frozen A j.val j.isLt
    let T := free A j.val j.isLt
    let p := trial j.val
    let β := r.e - p.α
    decide (0 < p.D ∧ 0 ≤ p.α ∧ 0 ≤ β ∧
      normSq (fun k => p.D * r.t k + table.U * project F p.h k) ≤ (p.D * p.α) ^ 2 ∧
      table.U ^ 2 * normSq (residual (energy A) (c2Factor d) p.D T (T 0) p.h)
        ≤ energy A * (p.D * β) ^ 2)

/-- Check every stored record, without access to the weight row. -/
def Table.verify (table : Table) (A : Columns n d) (trial : Nat → Proposal n) : Bool :=
  decide (0 < energy A ∧ 0 < table.U) && (List.finRange d).all (table.checkAt A trial)

theorem Table.verify_sound {table : Table} {A : Columns n d} {trial : Nat → Proposal n}
    (ok : table.verify A trial) : 0 < energy A ∧ 0 < table.U ∧ table.Checked A := by
  obtain ⟨pos, all⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨hE, hU⟩ := of_decide_eq_true pos
  refine ⟨hE, hU, ?_⟩
  intro j hj hd r hr
  have good := List.all_eq_true.mp all ⟨j, hd⟩ (by simp)
  have hne : j ≠ 0 := by omega
  simp only [checkAt, hne, ↓reduceIte, hr, decide_eq_true_eq] at good
  let p := trial j
  exact ⟨p.h, p.D, p.α, r.e - p.α, good.1, good.2.1, good.2.2.1, by grind, good.2.2.2⟩

/-- Given a successful check of this packet on A, a read requires no
activation columns. One may subsequently restart at any earlier cut. -/
theorem verified_screen {table : Table} {row : Row} {A : Columns n d} {trial : Nat → Proposal n}
    (ok : table.verify A trial) (hW : 0 < row.W) :
    let full := row.full A
    let estimate := Squared.sketch (table.center row) (table.square row)
    let p := screen (3 * row.b 0 / row.W) estimate d
    Certified full estimate d p ∧
      ∀ k, k ≤ p.length → fallback full d k p = dense full d := by
  obtain ⟨hE, hU, ht⟩ := Table.verify_sound ok
  exact screen_certified_of_residual hE hW hU ht

open Fixture in
/-- Reducing the fine allowance by one unit or removing the denominator
invalidates this witness. At the coarser scale the witness is valid, but
the strict cell test still abstains. -/
theorem verify_example :
    let p := fun (_ : Nat) => (⟨fun _ => 63, 64, 1⟩ : Proposal 1)
    (packet 8 4).verify activations p = true ∧
    (packet 16 6).verify activations p = true ∧
    (packet 16 5).verify activations p = false ∧
    (packet 16 6).verify activations (fun i => { p i with D := 0 }) = false ∧
    screen (1 / 4) (estimate 8 4) 3 = [0] ∧ screen (1 / 4) (estimate 16 6) 3 = [0,1] := by
  decide +kernel

open Fixture in
/-- An otherwise valid packet cannot be transferred to another activation
matrix just because its dimensions and energy match. -/
theorem different_matrix :
    let B : Columns 1 3 := fun k _ => if k = 0 then 1 else if k = 1 then -1 else 0
    let p := fun (_ : Nat) => (⟨fun _ => 63, 64, 1⟩ : Proposal 1)
    energy B = energy activations ∧
    (packet 16 6).verify activations p = true ∧
    (packet 16 6).verify B p = false ∧
    row.full B [0] = 39 / 304 ∧
    screen (1 / 4) (estimate 16 6) 3 = [0, 1] ∧ dense (row.full B) 2 = [0, 0] := by
  decide +kernel

end DecisionCertificates.Prefix.Coefficients
