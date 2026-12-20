module

public import WalshSigns.Scan.Evaluate.Axes
import Mathlib.Tactic.GCongr

/-! # Required interface of a block evaluator

A query returns a whole vector of answers, the sum of its charges and
the largest magnitude bound on its packed integers. Each orientation
will discharge this contract using the same arithmetic implementation.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Evaluate

open Outer (Cells Row Table)
open CappedEnergy (Cap)
open Setup (precision)
open Padding (height)
open Packing (Run)

abbrev Engine (m d : ℕ) :=
  Cells m d → Cells m d → ℕ → Request d → Run (Row m d → ℝ)

def work (m d k area : ℕ) := 500000*(precision m d+1)^2*(k+1)^3*area

def peak (m d k a : ℕ) := 2 ^ Packing.registerBits (precision m d) k a

/-- a counts the encoded rows. The area term charges both axes and the
implementation of their packed columns. R need only fit the chosen width. -/
def Correct {m d : ℕ} (p : Cap) (A : Table d) (e : Engine m d) (a area : ℕ) : Prop :=
  ∀ U V R, 0 < R → R ≤ 2^precision m d → Bounded U V R → ∀ s,
    let r := e U V R s
    let k := (polynomial p s.op).degree
    r.out = Blocks.direct p (original A U V R) s ∧
      r.Within (work m d k area) (peak m d k a)

variable {m d k a b cost : ℕ}

theorem work_mono {i j : ℕ} (h : i ≤ j) :
    work m d i a ≤ work m d j a := by
  unfold work
  gcongr

theorem peak_mono {i j : ℕ} (h : i ≤ j) :
    peak m d i a ≤ peak m d j a := by
  unfold peak Packing.registerBits
  gcongr

def span (d a b cost : ℕ) :=
  Packing.area a b (2^height d) (2^height d) cost

theorem width (s : Request d) : 2^s.depth ≤ 2^height d :=
  Nat.pow_le_pow_right (by decide) s.le

theorem allowance {s : Request d} :
    Packing.askAllowance (precision m d) k a b (2^height d) (2^s.depth) cost ≤
      work m d k (span d a b cost) := by
  have := width s
  unfold Packing.askAllowance work span Packing.area
  gcongr

theorem parameters (hm : 0 < m) (hd : 0 < d) (s : Request d) (ha : a ≤ 2 ^ Setup.inputBits m d)
    {U V : ℕ} (hu : U ≤ 2 ^ precision m d) (hv : V ≤ 2 ^ precision m d) :
    Packing.Parameters (precision m d) a (2^height d) (2^s.depth) U V :=
  ⟨ha.trans (Nat.pow_le_pow_right (by decide) (Setup.bits_mono m d)),
    Setup.padded_le hm hd, (width s).trans (Setup.padded_le hm hd), hu, hv⟩

theorem primes (ha : a ≤ 2 ^ Setup.inputBits m d) :
    Packing.Primes (Primes.first ha) (precision m d) :=
  ⟨fun i => (Primes.first_spec ha i).1, Primes.first_injective ha,
    fun i => (Primes.first_spec ha i).2⟩

end WalshSigns.Scan.Evaluate
