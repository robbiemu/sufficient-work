module

public import WalshSigns.Scan.Packing.Layout
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/-!
# Exact polynomial block queries

All loops are over ordinary indices. A batch caches the recovered arrays
and one scaled real coefficient for each monomial. Final output writes use
the stored axis order. Layout equivalences describe the correspondence of
those array positions to the mathematical labels.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Packing

variable {X Y J H : Type} {a b d n U V P e : ℕ}
  {p : Fin a → ℕ} {encoder : Encoder a d}

/-- The cap uses `i+1` recurrence steps for its `i`-th coefficient. Ten
operations cover index arithmetic, comparisons, the two products, the
division by the positive index, reads and return. Setup includes forming
`-1/p.limit`, with `p.limit > 0` by `CappedEnergy.Cap.limit_pos`. -/
def Query.coefficientWork : (F : Query) → Fin F.count → ℕ
  | linear, _ => 1
  | square, _ => 1
  | cap _, i => 10*(i.val+1)+12

theorem Query.coefficientWork_le (F : Query) (j : Fin F.count) :
    F.coefficientWork j ≤ 10*F.degree+12 := by
  cases F with
  | linear | square => simp [coefficientWork, degree]
  | cap p =>
    have hi : j.val < p.N := j.isLt
    exact Nat.add_le_add_right (Nat.mul_le_mul_left _ (show j.val+1 ≤ 2*p.N by omega)) _

/-- Compute the integer power before using its real scale. The scaling
allowance includes `k` multiplications for the denominator power. -/
def scaled (P U V : ℕ) (p : Fin a → ℕ) (D : Rows (Fin b) (Fin d))
    (s : Blocks (Fin d) (Fin n)) (R : ℝ) (F : Query) (encoder : Encoder a d)
    (j : Fin F.count) : Run (ℝ × (Fin a → Fin b → ℤ)) :=
  let k := F.order j
  let z := power P U V k p encoder D s
  let c := F.coefficient j / multiplyPower R k
  ⟨(c, z.out), z.work + F.coefficientWork j + 6*k + 12, z.peak⟩

def termAllowance (P k a b d n e : ℕ) : ℕ :=
  allowance P k a b d n e + (10*k+12) + 6*k + 12

theorem scaled_spec {C : Rows (Fin a) (Fin d)} {D : Rows (Fin b) (Fin d)}
    {s : Blocks (Fin d) (Fin n)} (hp : Primes p P) (u : Parameters P a d n U V)
    (hC : C.Bounded U) (hD : D.Bounded V) (hs : s.Valid)
    (enc : Encodes C U e encoder) (R : ℝ) (F : Query) (j : Fin F.count) :
    let r := scaled P U V p D s R F encoder j
    (∀ i l, r.out.2 i l = s.power (C.entry D i l) (F.order j)) ∧
    r.Within (termAllowance P F.degree a b d n e) (2^registerBits P F.degree a) := by
  obtain ⟨he, hw, hz⟩ := power_spec hp u hC hD hs enc (F.order j)
  have ho := F.order_le j
  refine ⟨he, ⟨?_, hz.trans ?_⟩⟩
  · have hw' : allowance P (F.order j) a b d n e ≤ allowance P F.degree a b d n e := by
      unfold allowance
      gcongr
    exact Nat.add_le_add_right (Nat.add_le_add (Nat.add_le_add
      (hw.trans hw') (F.coefficientWork_le j)) (Nat.mul_le_mul_left _ ho)) _
  · unfold registerBits
    gcongr

/-- Eight operations per monomial per output slot for reading a cached
coefficient and answer, multiplying, accumulating, and advancing. The
other terms cover array access, row and answer writes, and loop setup. -/
def outputWork (a b k : ℕ) : ℕ := 12 + a*(8 + b*(8*k+8))

/-- The first axis is accessed exclusively through the supplied encoder.
The integer peak excludes real quantities and any internal real signals
of that encoder. -/
def ask (P U V : ℕ) (primes : Fin a → ℕ) (ax : X ≃ Fin a) (ay : Y ≃ Fin b)
    (aj : J ≃ Fin d) (ah : H ≃ Fin n) (D : Rows Y J)
    (s : Blocks J H) (R : ℝ) (F : Query) (encoder : Encoder a d) : Run (X → Y → ℝ) :=
  let t := batch (scaled P U V primes (reindex ay aj D) (relocate aj ah s) R F encoder)
  let out := Vector.ofFn fun i => Vector.ofFn fun l =>
    ∑ j, (t.out j).1 * ((t.out j).2 i l : ℝ)
  ⟨fun i l => read (read out (ax i)) (ay l), t.work + outputWork a b F.count, t.peak⟩

def askAllowance (P k a b d n e : ℕ) : ℕ := 500000*(P+1)^2*(k+1)^3*area a b d n e

theorem ask_work_le (P k a b d n e : ℕ) :
    4 + k*(termAllowance P k a b d n e+6) + outputWork a b k ≤
      askAllowance P k a b d n e := by
  unfold askAllowance termAllowance outputWork allowance area
  ring_nf
  omega

/-- A single packed query returns one answer for every pair of rows.
The work includes generating the coefficients, constructing all selector
systems and recovering the answers. The common sieve is charged by the caller. -/
theorem ask_spec [Fintype J] [Fintype H] [DecidableEq H]
    {C : Rows X J} {D : Rows Y J} {s : Blocks J H} {R : ℝ}
    (ax : X ≃ Fin a) (ay : Y ≃ Fin b) (aj : J ≃ Fin d) (ah : H ≃ Fin n)
    (hp : Primes p P) (u : Parameters P a d n U V)
    (hC : C.Bounded U) (hD : D.Bounded V) (hs : s.Valid) (hR : R ≠ 0)
    (enc : Encodes (reindex ax aj C) U e encoder) (F : Query) :
    let r := ask P U V p ax ay aj ah D s R F encoder
    (∀ i l, r.out i l = ∑ h, F.eval (blockValue C D s R i l h)) ∧
    r.Within (askAllowance P F.degree a b d n e) (2^registerBits P F.degree a) := by
  have he := scaled_spec hp u (hC.reindex ax aj) (hD.reindex ay aj) (hs.relocate aj ah) enc R F
  obtain ⟨hw, hz⟩ := batch_within fun j => (he j).2
  refine ⟨?_, ⟨?_, hz⟩⟩
  · intro i l
    rw [sum_query C D s hR]
    simp only [ask, read_ofFn, batch_out]
    apply Finset.sum_congr rfl
    intro j _
    rw [(he j).1, layout_power]
    simp only [scaled, multiplyPower_eq]
  · apply (Nat.add_le_add_right hw _).trans
    apply le_trans _ (ask_work_le ..)
    have := F.count_le
    unfold outputWork
    gcongr

end WalshSigns.Scan.Packing
