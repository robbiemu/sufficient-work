module

public import WalshSigns.Scan.Packing.Width
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.GRewrite
import Mathlib.Tactic.Ring

/-! # One positive power, including preparation

The prime list is supplied by the shared sieve. The answer bound, prime
powers, tree, selectors, both packed columns, every signed scatter, the
powers, recovery, and output writes are all charged here.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {a b d n U V P k h : ℕ} {p : Fin a → ℕ}
  {C : Rows (Fin a) (Fin d)} {D : Rows (Fin b) (Fin d)}
  {s : Blocks (Fin d) (Fin n)}

/-- This also bounds the constant setup registers. The answer limit uses
repeated multiplication. The bound covers all its intermediate powers. -/
def setupPeak (P k a : ℕ) : ℕ := max (2^limitBits P k) (packedBits P k a)

theorem setup_limit (u : Parameters P a d n U V) {j : ℕ} (hj : j ≤ k) :
    2 * answerLimit d n U V j ≤ setupPeak P k a := by
  apply (limit_le u.columns u.blocks u.first u.second j).trans
  apply le_trans _ (le_max_left ..)
  apply Nat.pow_le_pow_right (by decide)
  unfold limitBits unitBits
  gcongr

theorem setup_power (u : Parameters P a d n U V) {j : ℕ} (hj : j ≤ k) :
    (d * (2 * (U * V))) ^ j ≤ setupPeak P k a := by
  have e := setup_limit (Parameters.mk (n := 1) u.rows u.columns
    (Nat.two_pow_pos _) u.first u.second) hj
  rw [answerLimit, one_mul] at e
  omega

/-- Eight operations per iteration of either the doubling loop for the height
or the multiplication loop for the magnitude threshold. The fixed part covers
the formulas for the exponents, loop setup, reads and return slots. -/
def setupWork (P k : ℕ) : ℕ := 100 + 8*(P+k)

def power (P U V k : ℕ) (p : Fin a → ℕ) (encoder : Encoder a d)
    (D : Rows (Fin b) (Fin d)) (s : Blocks (Fin d) (Fin n)) : Run (Fin a → Fin b → ℤ) :=
  let h := (shape a P).1
  let f := limitBits P k
  let m := f+P
  let w := packedBits P k a
  let q := moduli f (n * multiplyPower (d * (2*(U*V))) k) p
  let t := prepare m h q.out
  let z := queries m h w k t.out encoder D s
  ⟨z.out, setupWork P k + q.work + t.work + z.work,
    max (setupPeak P k a) (max q.peak (max t.peak z.peak))⟩

def powerWork (P k a b d n e h : ℕ) : ℕ :=
  let m := leafBits P k
  setupWork P k + (4 + a*(4*limitBits P k+10)) +
    prepareWork a m h + queriesWork a b d n m h (packedBits P k a) k e

def area (a b d n e : ℕ) : ℕ := (a+1)*(b+1) + b*(d+n+1) + (e+d+1)

def allowance (P k a b d n e : ℕ) : ℕ := 50000*(P+1)^2*(k+1)^2*area a b d n e

theorem power_work_le (hh : Height a P h) (k b d n e : ℕ) :
    powerWork P k a b d n e h ≤ allowance P k a b d n e := by
  simp only [powerWork, prepareWork, queriesWork, recoverWork, Tree.passWork, selectWork]
  grw [hh.width, hh.small]
  unfold scanWork setupWork leafBits packedBits allowance area limitBits unitBits
  ring_nf
  omega

theorem power_spec {e : ℕ} {encoder : Encoder a d} (hp : Primes p P)
    (u : Parameters P a d n U V) (hC : C.Bounded U) (hD : D.Bounded V) (hs : s.Valid)
    (enc : Encodes C U e encoder) (k : ℕ) :
    let r := power P U V k p encoder D s
    (∀ i l, r.out i l = s.power (C.entry D i l) k) ∧
    r.Within (allowance P k a b d n e) (2^registerBits P k a) := by
  simp only [power, multiplyPower_eq]
  have hh := height u.rows
  obtain ⟨hq, wq, pq⟩ := moduli_spec hp (limit_le u.columns u.blocks u.first u.second k)
  obtain ⟨ht, wt, pt⟩ := prepare_spec hh.covers hq
  obtain ⟨hw, hx⟩ := scan_fits u hh ht.root.2
  obtain ⟨he, wz, pz⟩ := queries_spec ht hC hD hs hw hx enc
  have hr := recover_fits hh ht.root.2
  have hm : leafBits P k ≤ registerBits P k a := by
    rw [register_eq]
    have := leaf_fits P k a
    omega
  have hsetup : setupPeak P k a ≤ 2^registerBits P k a := by
    apply max_le
    · apply Nat.pow_le_pow_right (by decide)
      unfold leafBits at hm
      omega
    · apply le_trans _ Nat.lt_two_pow_self.le
      rw [register_eq]
      omega
  refine ⟨he, ⟨?_, max_le hsetup (max_le
    (pq.trans (Nat.pow_le_pow_right (by decide) hm))
    (max_le (pt.trans ((le_max_right ..).trans hr)) (pz.trans hr)))⟩⟩
  exact (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add le_rfl wq) wt) wz).trans
    (power_work_le hh k b d n e)

end WalshSigns.Scan.Packing
