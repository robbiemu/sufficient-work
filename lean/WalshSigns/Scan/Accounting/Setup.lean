module

public import WalshSigns.Scan.Access.Correct
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/-! # Setup costs at the input scale

Write B for the representation size plus md. A single power of B pays
for the bank passes, all padded levels of address tables, and the prefix
sieve. Only polynomial functions of the logarithmic scale remain.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Accounting

open Parameters (L)
open Setup (inputBits precision)
open Padding (height)

def bins (l : ℕ) := 40000*l^5
def bits (l : ℕ) := 2*(256*l+4)

/-- Threshold sieve for the field, using the quadratic bound on writes. -/
def field (l : ℕ) := 52*(2*bins l+1)^2 + 8*(2*bins l+1)

/-- Prefix sieve for packing, using the linear-times-height bound. -/
def prefixWork (l : ℕ) :=
  40*(bits l+1) + 12*((bits l+1)*bits l)

def initial (l : ℕ) :=
  128 + 64 + 3000*l + 3 * (256 * (2*l+1)^2) + 8*(2*l+1) + field l + 256 + prefixWork l

variable {m d B : ℕ} {A : Outer.Table d} {r : Access m d}
  (hm : 0 < m) (hd : 0 < d) (hb : m*d ≤ B)

include hm hd hb

theorem scale : 1 ≤ B ∧ m ≤ B ∧ d ≤ B :=
  ⟨(Nat.mul_pos hm hd).trans_le hb, (Nat.le_mul_of_pos_right m hd).trans hb,
    (Nat.le_mul_of_pos_left d hm).trans hb⟩

private theorem prefix_le (hr : r.rows ≤ d) :
    Primes.work (Primes.limit r.rows (inputBits m d)) ≤ B * prefixWork (L m d) := by
  obtain ⟨h₀,_,hd'⟩ := scale hm hd hb
  have hlim : Primes.limit r.rows (inputBits m d) ≤ B * bits (L m d) := by
    unfold Primes.limit inputBits bits
    rw [show B * (2*(256*L m d+4)) = 2 * (B * (256*L m d+4)) by ring]
    exact Nat.mul_le_mul_left 2 (Nat.mul_le_mul_right _ (hr.trans hd'))
  refine (Primes.work_bound (Primes.limit_le r.fits)).trans ?_
  change 40 * (Primes.limit _ _ + 1) +
    12 * ((bits (L m d) + 1) * Primes.limit _ _) ≤ _
  refine le_trans (b := 40 * (B * bits (L m d) + B) +
    12 * ((bits (L m d) + 1) * (B * bits (L m d)))) ?_ ?_
  · gcongr
  · unfold prefixWork
    exact le_of_eq (by ring)

private theorem preparation : prepareWork m d ≤
    B * (128 + 64 + 3000*L m d + 3 * (256 * (2*L m d+1)^2) +
      8*(2*L m d+1) + field (L m d)) := by
  obtain ⟨h₀,hm',hd'⟩ := scale hm hd hb
  have hheight := Setup.height_le hm hd
  have hbits := Setup.bits_le hm hd
  have hq : Setup.start m d ≤ bins (L m d) :=
    (Setup.start_le hm hd).trans (Setup.q_le hm hd)
  have hb' : m+d+1 ≤ B*3 := by omega
  have hn : 32 * m * (d+1) ≤ B * 64 := by
    rw [show 32*m*(d+1) = 32*(m*d)+32*m by ring]
    omega
  rw [prepareWork, Setup.doubling_eq]
  have hpre : Padding.setupWork m d ≤ B*3*(256*(2*L m d+1)^2) := by
    refine (Padding.setupWork_le m hd).trans ?_
    gcongr
  have hf : Primes.nextWork (Setup.start m d) ≤ field (L m d) := by
    refine (Primes.nextWork_le _).trans ?_
    unfold field
    gcongr
  have hs : 8 * (Nat.clog 2 (8*d+1) + 1) ≤ 8*(2*L m d+1) :=
    Nat.mul_le_mul_left 8 (Nat.add_le_add_right hbits _)
  simp only [Nat.mul_add B, ← Nat.mul_assoc B 3]
  exact Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add
    (Nat.le_mul_of_pos_left _ h₀) hn) ((Parameters.compute_work_le hm hd).trans
      (Nat.le_mul_of_pos_left _ h₀))) hpre) (hs.trans (Nat.le_mul_of_pos_left _ h₀)))
    (hf.trans (Nat.le_mul_of_pos_left _ h₀))

omit hb in
theorem setup (h : Access.Valid hm hd r A B) :
    r.setup ≤ B * initial (L m d) := by
  rw [initial, Nat.mul_add, Nat.mul_add B _ 256, mul_comm B 256]
  exact Nat.add_le_add (Nat.add_le_add (preparation hm hd h.bank) h.loading)
    (prefix_le hm hd h.bank h.short)

end WalshSigns.Scan.Accounting
