module

public import WalshSigns.Scan.Evaluate.Contract

/-! # Evaluating in either order

Encode the shorter axis of a supplied table. When an implementation
of the transposed matrix is supplied, always encode the matrix axis.
The latter routine needs only the encoder and the rounded bank.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Evaluate

open Padding
open Setup (precision inputBits)
open Outer (Row Table)
open CappedEnergy (Cap IsSign)
open Packing (ask reindex tableEncoder encodeWork)

variable {m d : ℕ} {A : Table d}

/-- Store the output with bank labels first, regardless of the chosen orientation. -/
def packBank (p : Cap) (M : Table d) (ps : Fin (2*m) → ℕ) : Engine m d :=
  let y := matrix M
  let ax := labelEquiv m
  let ay := Equiv.refl (Fin d)
  let aj := slotsEquiv (height d)
  fun U V R =>
    let x := bank U V
    let enc := tableEncoder (reindex ax aj x)
    fun s =>
      let r := ask (precision m d) R 1 ps ax ay aj (slotsEquiv s.depth)
        y (columns s) R (polynomial p s.op) enc
      ⟨fun z => r.out z.1 z.2, r.work, r.peak⟩

abbrev Encoder (d : ℕ) := Packing.Encoder d (2^height d)

def table (M : Table d) : Encoder d :=
  tableEncoder (reindex (Equiv.refl _) (slotsEquiv _) (matrix M))

/-- No entry of the represented matrix is used here. -/
def packMatrix (p : Cap) (enc : Encoder d) (ps : Fin d → ℕ) : Engine m d :=
  let ay := Equiv.refl (Fin d)
  let ax := labelEquiv m
  let aj := slotsEquiv (height d)
  fun U V R =>
    let x := bank U V
    fun s =>
      let r := ask (precision m d) 1 R ps ay ax aj (slotsEquiv s.depth)
        x (columns s) R (polynomial p s.op) enc
      ⟨fun z => r.out z.2 z.1, r.work, r.peak⟩

def Represents (M : Table d) (e : ℕ) (enc : Encoder d) : Prop :=
  Packing.Encodes (reindex (Equiv.refl _) (slotsEquiv _) (matrix M)) 1 e enc

theorem table_spec (M : Table d) :
    Represents M (encodeWork d (2^height d)) (table M) :=
  Packing.tableEncoder_spec ((matrix_bound M).reindex _ _)

variable (hm : 0 < m) (hd : 0 < d)
  (hA : ∀ k j, IsSign (A k j)) (b : Bool) (p : Cap)

include hm hd hA

theorem bank_spec {ps : Fin (2*m) → ℕ} (hp : Packing.Primes ps (precision m d)) :
    Correct p A (packBank p (supplied A b) ps) (2*m)
      (span d (2*m) d (encodeWork (2*m) (2^height d))) := by
  intro U V R hR hR' hUV s
  have ha : 2*m ≤ 2^inputBits m d := (Nat.le_add_right _ _).trans (Setup.fits hm hd)
  have h := Packing.ask_spec (labelEquiv m) (Equiv.refl _) (slotsEquiv _) (slotsEquiv _)
    hp (parameters hm hd s ha hR' (Nat.two_pow_pos _))
    (bank_bound hUV) (matrix_bound (supplied A b)) (show (columns s).Valid from s.valid)
    (by exact_mod_cast hR.ne' : (R : ℝ) ≠ 0)
    (Packing.tableEncoder_spec ((bank_bound hUV).reindex _ _)) (polynomial p s.op)
  refine ⟨?_, ⟨h.2.work.trans (allowance (s := s)), h.2.peak⟩⟩
  funext z
  exact (h.1 z.1 z.2).trans (value hd hA b p U V R s z)

theorem matrix_spec {ps : Fin d → ℕ} (hp : Packing.Primes ps (precision m d))
    {e : ℕ} {enc : Encoder d} (he : Represents (supplied A b) e enc) :
    Correct p A (packMatrix (m := m) p enc ps) d (span d d (2*m) e) := by
  intro U V R hR hR' hUV s
  have ha : d ≤ 2^inputBits m d := le_trans (by omega) (Setup.fits hm hd)
  have h := Packing.ask_spec (Equiv.refl _) (labelEquiv m) (slotsEquiv _) (slotsEquiv _)
    hp (parameters hm hd s ha (Nat.two_pow_pos _) hR')
    (matrix_bound (supplied A b)) (bank_bound hUV) (show (columns s).Valid from s.valid)
    (by exact_mod_cast hR.ne' : (R : ℝ) ≠ 0) he (polynomial p s.op)
  refine ⟨?_, ⟨h.2.work.trans (allowance (s := s)), h.2.peak⟩⟩
  funext z
  refine (h.1 z.2 z.1).trans ?_
  rw [Packing.blockValue_swap]
  exact value hd hA b p U V R s z

end WalshSigns.Scan.Evaluate
