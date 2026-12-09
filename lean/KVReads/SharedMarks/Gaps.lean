module

public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Algebra.BigOperators.Ring.Finset

/-! # Truncated geometric gaps on an ordered complement

A trace records every first hit and one terminal run of misses. Its span is
the number of previously unseen rows. The codec below matches the joint
independent Bernoulli mass on those rows, including zero-probability atoms.
-/

@[expose] public section

namespace KVReads.SharedMarks.Gaps

/-- `hit g rest` skips `g` misses and emits one row. `done m` accounts for
all `m` rows left at termination, including an empty remaining complement. -/
inductive Trace where
  | done (misses : ℕ)
  | hit (misses : ℕ) (rest : Trace)
  deriving DecidableEq, Repr

def Trace.span : Trace → ℕ
  | .done m => m
  | .hit g rest => g + 1 + rest.span

def Trace.bits : Trace → List Bool
  | .done m => List.replicate m false
  | .hit g rest => List.replicate g false ++ true :: rest.bits

/-- Extend the leading run of misses by one row. -/
def Trace.prependMiss : Trace → Trace
  | .done m => .done (m + 1)
  | .hit g rest => .hit (g + 1) rest

/-- Run-length encoding of the membership indicators in complement order. -/
def encode : List Bool → Trace
  | [] => .done 0
  | false :: bs => (encode bs).prependMiss
  | true :: bs => .hit 0 (encode bs)

private theorem bits_prependMiss (t : Trace) :
    t.prependMiss.bits = false :: t.bits := by
  cases t <;> simp [Trace.prependMiss, Trace.bits, List.replicate_succ]

@[simp] theorem bits_encode (bs : List Bool) : (encode bs).bits = bs := by
  induction bs with
  | nil => rfl
  | cons b bs ih =>
    cases b <;> simp [encode, Trace.bits, bits_prependMiss, ih]

private theorem encode_allMiss (m : ℕ) :
    encode (List.replicate m false) = .done m := by
  induction m with
  | zero => rfl
  | succ m ih => simp [List.replicate_succ, encode, ih, Trace.prependMiss]

private theorem encode_firstHit (g : ℕ) (bs : List Bool) :
    encode (List.replicate g false ++ true :: bs) = .hit g (encode bs) := by
  induction g with
  | zero => rfl
  | succ g ih => simp [List.replicate_succ, encode, ih, Trace.prependMiss]

@[simp] theorem encode_bits (t : Trace) : encode t.bits = t := by
  induction t with
  | done m => exact encode_allMiss m
  | hit g rest ih => simp [Trace.bits, encode_firstHit, ih]

@[simp] theorem length_bits (t : Trace) : t.bits.length = t.span := by
  induction t with
  | done m => simp [Trace.bits, Trace.span]
  | hit g rest ih => simp [Trace.bits, Trace.span, ih, Nat.add_assoc, Nat.add_comm 1]

@[simp] theorem span_encode (bs : List Bool) : (encode bs).span = bs.length := by
  rw [← length_bits, bits_encode]

/-- All traces with exactly `m` available rows correspond to row-membership
lists of that length. An out-of-range hit and an early terminal carry a
different span. -/
def fixedWidthEquiv (m : ℕ) :
    { bs : List Bool // bs.length = m } ≃ { t : Trace // t.span = m } where
  toFun bs := ⟨encode bs.val, (span_encode _).trans bs.property⟩
  invFun t := ⟨t.val.bits, (length_bits _).trans t.property⟩
  left_inv bs := Subtype.ext (bits_encode bs.val)
  right_inv t := Subtype.ext (encode_bits t.val)

variable {α : Type*}

/-- Address emission by successive skips in the supplied complement. -/
def Trace.select : Trace → List α → List α
  | .done _, _ => []
  | .hit g rest, rows =>
    match rows.drop g with
    | [] => []
    | row :: tail => row :: rest.select tail

private theorem select_prependMiss (t : Trace) (row : α) (rows : List α) :
    t.prependMiss.select (row :: rows) = t.select rows := by
  cases t <;> rfl

/-- The gap traversal emits exactly the successes, in complement order. -/
theorem select_encode (rows : List α) (hit : α → Bool) :
    (encode (rows.map hit)).select rows = rows.filter hit := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    cases h : hit row <;>
      simp [h, encode, Trace.select, select_prependMiss, ih]

theorem select_encode_nodup (rows : List α) (hit : α → Bool) (h : rows.Nodup) :
    ((encode (rows.map hit)).select rows).Nodup := by
  rw [select_encode]
  exact h.filter hit

/-- Filtering out the old rows before decoding preserves their original
addresses and excludes them from the newly emitted list. -/
theorem select_unseen (rows : List α) (seen hit : α → Bool) :
    let unseen := rows.filter fun row => !(seen row)
    (encode (unseen.map hit)).select unseen = rows.filter fun row => !(seen row) && hit row := by
  simp [select_encode, List.filter_filter, Bool.and_comm]

variable {R : Type*} [CommSemiring R]

/-- Mass of a row-membership atom under independent trials with the supplied
success and failure weights. In the probability application they sum to one. -/
def rowMass (yes no : R) (bs : List Bool) : R :=
  (bs.map fun b => if b then yes else no).prod

/-- Recursive truncated geometric mass. A first hit after `g` misses has
factor `no ^ g * yes`. Ending with `m` remaining rows has mass `no ^ m`. -/
def Trace.mass (yes no : R) : Trace → R
  | .done m => no ^ m
  | .hit g rest => no ^ g * yes * rest.mass yes no

private theorem mass_prependMiss (t : Trace) (yes no : R) :
    t.prependMiss.mass yes no = no * t.mass yes no := by
  cases t <;> simp [Trace.prependMiss, Trace.mass, pow_succ', mul_assoc]

/-- Equality on each complete trace, including the final no-hit outcome. -/
theorem mass_encode (yes no : R) (bs : List Bool) :
    (encode bs).mass yes no = rowMass yes no bs := by
  induction bs with
  | nil => simp [encode, Trace.mass, rowMass]
  | cons b bs ih =>
    cases b <;> simp [encode, Trace.mass, mass_prependMiss, ih, rowMass]

/-- With an empty band, only the all-miss assignment can occur. When the
whole remaining interval is exposed, only the all-hit assignment can occur.
Both statements assign mass one to the empty list. -/
theorem endpoint_masses (bs : List Bool) :
    (encode bs).mass (0 : R) 1 = (if true ∈ bs then 0 else 1) ∧
    (encode bs).mass (1 : R) 0 = (if false ∈ bs then 0 else 1) := by
  simp only [mass_encode]
  induction bs with
  | nil => simp [rowMass]
  | cons b bs ih =>
    simp only [rowMass] at ih ⊢
    cases b <;> simp [ih.1, ih.2]

/-- The gap mass on a finite indexed membership assignment in product form. -/
theorem mass_encode_ofFn {m : ℕ} (yes no : R) (hit : Fin m → Bool) :
    (encode (List.ofFn hit)).mass yes no = ∏ i, if hit i then yes else no := by
  rw [mass_encode]
  simp [rowMass, Fin.prod_ofFn]

/-- Summing over all fixed-width atoms gives a probability law whenever the
two row weights sum to one. -/
theorem sum_mass_encode (m : ℕ) (yes no : R) (h : yes + no = 1) :
    (∑ hit : Fin m → Bool, (encode (List.ofFn hit)).mass yes no) = 1 := by
  simp_rw [mass_encode_ofFn]
  rw [← Fintype.sum_pow (fun b : Bool => if b then yes else no)]
  simp [h]

/-- Marginalizing every possible suffix leaves exactly the geometric
first-hit weight. The complement has `g + 1 + r` rows. -/
theorem firstHit_mass (g r : ℕ) (yes no : R) (h : yes + no = 1) :
    (∑ tail : Fin r → Bool, (Trace.hit g (encode (List.ofFn tail))).mass yes no) =
      no ^ g * yes := by
  simp only [Trace.mass, ← Finset.mul_sum, sum_mass_encode r yes no h, mul_one]

/-- At a single step the possibilities are a first hit at some `g < m`, or
termination after `m` misses. -/
theorem firstStep_sum (m : ℕ) (yes no : R) (h : yes + no = 1) :
    (∑ g ∈ Finset.range m, no ^ g * yes) + no ^ m = 1 := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, pow_succ, add_assoc, ← mul_add, h, mul_one, ih]

end KVReads.SharedMarks.Gaps
