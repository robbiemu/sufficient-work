module

public import KVReads.Halfspace.Reader.Guarantee

/-! # Directory widths, integer products and the native BF16 reference -/

@[expose] public section

namespace KVReads.Halfspace

open Moments.Parity (FiniteBF16)
open SharedMarks.ChargedScores (units units_exact)

variable {n d bK bQ : ℕ}

def width (q : Fin d → ℤ) : ℕ := Finset.univ.sup (fun j => (q j).natAbs.size)

/-- Computed by the writer and stored in the prefix directory. -/
def keyWidth (K : Fin n → Fin d → ℤ) : ℕ := Finset.univ.sup (fun i => width (K i))

theorem width_covers (q : Fin d → ℤ) (j : Fin d) : (q j).natAbs < 2^width q :=
  Nat.size_le.mp (Finset.le_sup (f := fun i => (q i).natAbs.size) (Finset.mem_univ j))

theorem keyWidth_covers (K : Fin n → Fin d → ℤ) (i : Fin n) (j : Fin d) :
    (K i j).natAbs < 2^keyWidth K :=
  (width_covers (K i) j).trans_le
    (Nat.pow_le_pow_right (by decide) (Finset.le_sup (f := fun k => width (K k)) (Finset.mem_univ i)))

theorem width_le_keyWidth (K : Fin n → Fin d → ℤ) (i : Fin n) :
    width (K i) ≤ keyWidth K :=
  Finset.le_sup (f := fun j => width (K j)) (Finset.mem_univ i)

theorem dot_bound (K Q : Fin d → ℤ) (hd : d ≤ 128)
    (hk : ∀ j, (K j).natAbs < 2^bK) (hq : ∀ j, (Q j).natAbs < 2^bQ) :
    |dot Q K| < (2:ℤ)^(7+bK+bQ) := by
  let u : ℤ := 2^bK * 2^bQ
  have hp : 1 ≤ u := one_le_mul_of_one_le_of_one_le
    (one_le_pow₀ (by norm_num)) (one_le_pow₀ (by norm_num))
  have ht (j : Fin d) : |Q j * K j| ≤ u-1 := by
    have h := Nat.mul_lt_mul_of_lt_of_le (hk j) (hq j).le (by positivity)
    have h' : |Q j * K j| < u := by
      rw [mul_comm, ← Int.natCast_natAbs, Int.natAbs_mul]
      unfold u
      exact_mod_cast h
    omega
  calc
    _ ≤ ∑ j, |Q j * K j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _j : Fin d, (u-1) := Finset.sum_le_sum fun j _ => ht j
    _ = d * (u-1) := by simp [mul_sub]
    _ ≤ 128 * (u-1) := mul_le_mul_of_nonneg_right (by exact_mod_cast hd) (by omega)
    _ < 128 * u := by omega
    _ = _ := by rw [pow_add, pow_add]; unfold u; ring

theorem input_range {K : Fin n → Fin d → ℤ} {Q : Fin d → ℤ} (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs < 2^bK) (hq : ∀ j, (Q j).natAbs < 2^bQ) :
    InRange (fun i => dot Q (K i)) (7+bK+bQ) := by
  intro i
  have h := abs_lt.mp (dot_bound _ _ hd (hk i) hq)
  exact ⟨h.1.le, h.2⟩

def toUnits (x : Fin d → FiniteBF16) (j : Fin d) := units (x j)
def rows (X : Fin n → Fin d → FiniteBF16) (i : Fin n) := toUnits (X i)

set_option exponentiation.threshold 532

theorem native_width (z : FiniteBF16) : (units z).natAbs < 2^261 :=
  (native_units_bound z).trans_lt (by decide)

theorem native_range (K : Fin n → Fin 128 → FiniteBF16) (Q : Fin 128 → FiniteBF16) :
    InRange (fun i => dot (toUnits Q) (rows K i)) 529 :=
  input_range (bK := 261) (bQ := 261) le_rfl
    (fun i j => native_width (K i j)) (fun j => native_width (Q j))

theorem native_keyWidth (K : Fin n → Fin d → FiniteBF16) :
    keyWidth (rows K) ≤ 261 :=
  Finset.sup_le fun i _ => Finset.sup_le fun j _ => Nat.size_le.mpr (native_width (K i j))

theorem native_queryWidth (Q : Fin d → FiniteBF16) : width (toUnits Q) ≤ 261 :=
  Finset.sup_le fun j _ => Nat.size_le.mpr (native_width (Q j))

/-- Dots of the actual lattice points. The dimension-128 scale remains
fixed when fewer than 128 coordinates are used in zero-padded checks. -/
noncomputable def latticeWeights (K : Fin n → Fin d → ℤ) (Q : Fin d → ℤ) (i : Fin n) :=
  Real.exp ((∑ j, ((Q j:ℝ) / 2^133) * ((K i j:ℝ) / 2^133)) / Real.sqrt 128)

theorem original_eq_lattice (K : Fin n → Fin d → ℤ) (Q : Fin d → ℤ) :
    original (fun i => dot Q (K i)) = latticeWeights K Q := by
  funext i
  unfold original latticeWeights dot scale
  congr 1
  rw [div_mul_eq_div_div, Int.cast_sum, Finset.sum_div]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Int.cast_mul, div_mul_div_comm, show (dotUnit:ℝ) = (2:ℝ)^133 * 2^133 by
    unfold dotUnit; rw [Nat.cast_pow, Nat.cast_ofNat]; exact pow_add (2:ℝ) 133 133]

/-- No dependence on the approximation or on the purchased shift. -/
noncomputable def nativeWeights (K : Fin n → Fin 128 → FiniteBF16)
    (Q : Fin 128 → FiniteBF16) (i : Fin n) :=
  Real.exp ((∑ j, ((Q j).toRat:ℝ) * ((K i j).toRat:ℝ)) / Real.sqrt 128)

theorem original_eq_native (K : Fin n → Fin 128 → FiniteBF16) (Q : Fin 128 → FiniteBF16) :
    original (fun i => dot (toUnits Q) (rows K i)) = nativeWeights K Q := by
  rw [original_eq_lattice (rows K)]
  funext i
  simp only [latticeWeights, nativeWeights, units_exact, rows, toUnits]
  push_cast
  rfl

end KVReads.Halfspace
