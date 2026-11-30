module

public import WalshSigns.Walsh
public import WalshSigns.MomentBounds
import Mathlib.Data.Rat.BigOperators
import Mathlib.Tactic.Positivity

/-! Executable rational Walsh coefficients and the stored-input crest certificate.
The proofs relate the computed rationals to the real-valued paper definitions. -/

@[expose] public section

namespace WalshSigns.ExactReplay

/-- Enumerate the cube in binary order, starting with its most significant bit. -/
def vertices : (k : ℕ) → List (Bits k)
  | 0 => [0]
  | k + 1 => (vertices k).map (bitsCons 0) ++ (vertices k).map (bitsCons 1)

theorem mem_vertices {k : ℕ} (t : Bits k) : t ∈ vertices k := by
  induction k with
  | zero => simp [vertices, bitsZero_unique t]
  | succ k ih =>
    have ht := ih (Fin.tail t)
    rcases bit_eq_zero_or_one (t 0) with h | h
    · exact List.mem_append_left _ (List.mem_map.mpr
        ⟨Fin.tail t, ht, h ▸ bitsCons_head_tail t⟩)
    · exact List.mem_append_right _ (List.mem_map.mpr
        ⟨Fin.tail t, ht, h ▸ bitsCons_head_tail t⟩)

theorem values_sum {M : Type*} [AddCommMonoid M] {k : ℕ} (f : Bits k → M) :
    ((vertices k).map f).sum = ∑ t, f t := by
  induction k with
  | zero =>
    rw [bitsSumZero]
    simp [vertices]
  | succ k ih =>
    simp only [vertices, List.map_append, List.sum_append, List.map_map, ih, bitsSumSucc]
    rfl

def rationalSign (b : ZMod 2) : ℚ := if b = 0 then 1 else -1

theorem cast_rationalSign (b : ZMod 2) : (rationalSign b : ℝ) = bitSign b := by
  by_cases h : b = 0 <;> simp [rationalSign, bitSign, h]

/-- Unnormalized coefficient computed by summing the signed entries as rationals. -/
def walsh {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℚ) (t : Bits k) : ℚ :=
  ((vertices k).map fun j =>
    rationalSign (∑ p, t p * j p) * rationalSign (s j) * x j).sum

theorem cast_walsh {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℚ) (t : Bits k) :
    (walsh s x t : ℝ) = signedWalsh s (fun j => (x j : ℝ)) t := by
  simp only [walsh, values_sum, Rat.cast_sum, Rat.cast_mul, cast_rationalSign,
    signedWalsh, character, dot]

/-- For width `2^(2n)`, the normalized Walsh factor is the exact rational `1/2^n`. -/
def normalizedEvenWalsh (n : ℕ) (s : Bits (2 * n) → ZMod 2) (x : Bits (2 * n) → ℚ)
    (t : Bits (2 * n)) : ℚ := walsh s x t / (2 : ℚ) ^ n

theorem cast_normalizedEvenWalsh (n : ℕ) (s : Bits (2 * n) → ZMod 2)
    (x : Bits (2 * n) → ℚ) (t : Bits (2 * n)) :
    (normalizedEvenWalsh n s x t : ℝ) = normalizedWalsh s (fun j => (x j : ℝ)) t := by
  have h : Real.sqrt ((2 : ℝ) ^ (2 * n)) = (2 : ℝ) ^ n := by
    rw [Nat.mul_comm 2 n, pow_mul, Real.sqrt_sq (by positivity)]
  simp only [normalizedEvenWalsh, Rat.cast_div, Rat.cast_pow, Rat.cast_ofNat, cast_walsh,
    normalizedWalsh, h]

def rowEnergy {k : ℕ} (x : Bits k → ℚ) : ℚ := ((vertices k).map fun j => x j ^ 2).sum

theorem cast_rowEnergy {k : ℕ} (x : Bits k → ℚ) :
    (rowEnergy x : ℝ) = energy (fun j => (x j : ℝ)) := by
  simp only [rowEnergy, values_sum, Rat.cast_sum, Rat.cast_pow, energy]

/-- Accept exactly when every squared unnormalized coefficient is at most `T` times
the input energy. Equality passes and the all-zero row needs no division. -/
def within {k : ℕ} (T : ℚ) (s : Bits k → ZMod 2) (x : Bits k → ℚ) : Bool :=
  let bound := T * rowEnergy x
  (vertices k).all fun t => decide (walsh s x t ^ 2 ≤ bound)

theorem within_iff {k : ℕ} (T : ℚ) (s : Bits k → ZMod 2) (x : Bits k → ℚ) :
    within T s x = true ↔ ∀ t, signedWalsh s (fun j => (x j : ℝ)) t ^ 2 ≤
      (T : ℝ) * energy (fun j => (x j : ℝ)) := by
  simp only [within, List.all_eq_true, decide_eq_true_eq, mem_vertices, forall_true_left,
    ← cast_walsh, ← cast_rowEnergy]
  constructor <;> intro h t <;> exact_mod_cast h t

/-- The executable test is equivalent to the paper's squared peak-to-RMS test on
the rational input, including the convention for a zero row. -/
theorem within_iff_crest {k : ℕ} (T : ℚ) (hT : 0 ≤ T) (s : Bits k → ZMod 2)
    (x : Bits k → ℚ) : within T s x = true ↔
      rowPeak (signedWalsh s (normalizedRow (fun j => (x j : ℝ)))) ^ 2 ≤ (T : ℝ) := by
  rw [within_iff]
  let y : Bits k → ℝ := fun j => (x j : ℝ)
  let z := signedWalsh s (normalizedRow y)
  change (∀ t, signedWalsh s y t ^ 2 ≤ (T : ℝ) * energy y) ↔ rowPeak z ^ 2 ≤ (T : ℝ)
  have hn : (∀ t, signedWalsh s y t ^ 2 ≤ (T : ℝ) * energy y) ↔ ∀ t, z t ^ 2 ≤ (T : ℝ) := by
    by_cases he : energy y = 0
    · have hy := (energy_eq_zero_iff y).mp he
      have hT' : (0 : ℝ) ≤ T := by exact_mod_cast hT
      simp [z, hy, signedWalsh, normalizedRow, energy, hT']
    · have hp := lt_of_le_of_ne (energy_nonneg y) (Ne.symm he)
      have hz (t : Bits k) : z t = signedWalsh s y t / Real.sqrt (energy y) :=
        signedWalsh_div s y _ t
      simp only [hz, div_pow, Real.sq_sqrt hp.le, div_le_iff₀ hp]
  rw [hn]
  constructor
  · intro h
    obtain ⟨t, ht⟩ := exists_abs_eq_rowPeak z
    simpa only [← ht, sq_abs] using h t
  · intro h t
    calc
      z t ^ 2 = |z t| ^ 2 := (sq_abs _).symm
      _ ≤ rowPeak z ^ 2 := pow_le_pow_left₀ (abs_nonneg _) (abs_le_rowPeak z t) _
      _ ≤ _ := h

end WalshSigns.ExactReplay
