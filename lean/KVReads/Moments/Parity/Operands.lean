module

public import KVReads.Moments.Parity.History
public import Mathlib.Analysis.InnerProductSpace.PiL2

/-! Finite BF16 operands for the width-128 construction. The scaled dot product is exact real. -/

@[expose] public section

namespace KVReads.Moments.Parity

open scoped BigOperators

/-- A finite BF16 bit pattern has a sign bit, an eight-bit exponent below 255,
and a seven-bit fraction. The exponent bias is 127. -/
structure FiniteBF16 where
  negative : Bool
  biasedExponent : Fin 255
  fraction : Fin 128
  deriving DecidableEq

def FiniteBF16.toRat (x : FiniteBF16) : ℚ :=
  (if x.negative then -1 else 1) *
    if x.biasedExponent = 0 then (x.fraction : ℕ) * (2 : ℚ) ^ (-133 : ℤ)
    else (128 + (x.fraction : ℕ)) * (2 : ℚ) ^ ((x.biasedExponent : ℕ) - (134 : ℤ))

/-- Encode the small integer operands directly into sign, exponent, and fraction fields. -/
def FiniteBF16.encodeSmall (z : ℤ) : FiniteBF16 :=
  let n := z.natAbs
  let e := n.log2
  let bias := if n = 0 then 0 else 127 + e
  ⟨decide (z < 0), ⟨min bias 254, (min_le_right _ _).trans_lt (by decide)⟩,
    ⟨(n * 128 / 2^e - 128) % 128, Nat.mod_lt _ (by decide)⟩⟩

theorem FiniteBF16.encodeSmall_exact {z : ℤ} (hz : |z| ≤ 16) :
    (encodeSmall z).toRat = (z : ℚ) := by
  obtain ⟨hlo, hhi⟩ := abs_le.mp hz
  interval_cases z <;> decide +kernel

abbrev Coordinate := Fin 128
abbrev Vector := EuclideanSpace ℝ Coordinate

/-- Put the operand in the first coordinate; the other 127 coordinates are zero. -/
def axisInteger (z : ℤ) (c : Coordinate) : ℤ := if c = 0 then z else 0

def queryBF16 (c : Coordinate) : FiniteBF16 := .encodeSmall (axisInteger 16 c)

def keyBF16 {r : ℕ} (i : Row r) (c : Coordinate) : FiniteBF16 :=
  .encodeSmall (axisInteger (keyInteger i) c)

def valueBF16 {r : ℕ} (negative : Bool) (i : Row r) (c : Coordinate) : FiniteBF16 :=
  .encodeSmall (axisInteger (if negative then -valueInteger i else valueInteger i) c)

/-- The two pages share every key row and differ by the sign of every value row. -/
structure PageOperands (r : ℕ) where
  key : Row r → Coordinate → FiniteBF16
  value : Row r → Coordinate → FiniteBF16

def pageOperands (r : ℕ) (negative : Bool) : PageOperands r :=
  ⟨keyBF16, valueBF16 negative⟩

theorem bf16_operand_multisets (r : ℕ) :
    Finset.univ.val.map (pageOperands r true).key = Finset.univ.val.map (pageOperands r false).key ∧
    Finset.univ.val.map (pageOperands r true).value = Finset.univ.val.map (pageOperands r false).value := by
  refine ⟨rfl, ?_⟩
  let encode (z : ℤ) (c : Coordinate) := FiniteBF16.encodeSmall (axisInteger z c)
  have heq := congrArg (Multiset.map encode) (opposite_integer_values r)
  simp only [Multiset.map_map, Function.comp_def] at heq
  exact heq

theorem key_bound {r : ℕ} (hr : r ≤ 6) (i : Row r) : |keyInteger i| ≤ 7 := by
  obtain ⟨hl, hu⟩ := keyInteger_bounds i
  exact abs_le.mpr (by constructor <;> omega)

private theorem axisInteger_bound {z : ℤ} (hz : |z| ≤ 16) (c : Coordinate) :
    |axisInteger z c| ≤ 16 := by
  by_cases hc : c = 0 <;> simp [axisInteger, hc, hz]

theorem query_exact (c : Coordinate) : (queryBF16 c).toRat = (axisInteger 16 c : ℚ) :=
  FiniteBF16.encodeSmall_exact (axisInteger_bound (by norm_num) c)

theorem key_exact {r : ℕ} (hr : r ≤ 6) (i : Row r) (c : Coordinate) :
    (keyBF16 i c).toRat = (axisInteger (keyInteger i) c : ℚ) :=
  FiniteBF16.encodeSmall_exact (axisInteger_bound ((key_bound hr i).trans (by norm_num)) c)

theorem value_exact {r : ℕ} (negative : Bool) (i : Row r) (c : Coordinate) :
    (valueBF16 negative i c).toRat =
      (axisInteger (if negative then -valueInteger i else valueInteger i) c : ℚ) := by
  apply FiniteBF16.encodeSmall_exact
  apply axisInteger_bound
  rcases valueInteger_cases i with hi | hi <;> cases negative <;> norm_num [hi]

noncomputable section

def firstDirection : Vector := EuclideanSpace.single 0 1

theorem norm_firstDirection : ‖firstDirection‖ = 1 := by
  rw [firstDirection, PiLp.norm_single, norm_one]

def decodeVector (x : Coordinate → FiniteBF16) : Vector := WithLp.toLp 2 fun c ↦ ((x c).toRat : ℝ)

def scaledDot (q k : Coordinate → FiniteBF16) : ℝ :=
  (∑ c, decodeVector q c * decodeVector k c) / Real.sqrt 128

theorem query_scale : (16 : ℝ) / Real.sqrt 128 = Real.sqrt 2 := by
  rw [div_eq_iff (Real.sqrt_pos.2 (by norm_num)).ne',
    show (128 : ℝ) = 2 * 64 by norm_num, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2),
    ← mul_assoc, Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  norm_num

theorem scaledDot_eq {r : ℕ} (hr : r ≤ 6) (i : Row r) :
    scaledDot queryBF16 (keyBF16 i) = (keyInteger i : ℝ) * Real.sqrt 2 := by
  have dot : (∑ c, decodeVector queryBF16 c * decodeVector (keyBF16 i) c) =
      16 * (keyInteger i : ℝ) := by
    unfold decodeVector
    simp only [query_exact, key_exact hr, Rat.cast_intCast]
    rw [Finset.sum_eq_single (0 : Coordinate)]
    · norm_num [axisInteger]
    · intro c _ hc
      simp [axisInteger, hc]
    · simp
  unfold scaledDot
  rw [dot, ← query_scale]
  ring

private theorem axisInteger_cast (z : ℤ) :
    WithLp.toLp 2 (fun c ↦ (axisInteger z c : ℝ)) = (z : ℝ) • firstDirection := by
  apply PiLp.ext
  intro c
  by_cases hc : c = 0
  · subst c
    simp [axisInteger, firstDirection]
  · simp [axisInteger, firstDirection, hc]

/-- The mathematical history realized by the BF16 query, keys, and either page of values. -/
def bf16History (r : ℕ) := history r (Real.sqrt 2) (Real.sqrt_nonneg _) firstDirection

theorem bf16_score {r : ℕ} (hr : r ≤ 6) (i : Row r) :
    scaledDot queryBF16 (keyBF16 i) = ((bf16History r).score i : ℝ) :=
  scaledDot_eq hr i

theorem bf16_value {r : ℕ} (negative : Bool) (i : Row r) :
    decodeVector (valueBF16 negative i) =
      (if negative then (bf16History r).opposite.value i else (bf16History r).value i) := by
  have hd : decodeVector (valueBF16 negative i) =
      WithLp.toLp 2 (fun c ↦ (axisInteger (if negative then -valueInteger i else valueInteger i) c : ℝ)) := by
    apply PiLp.ext
    intro c
    simp [decodeVector, value_exact]
  rw [hd, axisInteger_cast]
  cases negative <;> simp [bf16History, history, History.opposite]

end
end KVReads.Moments.Parity
