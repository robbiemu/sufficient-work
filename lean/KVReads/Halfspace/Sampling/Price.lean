module

public import KVReads.Halfspace.Sampling.Geometry

/-! A single per-row reservation for the sampler, valid at every reached
node of an n-row history. The geometry price is accounted separately. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

open scoped BigOperators

variable {n m d B : ℕ}

/-- Width for a counter, a tuple index, or a bit-tape address. -/
def counterWidth (n : ℕ) : ℕ := (sampleSize+65) * (Nat.clog 2 n + 1)

/-- Quadratic schoolbook charge on words of that width. -/
def wordPrice (n : ℕ) : ℕ := (counterWidth n + 2)^2

/-- Per row, for one randomized round or one exhaustive tuple test. -/
def samplerRate (n : ℕ) : ℕ := 512 * (sampleSize+1) * wordPrice n

/-- Reserve all random attempts and one additional per-row price for
the expected remaining exhaustive work. -/
def writerRate (n geoRate : ℕ) : ℕ :=
  bitBudget n sampleSize + (roundCap n sampleSize + 1) * (samplerRate n + geoRate)

theorem roundCap_mono (h : m ≤ n) (s : ℕ) : roundCap m s ≤ roundCap n s :=
  Nat.mul_le_mul_left _ (Nat.clog_mono_right 2 h)

theorem bitBudget_mono (h : m ≤ n) (s : ℕ) : bitBudget m s ≤ bitBudget n s :=
  Nat.mul_le_mul (Nat.mul_le_mul_right _ (Nat.mul_le_mul_right _ (roundCap_mono h s)))
    (Nat.clog_mono_right 2 h)

/-- The expected price applies to the actual sampled keys in the checked plan.
Here both charged calls use the same rate, with a separate fee for geometry. -/
theorem expected_priced_draw_of_bound (K : Fin n → Geometry.Key d) (rows : Finset (Fin n))
    (hm : 0 < rows.card) (hd : d ≤ 128) (geoRate : ℕ) {N : ℕ} (hN : rows.card ≤ N) :
    let price := rows.card * (samplerRate N + geoRate)
    (𝔼 t, (drawBill K rows hm price price t : ℝ)) ≤
      ((writerRate N geoRate * rows.card : ℕ) : ℝ) := by
  let a := samplerRate N + geoRate
  refine (expected_drawBill_linear K rows hm hd a a).trans (Nat.cast_le.mpr ?_)
  calc
    _ ≤ bitBudget N sampleSize * rows.card +
        roundCap N sampleSize * (rows.card * a) + a * rows.card := by
      have h := hN
      exact Nat.add_le_add (Nat.add_le_add ((bitBudget_mono h _).trans
        (Nat.le_mul_of_pos_right _ hm)) (Nat.mul_le_mul_right _ (roundCap_mono h _)))
          (Nat.le_mul_of_pos_right _ hm)
    _ = _ := by unfold writerRate a; ring

def samplerConstant : ℕ :=
  112 * (sampleSize+1) * sampleSize +
    (4 * (sampleSize+1) + 1) * (512 * (sampleSize+1) * (sampleSize+67)^2 + 1)

def samplerExponent : ℕ := 3

/-- A constant times a cubic in the address length, times one plus the
geometry rate. The constants are independent of the number of rows. -/
theorem writerRate_le (geoRate : ℕ) (hn : n ≤ 2^B) :
    writerRate n geoRate ≤ samplerConstant * (B+1)^samplerExponent * (geoRate+1) := by
  have hw := (Nat.clog_le_iff_le_pow (by decide : 1 < 2)).mpr hn
  let s := sampleSize
  let A := 112 * (s+1) * s
  let C := 4 * (s+1) + 1
  let E := 512 * (s+1) * (s+67)^2
  have hbudget : bitBudget n s ≤ A * (B+1)^3 * (geoRate+1) := calc
    _ = A * (Nat.clog 2 n)^2 := by unfold bitBudget roundCap A; ring
    _ ≤ A * (B+1)^3 := Nat.mul_le_mul_left _ ((Nat.pow_le_pow_left (by omega :
      Nat.clog 2 n ≤ B+1) 2).trans (Nat.pow_le_pow_right (by omega) (by decide)))
    _ ≤ _ := Nat.le_mul_of_pos_right _ (by omega)
  have hround : roundCap n s + 1 ≤ C * (B+1) := by
    unfold roundCap C
    nlinarith only [Nat.mul_le_mul_left (4*(s+1)) hw]
  have hwidth : counterWidth n + 2 ≤ (s+67) * (B+1) := by
    change (s+65) * (Nat.clog 2 n + 1) + 2 ≤ _
    nlinarith only [Nat.mul_le_mul_left (s+65) hw]
  have hrate : samplerRate n + geoRate ≤ (E+1) * (B+1)^2 * (geoRate+1) := by
    have hbase : samplerRate n ≤ E * (B+1)^2 := calc
      _ ≤ 512 * (s+1) * ((s+67) * (B+1))^2 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hwidth _)
      _ = _ := by unfold E; ring
    have hg : geoRate ≤ (B+1)^2 * (geoRate+1) :=
      (Nat.le_succ _).trans (Nat.le_mul_of_pos_left _ (by positivity))
    exact (Nat.add_le_add (hbase.trans (Nat.le_mul_of_pos_right _ (by omega : 0 < geoRate + 1))) hg).trans_eq
      (by ring)
  calc
    _ ≤ A * (B+1)^3 * (geoRate+1) +
        (C * (B+1)) * ((E+1) * (B+1)^2 * (geoRate+1)) :=
      Nat.add_le_add hbudget (Nat.mul_le_mul hround hrate)
    _ = _ := by
      change _ = (A + C * (E+1)) * (B+1)^3 * (geoRate+1)
      ring

end KVReads.Halfspace.Sampling
