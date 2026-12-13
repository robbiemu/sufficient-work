module

public import KVReads.Li.Index.Block

/-!
# Operand and packet accounting around the integer call

Use the integer reader's fixed tariff for an aligned row. A rational
coordinate occupies two signed slots. The per-packet allowance reserves
256 operations per entry of a 129 by 129 array. This covers materializing
128 coordinates, clearing denominators, integer floor and modulus, and a
128-term rational dot even with a fresh product for each coordinate.
A signed operation costs 128 times the cube of the slot width, allowing
schoolbook products, divisions and Euclidean normalization.

The bounds below include the raw numerator and denominator *before*
normalization, and the operands of a merge in any order of summation.
The integer search has its own bit-work and transfer accounting.
-/

@[expose] public section

namespace KVReads.Li.Index

open Halfspace.Wire (fixedBits wordBits fixedCost margin)

variable {m b : ℕ} {q k : Fin 128 → ℚ}

/-- The addresses are local to the supplied block. -/
def frame (b m : ℕ) := packedWidth b m + m.size

theorem frame_le (b m : ℕ) : frame b m + 1 ≤ 1600 * (b + m.size + 1) :=
  packedWidth_le b m

theorem frame_layout (b m : ℕ) :
    let w := frame b m
    (2 * 128 + 16) * wordBits w ≤ fixedBits w ∧ 1024 ∣ fixedBits w ∧
    514*b+10 ≤ w ∧ 2*packedWidth b m + 7 + 3 ≤ wordBits w := by
  obtain ⟨hl, ha⟩ := Halfspace.Wire.fixed_layout (le_refl 128) (frame b m)
  refine ⟨hl, ha, ?_, ?_⟩ <;> unfold frame packedWidth baseWidth
  · omega
  · unfold wordBits margin
    omega

/-- Multiplying two source coordinates and forming the scaled key
numerator, before any common factors have been removed. -/
theorem raw_inputs (hq : Fits b q) (hk : Fits b k) (j : Fin 128) :
    ((q j).num * (k j).num).natAbs ≤ 2^(2*b) ∧ (q j).den * (k j).den ≤ 2^(2*b) ∧
    ((grid b:ℤ) * (k j).num).natAbs ≤ 2^(514*b+10) := by
  rw [Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_natCast, two_mul b, pow_add]
  refine ⟨Nat.mul_le_mul (hq j).1 (hk j).1, Nat.mul_le_mul (hq j).2 (hk j).2, ?_⟩
  refine (Nat.mul_le_mul_left (grid b) (hk j).1).trans_eq ?_
  rw [grid, ← pow_add, show 513*b+10+b = 514*b+10 by omega]

theorem partial_product (hq : Fits b q) (s : Finset (Fin 128)) :
    ∏ j ∈ s, (q j).den ≤ 2^(128*b) := by
  apply le_trans _ (denominator_le hq)
  exact Finset.prod_le_prod_of_subset_of_one_le (Finset.subset_univ s)
    (fun j _ _ => (q j).den_pos)

/-- The cross products in an addition of two partial sums. -/
theorem raw_add (hq : Fits b q) (hk : Fits b k) (s t : Finset (Fin 128)) :
    let x := ∑ j ∈ s, q j * k j
    let y := ∑ j ∈ t, q j * k j
    (x.num*y.den + y.num*x.den).natAbs ≤ 2^(514*b+8) ∧ x.den*y.den ≤ 2^(512*b) := by
  have hx := partial_bounds hq hk s
  have hy := partial_bounds hq hk t
  dsimp only
  constructor
  · apply (Int.natAbs_add_le _ _).trans
    simp only [Int.natAbs_mul, Int.natAbs_natCast]
    refine (Nat.add_le_add (Nat.mul_le_mul hx.1 hy.2) (Nat.mul_le_mul hy.1 hx.2)).trans_eq ?_
    rw [← Nat.mul_two, ← pow_add, ← pow_succ, show 258*b+7+256*b+1 = 514*b+8 by omega]
  · exact (Nat.mul_le_mul hx.2 hy.2).trans_eq (by rw [← pow_add, show 256*b+256*b = 512*b by omega])

/-- The hypotheses charged at the boundary with the integer reader.
Both the query and the addressed input row are the original rationals. -/
structure Operands (b m : ℕ) (q k : Fin 128 → ℚ) (peak : ℤ) (score : ℚ) : Prop where
  layout : (2*128+16) * wordBits (frame b m) ≤ fixedBits (frame b m)
  input : Fits b q ∧ Fits b k
  before : ∀ j, ((q j).num * (k j).num).natAbs ≤ 2^(2*b) ∧
    (q j).den * (k j).den ≤ 2^(2*b) ∧ ((grid b:ℤ) * (k j).num).natAbs ≤ 2^(514*b+10)
  products : ∀ s : Finset (Fin 128), ∏ j ∈ s, (q j).den ≤ 2^(128*b)
  sums : ∀ s t : Finset (Fin 128),
    let x := ∑ j ∈ s, q j * k j
    let y := ∑ j ∈ t, q j * k j
    (x.num*y.den + y.num*x.den).natAbs ≤ 2^(514*b+8) ∧ x.den*y.den ≤ 2^(512*b)
  modulus : stride b m < 2^packedWidth b m
  integer : |peak| < (2:ℤ)^(7 + packedWidth b m + packedWidth b m)
  rational : score.num.natAbs ≤ 2^(258*b+7) ∧ score.den ≤ 2^(256*b)
  room : 514*b+10 ≤ frame b m ∧
    2*packedWidth b m + 7 + 3 ≤ wordBits (frame b m)

theorem Recovered.operands {H : ℕ} {K : Fin m → Fin 128 → ℚ} {Q : Fin H → Fin 128 → ℚ}
    {r : Receipt m H} (ok : Recovered b K Q r) (hk : ∀ i, Fits b (K i))
    (hq : ∀ h, Fits b (Q h)) (h : Fin H) :
    Operands b m (Q h) (K (r.row h)) (r.integerPeak h) (r.peak h) := by
  have keyFit := hk (r.row h)
  have queryFit := hq h
  refine ⟨(frame_layout b m).1, ⟨queryFit, keyFit⟩, raw_inputs queryFit keyFit,
    partial_product queryFit, raw_add queryFit keyFit, ?_, ?_, ?_, (frame_layout b m).2.2⟩
  · exact Nat.pow_lt_pow_right (by decide) (by unfold packedWidth; omega)
  · rw [← ok.code h]
    exact Halfspace.dot_bound _ _ le_rfl (key_lt keyFit (r.row h)) (query_lt queryFit m)
  · rw [← ok.attained h]
    exact dot_bounds queryFit keyFit

private theorem extent {a w m : ℕ} (hm : m ≤ 2^w) (ha : 13 ≤ a) :
    m * (1024 * (w+a)) < 2^(2*(w+a)-2) := by
  have hw : w + a ≤ 2^(w+a) := Nat.lt_two_pow_self.le
  calc
    _ ≤ 2^w * (1024 * 2^(w+a)) := Nat.mul_le_mul hm (Nat.mul_le_mul_left 1024 hw)
    _ = 2^(w+(10+(w+a))) := by rw [pow_add 2 w (10+(w+a)), pow_add 2 10]; rfl
    _ < _ := Nat.pow_lt_pow_right (by decide) (by omega)

/-- Any source-row bit offset, even the one-past-end sentinel, fits in
one address slot with spare bits for the choice of array. -/
theorem source_extent (b m : ℕ) :
    m * fixedBits (frame b m) < 2^(wordBits (frame b m) - 2) := by
  let w := frame b m
  have hm : m ≤ 2^w := (Nat.lt_size_self m).le.trans
    (Nat.pow_le_pow_right (by decide) (by unfold w frame; omega))
  exact extent hm (by decide : 13 ≤ margin)

/-- The same aligned tariff pays each of the fixed number of records
added by the wrapper. This bound is used at exponents six and eight. -/
theorem packet_work {e : ℕ} (he : 3 ≤ e) (b m : ℕ) :
    fixedCost (frame b m) ≤ Halfspace.Wire.fixedConstant * (frame b m + 1)^e :=
  (Halfspace.Wire.fixedCost_le le_rfl).trans
    (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (Nat.succ_pos _) he))

end KVReads.Li.Index
