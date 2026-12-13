module

public import KVReads.Li.Index.Encoding

/-!
# Recovering the original address

The correction is small compared with the gap between neighboring integer
dots. Its bottom digit is the row address itself. Euclidean remainder
recovers this digit regardless of the sign of the dot.
-/

@[expose] public section

namespace KVReads.Li.Index

variable {b m : ℕ} {q k k' : Fin 128 → ℚ}

def correction (b : ℕ) (i : Fin m) (q k : Fin 128 → ℚ) : ℤ :=
  stride b m * (rounded b k 0 + i.val * cleared q 0) + i.val

theorem tag_identity (b : ℕ) (i : Fin m) (q k : Fin 128 → ℚ) :
    Halfspace.dot (query b m q) (key b i k) =
      (stride b m:ℤ)^2 * Halfspace.dot (cleared q) (rounded b k) + correction b i q k := by
  have h (j : Fin 128) : query b m q j * key b i k j =
      (stride b m:ℤ)^2 * (cleared q j * rounded b k j) +
        if j = 0 then correction b i q k else 0 := by
    by_cases e : j = 0
    · subst j
      simp only [query, key, tagged, ite_true, correction, Nat.cast_one]
      ring
    · simp only [query, key, tagged, ite_eq_right e, add_zero]
      ring
  simp only [Halfspace.dot, h, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [Finset.sum_ite_eq', ite_eq_left (Finset.mem_univ _)]

private theorem radix_estimate {x p : ℤ} (hx : 1 ≤ x) (hp : p = 16*x^2) :
    4 * (p*(x + x*x) + x) < p^2 := by
  have h₁ : x^3 ≤ x^4 := pow_le_pow_right₀ hx (by decide)
  have h₂ : x ≤ x^4 := by simpa only [pow_one] using pow_le_pow_right₀ hx (by decide : 1 ≤ 4)
  rw [hp]
  nlinarith only [h₁, h₂, show 0 < x^4 by positivity]

theorem correction_bound (hq : Fits b q) (hk : Fits b k) (i : Fin m) :
    4 * |correction b i q k| < (stride b m:ℤ)^2 := by
  let x := (2:ℤ)^baseWidth b m
  let p := (stride b m:ℤ)
  have hp : p = 16*x^2 := by
    unfold p x stride
    push_cast
    rw [pow_add, mul_comm 2 (baseWidth b m), pow_mul]
    ring
  have ha : |rounded b k 0| ≤ x := by
    rw [← Int.natCast_natAbs]
    unfold x
    exact_mod_cast (rounded_lt hk m 0).le
  have hf : |cleared q 0| ≤ x := by
    rw [← Int.natCast_natAbs]
    unfold x
    exact_mod_cast (cleared_lt hq m 0).le
  have hi : (i.val:ℤ) ≤ x := by unfold x; exact_mod_cast (i.isLt.trans (block_lt b m)).le
  have hc : |rounded b k 0 + (i.val:ℤ) * cleared q 0| ≤ x + x*x := by
    apply (abs_add_le _ _).trans
    rw [abs_mul, abs_of_nonneg (Int.natCast_nonneg _)]
    exact add_le_add ha (mul_le_mul hi hf (abs_nonneg _) (by unfold x; positivity))
  refine lt_of_le_of_lt ?_ (radix_estimate (by unfold x; exact one_le_pow₀ (by decide)) hp)
  apply mul_le_mul_of_nonneg_left _ (by decide)
  rw [correction]
  apply (abs_add_le _ _).trans
  rw [abs_mul, abs_of_nonneg (Int.natCast_nonneg _), abs_of_nonneg (Int.natCast_nonneg _)]
  exact add_le_add (mul_le_mul_of_nonneg_left hc (Int.natCast_nonneg _)) hi

private theorem strict_after_correction {u v r s p : ℤ} (hu : u < v)
    (hr : 4*|r| < p^2) (hs : 4*|s| < p^2) : p^2*u+r < p^2*v+s := by
  have h := mul_le_mul_of_nonneg_left (Int.add_one_le_iff.mpr hu) (sq_nonneg p)
  linarith only [h, hr, hs, le_abs_self r, neg_le_abs s, sq_nonneg p]

theorem tagged_strict (hq : Fits b q) (hk : Fits b k) (hk' : Fits b k')
    (i i' : Fin m) (lt : dot q k < dot q k') :
    Halfspace.dot (query b m q) (key b i k) < Halfspace.dot (query b m q) (key b i' k') := by
  rw [tag_identity, tag_identity]
  exact strict_after_correction (rounded_strict hq hk hk' lt)
    (correction_bound hq hk i) (correction_bound hq hk' i')

theorem tag_remainder (b : ℕ) (i : Fin m) (q k : Fin 128 → ℚ) :
    Halfspace.dot (query b m q) (key b i k) % stride b m = i.val := by
  have h (p u v : ℤ) : (p^2*u + (p*v + i.val)) % p = (i.val:ℤ) % p := by
    rw [show p^2*u + (p*v + i.val) = i.val + (p*u+v)*p by ring, Int.add_mul_emod_self_right]
  rw [tag_identity, correction, h]
  exact Int.emod_eq_of_lt (Int.natCast_nonneg _)
    (by exact_mod_cast i.isLt.trans (block_lt_stride b m))

/-- A checked array index. The guard never fails on an attained peak. -/
def decode (b : ℕ) (hm : 0 < m) (peak : ℤ) : Fin m :=
  let r := (peak % stride b m).toNat
  if h : r < m then ⟨r, h⟩ else ⟨0, hm⟩

theorem decode_tagged (b : ℕ) (hm : 0 < m) (i : Fin m) (q k : Fin 128 → ℚ) :
    decode b hm (Halfspace.dot (query b m q) (key b i k)) = i := by
  simp only [decode, tag_remainder, Int.toNat_natCast, dite_eq_left i.isLt]

end KVReads.Li.Index
