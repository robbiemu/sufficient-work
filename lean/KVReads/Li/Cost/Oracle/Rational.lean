module

public import KVReads.Li.Grid

/-!
# The two divisions on a directed endpoint

A bound on a reduced rational alone does not bound the cost of computing
it. We retain the unreduced products of each division. These are also the
products used to compare two rationals with positive denominators.
-/

@[expose] public section

namespace KVReads.Li.Cost.Oracle

variable {u v w : ℕ} {x y : ℚ}

/-- Inclusive magnitude exponents, with a separate sign and endpoint bit
provided by the signed packet layout. -/
structure Small (w : ℕ) (x : ℚ) : Prop where
  num : x.num.natAbs ≤ 2^w
  den : x.den ≤ 2^w

theorem Small.weaken (hx : Small u x) (hu : u ≤ w) : Small w x :=
  ⟨hx.num.trans (Nat.pow_le_pow_right (by decide) hu),
    hx.den.trans (Nat.pow_le_pow_right (by decide) hu)⟩

/-- Taking a common factor out of the numerator and denominator can only
reduce their sizes, including when the numerator is zero. -/
private theorem reduced {a d : ℤ} (hd : d ≠ 0) (hx : x = Rat.divInt a d)
    (ha : a.natAbs ≤ 2^w) (hb : d.natAbs ≤ 2^w) : Small w x := by
  obtain ⟨c, h₁, h₂⟩ := Rat.num_den_mk hd hx
  have hc : 0 < c.natAbs := Int.natAbs_pos.mpr (left_ne_zero_of_mul (h₂ ▸ hd))
  rw [h₁, Int.natAbs_mul] at ha
  rw [h₂, Int.natAbs_mul, Int.natAbs_natCast] at hb
  exact ⟨(Nat.le_mul_of_pos_left _ hc).trans ha, (Nat.le_mul_of_pos_left _ hc).trans hb⟩

theorem fraction {a d : ℕ} (hd : 0 < d) (ha : a ≤ 2^w) (hb : d ≤ 2^w) :
    Small w ((a:ℚ) / d) :=
  reduced (Int.ofNat_ne_zero.mpr hd.ne') (Rat.natCast_div_eq_divInt a d) ha hb

theorem dyadic {a : ℕ} (ha : a ≤ 2^w) (hu : u ≤ w) : Small w ((a:ℚ) / 2^u) := by
  simpa only [Nat.cast_pow, Nat.cast_ofNat] using
    fraction (by positivity) ha (Nat.pow_le_pow_right (by decide) hu)

structure Cross (w : ℕ) (x y : ℚ) : Prop where
  left : (x.num * y.den).natAbs ≤ 2^w
  right : (y.num * x.den).natAbs ≤ 2^w

theorem cross (hx : Small u x) (hy : Small v y) (hw : u + v ≤ w) : Cross w x y := by
  have h := Nat.pow_le_pow_right (by decide : 0 < 2) hw
  rw [pow_add] at h
  constructor
  · rw [Int.natAbs_mul, Int.natAbs_natCast]
    exact (Nat.mul_le_mul hx.num hy.den).trans h
  · rw [Int.natAbs_mul, Int.natAbs_natCast, Nat.mul_comm]
    exact (Nat.mul_le_mul hx.den hy.num).trans h

structure Division (w : ℕ) (x y : ℚ) : Prop extends Cross w x y where
  positive : 0 < y
  quotient : Small w (x / y)

theorem divide (hx : Small u x) (hy : Small v y) (hpos : 0 < y) (hw : u + v ≤ w) :
    Division w x y := by
  have c := cross hx hy hw
  have hd : (x.den:ℤ) * y.num ≠ 0 :=
    mul_ne_zero (Int.ofNat_ne_zero.mpr x.den_ne_zero) (Rat.num_ne_zero.mpr hpos.ne')
  refine ⟨c, hpos, reduced hd (Rat.div_def' x y) c.left ?_⟩
  rw [mul_comm]
  exact c.right

/-- The intermediate after the threshold division is stored and reused
as the numerator of the cap division. -/
structure Endpoint (w : ℕ) (x t c : ℚ) : Prop where
  original : Small w x
  first : Division w x t
  second : Division w (x / t) c

theorem endpoint {t c : ℚ} {s : ℕ}
    (hx : Small u x) (ht : Small v t) (hc : Small s c)
    (hp : 0 < t) (hq : 0 < c) (hw : u + v + s ≤ w) : Endpoint w x t c := by
  have h := divide hx ht hp le_rfl
  exact ⟨hx.weaken (by omega), divide hx ht hp (by omega), divide h.quotient hc hq hw⟩

end KVReads.Li.Cost.Oracle
