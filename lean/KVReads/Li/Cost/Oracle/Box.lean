module

public import KVReads.Li.Cost.Oracle.Rational

/-!
# Operand widths of the live box program

Write `u` for the input allowance before the sampler's factor 4096,
`l` for the current prefix length and `w` for the retry-dependent width.
Both endpoints share one `Weight.run`. We charge its own meter in addition
to the surrounding fixed records. There is no bound of one on the box
after dividing by the threshold and cap.
-/

@[expose] public section

namespace KVReads.Li.Cost.Oracle

variable {a : Level} {δ c : ℚ} {b p l u w : ℕ}

private theorem threshold (ha : a.Valid) (hs : a.s ≤ 2^u) (hk : a.k ≤ 2^u) (hp : p ≤ u) :
    2^p * a.k ≤ 2^(2*u) ∧ Small (2*u) (a.threshold p) := by
  have hd : 2^p * a.k ≤ 2^(2*u) := by
    rw [two_mul, pow_add]
    exact Nat.mul_le_mul (Nat.pow_le_pow_right (by decide) hp) hk
  have pos : 0 < 2^p * a.k := Nat.mul_pos (by positivity) ha.2
  refine ⟨hd, ?_⟩
  simpa only [Level.threshold, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat] using
    fraction pos (hs.trans (Nat.pow_le_pow_right (by decide) (by omega))) hd

private theorem directed (hδ : 0 ≤ δ) (d : ℕ) :
    Weight.lower δ d + 2 ≤ 2^(d+2) ∧
      Small (d+2) (Weight.interval δ d).1 ∧ Small (d+2) (Weight.interval δ d).2 := by
  have hl := Weight.lower_le hδ d
  have hu : Weight.lower δ d + 2 ≤ 2^(d+2) := by
    rw [pow_add]
    have : 0 < 2^d := by positivity
    omega
  refine ⟨hu, dyadic (by omega) (by omega), ?_⟩
  simpa only [Weight.interval, Nat.cast_add, Nat.cast_ofNat] using
    dyadic (u := d) hu (by omega)

/-- The scales `2^p`, `2^l` and `2^digits` can each be built by placing
a one in a zeroed word. The endpoint fields contain both products before
and the quotient after normalization, separately for each division. -/
structure BoxWork (δ : ℚ) (a : Level) (c : ℚ) (p l w : ℕ) : Prop where
  scales : p ≤ w ∧ l ≤ w ∧ Grid.digits p l a ≤ w
  powers : ∀ i ≤ Grid.digits p l a, 2^i ≤ (2:ℕ)^w
  level : a.s ≤ 2^w ∧ a.k ≤ 2^w ∧ 2^p * a.k ≤ 2^w
  divisors : Small w (a.threshold p) ∧ Small w c
  frame : Weight.frame δ (Grid.digits p l a) ≤ 3*w
  evaluator : (Weight.run δ (Grid.digits p l a)).2 ≤ 1024 * (3*w+1)^6
  upper : Weight.lower δ (Grid.digits p l a) + 2 ≤ 2^w
  lo : Endpoint w (Weight.interval δ (Grid.digits p l a)).1 (a.threshold p) c
  hi : Endpoint w (Weight.interval δ (Grid.digits p l a)).2 (a.threshold p) c

theorem box_work (hδ : 0 ≤ δ) (hn : δ.num.natAbs ≤ 2^(514*b+8)) (hd : δ.den ≤ 2^(512*b))
    (ha : a.Valid) (hs : a.s ≤ 2^u) (hk : a.k ≤ 2^u) (hc : Small p c) (hpos : 0 < c)
    (hb : b ≤ u) (hp : p ≤ u) (hw : l + 4096*u + 24 ≤ w) :
    BoxWork δ a c p l w := by
  let d := Grid.digits p l a
  have hsize := Weight.size_of_bound hk
  have hdigits : d ≤ l + 3*u + 2 := by unfold d Grid.digits; omega
  have hframe : Weight.frame δ d ≤ 3*w :=
    (Weight.frame_bound hn hd d).trans (by omega)
  obtain ⟨hm,ht⟩ := threshold ha hs hk hp
  obtain ⟨hu,h₁,h₂⟩ := directed hδ d
  have hpow : ∀ i ≤ w, 2^i ≤ (2:ℕ)^w :=
    fun _ hi => Nat.pow_le_pow_right (by decide) hi
  have room : d + 2 + 2*u + p ≤ w := by omega
  have htpos := Level.positive ha p
  refine ⟨⟨by omega, by omega, show d ≤ w by omega⟩,
    fun i hi => hpow i (hi.trans (show d ≤ w by omega)),
    ⟨hs.trans (hpow u (by omega)), hk.trans (hpow u (by omega)), hm.trans (hpow _ (by omega))⟩,
    ⟨ht.weaken (by omega), hc.weaken (by omega)⟩, hframe, Weight.polynomial_fee hframe,
    hu.trans (hpow _ (by omega)), endpoint h₁ ht hc htpos hpos room,
    endpoint h₂ ht hc htpos hpos room⟩

theorem BoxWork.ends (ok : BoxWork δ a c p l w) :
    Small w (Grid.box δ a c p l).1 ∧ Small w (Grid.box δ a c p l).2 :=
  ⟨ok.lo.second.quotient, ok.hi.second.quotient⟩

end KVReads.Li.Cost.Oracle
