module

public import WalshSigns.Research.CirculantFourier
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Orthogonality and entry deviation for the signed Fourier endpoint construction. -/

@[expose] public section
noncomputable section
namespace WalshSigns.Circulant

open Finset Matrix ComplexConjugate

variable {d : ℕ} [NeZero d] (χ : Character d)

/-- The signed height is zero at the real modes. -/
def endpoints (v : ZMod d → ℂ) (r t : ZMod d → ℝ) (k : ZMod d) : ℂ :=
  v k * ⟨r k, t k⟩

/-- Pair symmetry and the circle equation suffice for *any* choice of endpoint signs. -/
theorem endpoints_gram {v : ZMod d → ℂ} {r t : ZMod d → ℝ}
    (hphase : ∀ k, v k * conj (v k) = 1) (hpair : ∀ k, v (-k) = conj (v k))
    (hr : ∀ k, r (-k) = r k) (ht : ∀ k, t (-k) = -t k)
    (hc : ∀ k, r k ^ 2 + t k ^ 2 = 1) :
    let Q := circulant (kernel χ (endpoints v r t))
    Qᵀ * Q = 1 := by
  apply gram
  · intro k
    rw [endpoints, endpoints, hpair, hr, ht, map_mul]
    rfl
  · intro k
    have h : (⟨r k, t k⟩ : ℂ) * conj (⟨r k, t k⟩ : ℂ) = 1 := by
      rw [Complex.mul_conj, Complex.normSq_apply]
      simpa only [sq, Complex.ofReal_one] using congrArg Complex.ofReal (hc k)
    rw [endpoints, map_mul, mul_mul_mul_comm, hphase, h, one_mul]

/-- Unit phase of the supplied Fourier multiplier. -/
def phase (f : ZMod d → ℂ) (k : ZMod d) : ℂ := f k / (‖f k‖ : ℂ)

/-- Set the radius to one at the self-conjugate frequencies. -/
def radius (f : ZMod d → ℂ) (c : ℝ) (k : ZMod d) : ℝ :=
  if -k = k then 1 else ‖f k‖ / c

/-- The signed imaginary coordinate in the local phase frame. -/
def height (r s : ZMod d → ℝ) (k : ZMod d) : ℝ :=
  s k * Real.sqrt (1 - r k ^ 2)

/-- Orthogonalization by the signed endpoint choice in the negative-exponent DFT convention. -/
def liftColumn (a s : ZMod d → ℝ) (c : ℝ) : ZMod d → ℝ :=
  let f := spectrum χ a
  let r := radius f c
  kernel χ (endpoints (phase f) r (height r s))

/-- Any nonvanishing real-input spectrum has an exactly orthogonal endpoint lift.
Here `c` is the common upper bound on the radii. The odd orientation is zero on
the self-conjugate frequencies and a sign at every other frequency. -/
theorem lift_gram {a s : ZMod d → ℝ} {c : ℝ} (hc : 0 < c)
    (hn : ∀ k, spectrum χ a k ≠ 0) (hb : ∀ k, ‖spectrum χ a k‖ ≤ c)
    (ho : ∀ k, s (-k) = -s k) (hs : ∀ k, -k ≠ k → s k ^ 2 = 1) :
    (circulant (liftColumn χ a s c))ᵀ * circulant (liftColumn χ a s c) = 1 := by
  let f := spectrum χ a
  let r := radius f c
  have hr (k : ZMod d) : r (-k) = r k := by
    simp only [r, f, radius, neg_neg, spectrum_pair, Complex.norm_conj]
    simp only [eq_comm (a := k)]
  apply endpoints_gram (v := phase f) (r := r) (t := height r s)
  · intro k
    have h : (‖f k‖ : ℂ) ≠ 0 :=
      Complex.ofReal_ne_zero.mpr (norm_ne_zero_iff.mpr (hn k))
    rw [phase, map_div₀, Complex.conj_ofReal, div_mul_div_comm, Complex.mul_conj,
      Complex.normSq_eq_norm_sq, Complex.ofReal_pow, sq, div_self (mul_ne_zero h h)]
  · intro k
    simp only [phase, f, spectrum_pair, Complex.norm_conj, map_div₀, Complex.conj_ofReal]
  · exact hr
  · intro k
    rw [height, height, ho, hr, neg_mul]
  · intro k
    by_cases he : -k = k
    · simp [height, r, radius, he]
    · have hp : 0 ≤ r k := by
        simp only [r, radius, ite_eq_right he]
        exact div_nonneg (norm_nonneg _) hc.le
      have hle : r k ≤ 1 := by
        simp only [r, radius, ite_eq_right he]
        exact (div_le_one hc).mpr (hb k)
      have hsq : r k ^ 2 ≤ 1 := by simpa using pow_le_pow_left₀ hp hle 2
      rw [height, mul_pow, hs k he, one_mul, Real.sq_sqrt (sub_nonneg.mpr hsq)]
      ring

omit [NeZero d] in
private theorem char_norm (x : ZMod d) : ‖χ.val x‖ = 1 := by
  have h : χ.val x * conj (χ.val x) = 1 := by
    rw [← χ.neg, ← χ.add, add_neg_cancel, χ.zero]
  have he : ‖χ.val x‖ * ‖χ.val x‖ = 1 := by
    simpa only [norm_mul, Complex.norm_conj, norm_one] using congrArg norm h
  nlinarith [norm_nonneg (χ.val x)]

private theorem self_count :
    #{k : ZMod d | -k = k} ≤ 2 := by
  let S : Finset (ZMod d) := {0, ((d / 2 : ℕ) : ZMod d)}
  have h : ({k : ZMod d | -k = k} : Finset (ZMod d)) ⊆ S := by
    intro k hk
    obtain ⟨_, he⟩ := mem_filter.mp hk
    simp only [S, mem_insert, mem_singleton]
    by_cases hz : k = 0
    · exact Or.inl hz
    right
    have : NeZero k := ⟨hz⟩
    have hval := ZMod.val_neg_of_ne_zero k
    rw [he] at hval
    have hhalf : d / 2 = k.val := by omega
    rw [hhalf, ZMod.natCast_zmod_val]
  apply (card_le_card h).trans
  simpa only [card_singleton] using
    card_insert_le (0 : ZMod d) {((d / 2 : ℕ) : ZMod d)}

/-- Contribution that moves real modes to their signs. -/
def realPartFix (f : ZMod d → ℂ) (c : ℝ) (k : ZMod d) : ℂ :=
  if -k = k then phase f k * (1 - (‖f k‖ : ℂ) / c) else 0

/-- Contribution perpendicular to the original phase at each frequency. -/
def lateral (f : ZMod d → ℂ) (s : ZMod d → ℝ) (c : ℝ) (k : ZMod d) : ℂ :=
  phase f k * ⟨0, height (radius f c) s k⟩

omit [NeZero d] in
private theorem split_mode {f : ZMod d → ℂ} (s : ZMod d → ℝ) (c : ℝ)
    (hn : ∀ k, f k ≠ 0) (k : ZMod d) :
    endpoints (phase f) (radius f c) (height (radius f c) s) k =
    f k / c + realPartFix f c k + lateral f s c k := by
  let t := height (radius f c) s k
  have h : phase f k * ((‖f k‖ : ℂ) / c) = f k / c := by
    rw [phase, ← mul_div_assoc, div_mul_cancel₀ _ (Complex.ofReal_ne_zero.mpr
      (norm_ne_zero_iff.mpr (hn k)))]
  have hs : (⟨radius f c k, t⟩ : ℂ) = (radius f c k : ℂ) + (⟨0, t⟩ : ℂ) := by
    apply Complex.ext <;> simp
  change phase f k * (⟨radius f c k, t⟩ : ℂ) = _ + _ + phase f k * (⟨0, t⟩ : ℂ)
  rw [hs, mul_add, ← h]
  by_cases hr : -k = k
  · simp only [realPartFix, radius, hr, ite_true, Complex.ofReal_one]
    ring
  · simp [realPartFix, radius, hr]

private theorem split_entry {a : ZMod d → ℝ} (s : ZMod d → ℝ) (c : ℝ)
    (hn : ∀ k, spectrum χ a k ≠ 0) (j : ZMod d) :
    liftColumn χ a s c j = a j / c + kernel χ (realPartFix (spectrum χ a) c) j +
      kernel χ (lateral (spectrum χ a) s c) j := by
  have base : (synth χ (spectrum χ a) j).re = a j := congrFun (kernel_spectrum χ a) j
  have hd : liftColumn χ a s c j =
      (synth χ (spectrum χ a) j / (c : ℂ) +
       synth χ (realPartFix (spectrum χ a) c) j +
       synth χ (lateral (spectrum χ a) s c) j).re := by
    simp only [liftColumn, kernel, synth, split_mode s c hn, mul_add, sum_add_distrib,
      div_eq_mul_inv, ← mul_assoc, ← sum_mul]
  rw [hd, Complex.add_re, Complex.add_re, Complex.div_ofReal_re, base]
  rfl

private theorem fix_bound {f : ZMod d → ℂ} {e : ℝ} (he : 0 ≤ e)
    (hn : ∀ k, f k ≠ 0) (hb : ∀ k, |‖f k‖ - 1| ≤ e) (j : ZMod d) :
    |kernel χ (realPartFix f (1 + e)) j| ≤ 4 * e / ((1 + e) * d) := by
  let S : Finset (ZMod d) := {k : ZMod d | -k = k}
  have hpos : 0 < (d : ℝ) := Nat.cast_pos.mpr (NeZero.pos d)
  have hc : 0 < 1 + e := by linarith
  have hmode (k : ZMod d) :
      ‖χ.val (k * j) * realPartFix f (1 + e) k‖ ≤
        if -k = k then 2 * e / (1 + e) else 0 := by
    rw [norm_mul, char_norm, one_mul]
    by_cases hk : -k = k
    · have hp : ‖phase f k‖ = 1 := by
        rw [phase, norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (norm_nonneg _),
          div_self (norm_ne_zero_iff.mpr (hn k))]
      simp only [realPartFix, hk, ite_true, norm_mul, hp, one_mul]
      have heq : 1 - (‖f k‖ : ℂ) / ↑(1 + e) = ↑(1 - ‖f k‖ / (1 + e) : ℝ) := by
        rw [Complex.ofReal_sub, Complex.ofReal_div, Complex.ofReal_one]
      have hid : 1 - ‖f k‖ / (1 + e) = (1 + e - ‖f k‖) / (1 + e) := by
        rw [sub_div, div_self hc.ne']
      rw [heq, Complex.norm_real, Real.norm_eq_abs, hid, abs_div, abs_of_pos hc]
      apply div_le_div_of_nonneg_right _ hc.le
      obtain ⟨hl, hh⟩ := abs_le.mp (hb k)
      rw [abs_le]
      constructor <;> linarith
    · simp [realPartFix, hk]
  apply (Complex.abs_re_le_norm _).trans
  rw [synth, norm_mul, norm_inv, Complex.norm_natCast]
  have hs : (#S : ℝ) ≤ 2 := by exact_mod_cast (self_count (d := d))
  have hsum := norm_sum_le_of_le univ (fun k _ => hmode k)
  rw [← sum_filter, sum_const, nsmul_eq_mul] at hsum
  apply (mul_le_mul_of_nonneg_left hsum (inv_nonneg.mpr hpos.le)).trans
  have hmul := mul_le_mul_of_nonneg_right hs
    (div_nonneg (mul_nonneg (show (0 : ℝ) ≤ 2 by norm_num) he) hc.le)
  apply (mul_le_mul_of_nonneg_left hmul (inv_nonneg.mpr hpos.le)).trans
  apply le_of_eq
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

/-- Entry deviation of the orthogonal lift. The premise on `lateral` is the
discrepancy task. The real-mode contribution and the shrinkage are explicit. -/
theorem lift_bound {a s : ZMod d → ℝ} {e B : ℝ} (he : 0 ≤ e)
    (hn : ∀ k, spectrum χ a k ≠ 0) (hb : ∀ k, |‖spectrum χ a k‖ - 1| ≤ e)
    (hdisc : ∀ j, |kernel χ (lateral (spectrum χ a) s (1 + e)) j| ≤ B)
    (j : ZMod d) :
    |liftColumn χ a s (1 + e) j - a j| ≤
      |a j| * e / (1 + e) + 4 * e / ((1 + e) * d) + B := by
  have hc : 0 < 1 + e := by linarith
  have h : |a j / (1 + e) - a j| = |a j| * e / (1 + e) := by
    have hi : a j / (1 + e) - a j = -(a j * e) / (1 + e) := by
      rw [div_sub' hc.ne']
      ring
    rw [hi, abs_div, abs_neg, abs_mul, abs_of_nonneg he, abs_of_pos hc]
  rw [split_entry χ s (1 + e) hn j, add_sub_right_comm, add_sub_right_comm]
  apply (abs_add_le _ _).trans
  exact add_le_add ((abs_add_le _ _).trans (add_le_add (le_of_eq h)
    (fix_bound χ he hn hb j))) (hdisc j)

/-- For the standard DFT, a bounded lateral correction gives both conclusions
at once. The input is the normalized first column, including its scale. -/
theorem endpoint_certificate {a s : ZMod d → ℝ} {e B : ℝ}
    (he : 0 ≤ e) (he' : e < 1)
    (hb : ∀ k, |‖spectrum (standard d) a k‖ - 1| ≤ e)
    (ho : ∀ k, s (-k) = -s k) (hs : ∀ k, -k ≠ k → s k ^ 2 = 1)
    (hdisc : ∀ j, |kernel (standard d)
      (lateral (spectrum (standard d) a) s (1 + e)) j| ≤ B) :
    let Q := circulant (liftColumn (standard d) a s (1 + e))
    Qᵀ * Q = 1 ∧ ∀ i j, |Q i j - a (i - j)| ≤
      |a (i - j)| * e / (1 + e) + 4 * e / ((1 + e) * d) + B := by
  have hn (k : ZMod d) : spectrum (standard d) a k ≠ 0 := by
    apply norm_pos_iff.mp
    linarith [(abs_le.mp (hb k)).1]
  have hu (k : ZMod d) : ‖spectrum (standard d) a k‖ ≤ 1 + e := by
    linarith [(abs_le.mp (hb k)).2]
  exact ⟨lift_gram _ (by linarith) hn hu ho hs,
    fun i j => lift_bound _ he hn hb hdisc (i - j)⟩

end WalshSigns.Circulant
