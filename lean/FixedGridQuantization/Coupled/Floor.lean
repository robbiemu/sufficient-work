module

public import FixedGridQuantization.Coupled.Coordinates
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The exact two-channel floor on the positive diagonal-dominant sector. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

/-- The sector of the positive rank-one decomposition theorem. -/
structure Sector (a b c d : ℝ) : Prop where
  b_pos : 0 < b
  c_pos : 0 < c
  b_lt_a : b < a
  c_lt_a : c < a
  b_lt_d : b < d
  c_lt_d : c < d

theorem Sector.det_pos {a b c d : ℝ} (h : Sector a b c d) : 0 < a*d - b*c := by
  exact sub_pos.mpr (mul_lt_mul_of_pos_left h.c_lt_d h.b_pos |>.trans
    (mul_lt_mul_of_pos_right h.b_lt_a (h.c_pos.trans h.c_lt_d)))

noncomputable def gamma (a b c d : ℝ) : ℝ :=
  b*c / (a + d + 2*√(a*d-b*c))

private theorem denominator_pos {a b c d : ℝ} (h : Sector a b c d) :
    0 < a + d + 2*√(a*d-b*c) := by
  linarith [h.b_pos.trans h.b_lt_a, h.b_pos.trans h.b_lt_d, Real.sqrt_nonneg (a*d-b*c)]

/-- Cauchy–Schwarz bounds the two crossed off-diagonal products. Writing
`x = √(AD)` and `y = √(pq)` gives `√det ≤ |x-y|`. After this substitution
the desired inequality is the sum of three products of nonnegative terms. -/
private theorem rankOne_pair_bound {A B C p q F G D t : ℝ}
    (hP : A*p = B*C) (hR : q*D = F*G)
    (hB : 0 ≤ B) (hC : 0 ≤ C) (hF : 0 ≤ F) (hG : 0 ≤ G)
    (ht : 0 ≤ t) (ha : t ≤ A) (hp : t ≤ p) (hq : t ≤ q) (hd : t ≤ D) :
    t * (A+q + (p+D) + 2*√((A+q)*(p+D) - (B+F)*(C+G))) ≤ (B+F)*(C+G) := by
  let x := √(A*D)
  let y := √(p*q)
  let u := B*G
  let v := F*C
  have hu : 0 ≤ u := mul_nonneg hB hG
  have hv : 0 ≤ v := mul_nonneg hF hC
  have hAD := mul_nonneg (ht.trans ha) (ht.trans hd)
  have hpq := mul_nonneg (ht.trans hp) (ht.trans hq)
  have hx2 : x^2 = A*D := Real.sq_sqrt hAD
  have hy2 : y^2 = p*q := Real.sq_sqrt hpq
  have hx : t ≤ x := (Real.sqrt_mul_self ht).symm.le.trans
    (Real.sqrt_le_sqrt (mul_le_mul ha hd ht (ht.trans ha)))
  have hy : t ≤ y := (Real.sqrt_mul_self ht).symm.le.trans
    (Real.sqrt_le_sqrt (mul_le_mul hp hq ht (ht.trans hp)))
  have hcross : 2*x*y ≤ u+v := by
    have he : A*D*(p*q) = u*v := by
      calc
        _ = (A*p)*(q*D) := by ring
        _ = _ := by rw [hP, hR]; dsimp [u, v]; ring
    have hxy : x*y = √u*√v := by
      change √(A*D) * √(p*q) = _
      rw [← Real.sqrt_mul hAD, he, Real.sqrt_mul hu]
    nlinarith only [hxy, Real.sq_sqrt hu, Real.sq_sqrt hv, sq_nonneg (√u-√v)]
  have hoff : (B+F)*(C+G) = A*p + q*D + (u+v) := by
    rw [hP, hR]
    dsimp [u, v]
    ring
  have hdet : (A+q)*(p+D) - (B+F)*(C+G) = x^2 + y^2 - (u+v) := by
    rw [hoff, hx2, hy2]
    ring
  have hroot : √((A+q)*(p+D) - (B+F)*(C+G)) ≤ |x-y| := by
    apply Real.sqrt_le_iff.mpr ⟨abs_nonneg _, ?_⟩
    rw [sq_abs, hdet]
    nlinarith only [hcross]
  have hmono := mul_nonneg ht (sub_nonneg.mpr hroot)
  rw [hoff] at hmono ⊢
  have hAp := mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hp)
  have hDq := mul_nonneg (sub_nonneg.mpr hd) (sub_nonneg.mpr hq)
  rcases le_total y x with h | h
  · rw [abs_of_nonneg (sub_nonneg.mpr h)] at hmono
    nlinarith only [hmono, hAp, hDq, hcross,
      mul_nonneg (add_nonneg (ht.trans hx) ht) (sub_nonneg.mpr hy)]
  · rw [abs_of_nonpos (sub_nonpos.mpr h)] at hmono
    nlinarith only [hmono, hAp, hDq, hcross,
      mul_nonneg (add_nonneg (ht.trans hy) ht) (sub_nonneg.mpr hx)]

theorem factor_floor_le {a b c d t : ℝ} (h : Sector a b c d) (X Y : Mat₂)
    (hK : X*Y = !![a, b; c, d]) (hX : Above X 0) (hY : Above Y 0)
    (hfloor : ∀ i j l, t ≤ X i j * Y j l) : t ≤ gamma a b c d := by
  unfold gamma
  by_cases ht : 0 ≤ t
  · apply (le_div_iff₀ (denominator_pos h)).mpr
    let P : Mat₂ := Matrix.of fun i l ↦ X i 0 * Y 0 l
    let R : Mat₂ := Matrix.of fun i l ↦ X i 1 * Y 1 l
    have e (i l : Fin 2) : P i l + R i l = (!![a, b; c, d] : Mat₂) i l := by
      simpa only [P, R, Matrix.of_apply, Matrix.mul_apply, Fin.sum_univ_two] using
        congrArg (fun K : Mat₂ ↦ K i l) hK
    have ea : P 0 0 + R 0 0 = a := e 0 0
    have eb : P 0 1 + R 0 1 = b := e 0 1
    have ec : P 1 0 + R 1 0 = c := e 1 0
    have ed : P 1 1 + R 1 1 = d := e 1 1
    rw [← ea, ← eb, ← ec, ← ed]
    apply rankOne_pair_bound (t := t)
    · dsimp [P]; ring
    · dsimp [R]; ring
    · exact (mul_pos (hX 0 0) (hY 0 1)).le
    · exact (mul_pos (hX 1 0) (hY 0 0)).le
    · exact (mul_pos (hX 0 1) (hY 1 1)).le
    · exact (mul_pos (hX 1 1) (hY 1 0)).le
    · exact ht
    · exact hfloor 0 0 0
    · exact hfloor 1 0 1
    · exact hfloor 0 1 0
    · exact hfloor 1 1 1
  · exact (le_of_not_ge ht).trans (div_pos (mul_pos h.b_pos h.c_pos) (denominator_pos h)).le

/-- The two factors are the manuscript's positive square root with a reciprocal
global rescaling, so the denominator is used once in the second factor. -/
theorem squareRoot_attains {a b c d : ℝ} (h : Sector a b c d) :
    ∃ X Y : Mat₂, X*Y = !![a, b; c, d] ∧ Above X 0 ∧ Above Y 0 ∧
      ∀ i j l, gamma a b c d ≤ X i j * Y j l := by
  let σ := √(a*d-b*c)
  let g := a+d+2*σ
  have hσ : 0 ≤ σ := Real.sqrt_nonneg _
  have hσ2 : σ^2 = a*d-b*c := Real.sq_sqrt h.det_pos.le
  have hg : 0 < g := denominator_pos h
  let X : Mat₂ := !![a+σ, b; c, d+σ]
  let Y : Mat₂ := Matrix.of fun j l ↦ X j l / g
  have hX : Above X 0 := by
    intro i j
    fin_cases i <;> fin_cases j
    exacts [add_pos_of_pos_of_nonneg (h.b_pos.trans h.b_lt_a) hσ, h.b_pos, h.c_pos,
      add_pos_of_pos_of_nonneg (h.b_pos.trans h.b_lt_d) hσ]
  refine ⟨X, Y, ?_, hX, fun j l ↦ div_pos (hX j l) hg, ?_⟩
  · ext i l
    fin_cases i <;> fin_cases l <;> simp [X, Y, Matrix.mul_apply, Fin.sum_univ_two] <;>
      field_simp [hg.ne'] <;> dsimp [g] <;> nlinarith only [hσ2]
  · have hx0 (i : Fin 2) : c ≤ X i 0 := by
      fin_cases i
      · exact h.c_lt_a.le.trans (le_add_of_nonneg_right hσ)
      · exact le_rfl
    have hx1 (i : Fin 2) : b ≤ X i 1 := by
      fin_cases i
      · exact le_rfl
      · exact h.b_lt_d.le.trans (le_add_of_nonneg_right hσ)
    have hy0 (l : Fin 2) : b ≤ X 0 l := by
      fin_cases l
      · exact h.b_lt_a.le.trans (le_add_of_nonneg_right hσ)
      · exact le_rfl
    have hy1 (l : Fin 2) : c ≤ X 1 l := by
      fin_cases l
      · exact le_rfl
      · exact h.c_lt_d.le.trans (le_add_of_nonneg_right hσ)
    intro i j l
    change b*c/g ≤ X i j * (X j l/g)
    rw [← mul_div_assoc]
    apply (div_le_div_iff_of_pos_right hg).2
    fin_cases j
    · rw [mul_comm b c]
      exact mul_le_mul (hx0 i) (hy0 l) h.b_pos.le (hX _ _).le
    · exact mul_le_mul (hx1 i) (hy1 l) h.c_pos.le (hX _ _).le

/-- Positive rank-one decompositions, with each summand represented by its two
positive vectors. The feasible thresholds range over all real factorizations. -/
theorem positive_rankOne_floor {a b c d : ℝ} (h : Sector a b c d) :
    IsGreatest {t : ℝ | ∃ X Y : Mat₂, X*Y = !![a, b; c, d] ∧
      Above X 0 ∧ Above Y 0 ∧ ∀ i j l, t ≤ X i j * Y j l} (gamma a b c d) := by
  refine ⟨squareRoot_attains h, ?_⟩
  rintro t ⟨X, Y, hK, hX, hY, ht⟩
  exact factor_floor_le h X Y hK hX hY ht

/-- Exact all-maximum ternary cell, including exclusion at the threshold tie. -/
theorem allMaximum_iff_gamma {a b c d : ℝ} (h : Sector a b c d) :
    Attainable (!![a, b; c, d] : Mat₂) (allMaximum (Fin 2)) ↔ 1/4 < gamma a b c d := by
  rw [allMaximum_iff_channelFloor]
  constructor
  · rintro ⟨X, Y, hK, hX, hY, ht⟩
    obtain ⟨⟨i,j,l⟩, hmin⟩ := Finite.exists_min
      (fun z : Fin 2 × Fin 2 × Fin 2 ↦ X z.1 z.2.1 * Y z.2.1 z.2.2)
    exact (ht i j l).trans_le (factor_floor_le h X Y hK hX hY (fun i' j' l' ↦ hmin ⟨i',j',l'⟩))
  · intro hγ
    obtain ⟨X, Y, hK, hX, hY, ht⟩ := squareRoot_attains h
    exact ⟨X, Y, hK, hX, hY, fun i j l ↦ hγ.trans_le (ht i j l)⟩

/-- Rational input can decide the strict comparison without approximating a radical. -/
theorem gamma_strict_test {a b c d : ℝ} (h : Sector a b c d) :
    1/4 < gamma a b c d ↔
      0 < 4*b*c-a-d ∧ 4*(a*d-b*c) < (4*b*c-a-d)^2 := by
  let f := 4*b*c-a-d
  let σ := √(a*d-b*c)
  have hs : 0 ≤ σ := Real.sqrt_nonneg _
  have hs2 : σ^2 = a*d-b*c := Real.sq_sqrt h.det_pos.le
  have hm : 1/4 < gamma a b c d ↔ 2*σ < f := by
    rw [gamma, lt_div_iff₀ (denominator_pos h)]
    dsimp [f, σ]
    constructor <;> intro hh <;> linarith
  rw [hm]
  change 2*σ < f ↔ 0 < f ∧ 4*(a*d-b*c) < f^2
  constructor
  · intro hf
    refine ⟨by linarith, ?_⟩
    have hsq := pow_lt_pow_left₀ hf (by linarith : 0 ≤ 2*σ) (by decide : (2 : ℕ) ≠ 0)
    nlinarith only [hs2, hsq]
  · rintro ⟨hf, hsquare⟩
    by_contra! hle
    have hsq := pow_le_pow_left₀ hf.le hle 2
    nlinarith only [hs2, hsquare, hsq]

end FixedGridQuantization.Coupled
