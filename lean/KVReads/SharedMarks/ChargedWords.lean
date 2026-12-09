module

public import KVReads.SharedMarks.ChargedFP32
public import KVReads.Moments.Parity.Operands

/-! Numerical certificates for the word returned by the sparse and dense readers. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedWords

open KVReads.Moments.Parity (FiniteBF16)
open scoped InnerProductSpace

variable {ι κ : Type*}

abbrev Vector (κ : Type*) := EuclideanSpace ℝ κ

def values (v : ι → κ → FiniteBF16) (i : ι) : Vector κ :=
  WithLp.toLp 2 fun j => ((v i j).toRat : ℝ)

noncomputable def decoded (v : κ → Word) : Vector κ := WithLp.toLp 2 fun j => (v j).decode

def ratVector (v : κ → ℚ) : Vector κ := WithLp.toLp 2 fun j => (v j : ℝ)

/-- Exact rational proposal coordinates are rounded to finite binary32 words. -/
def emitRat (y : κ → ℚ) : κ → Word := fun j => roundRat (y j)

def clipRat (x : ℚ) : ℚ := max (-bfMax) (min bfMax x)

/-- Exact rational mean on the common denominator used by the dense pass. -/
def rationalMean [Fintype ι] (q : ι → ℚ) (v : ι → κ → FiniteBF16) (j : κ) : ℚ :=
  (∑ i, q i * (v i j).toRat) / ∑ i, q i

def denseWords [Fintype ι] (q : ι → ℚ) (v : ι → κ → FiniteBF16) : κ → Word :=
  emitRat fun j => clipRat (rationalMean q v j)

noncomputable section

def clip (x : ℝ) : ℝ := max (-(bfMax : ℝ)) (min (bfMax : ℝ) x)

def clipped (v : Vector κ) : Vector κ := WithLp.toLp 2 fun j => clip (v j)

def rounded (v : Vector κ) : Vector κ := decoded fun j => roundReal (v j)

def kappa : ℝ := Real.sqrt (1/2^17)

theorem kappa_sq : kappa^2 = 1/2^17 := Real.sq_sqrt (by norm_num)

theorem kappa_nonneg : 0 ≤ kappa := Real.sqrt_nonneg _

theorem kappa_le_hundredth : kappa ≤ 1/100 := by
  nlinarith [kappa_sq, kappa_nonneg]

private theorem abs_bf16 (x : FiniteBF16) :
    |(x.toRat : ℝ)| =
      if x.biasedExponent = 0 then (x.fraction.val : ℝ) / 2^133
      else (128 + (x.fraction.val : ℝ)) * (2:ℝ)^((x.biasedExponent.val : ℤ) - 134) := by
  rcases x with ⟨s, e, f⟩
  cases s <;> by_cases h : e = 0 <;>
    simp [FiniteBF16.toRat, h, abs_of_nonneg, div_eq_mul_inv] <;> exact Or.inl (by positivity)

/-- The format supplies a uniform box and a gap between zero and every nonzero
coordinate, including subnormal inputs. -/
theorem bf16_range (x : FiniteBF16) :
    |(x.toRat : ℝ)| ≤ bfMax ∧ ((x.toRat : ℝ) = 0 ∨ 1/2^133 ≤ |(x.toRat : ℝ)|) := by
  have hf : (x.fraction.val : ℝ) ≤ 127 := by exact_mod_cast (show x.fraction.val ≤ 127 by
    have := x.fraction.isLt; omega)
  have hf0 : (0:ℝ) ≤ x.fraction.val := Nat.cast_nonneg _
  by_cases he : x.biasedExponent = 0
  · simp only [abs_bf16, he, ↓reduceIte]
    constructor
    · norm_num [bfMax]; linarith
    · by_cases hz : x.fraction.val = 0
      · left
        apply abs_eq_zero.mp
        simp [abs_bf16, he, hz]
      · right
        have hf1 : (1:ℝ) ≤ x.fraction.val := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hz
        linarith
  · have he1 : 1 ≤ x.biasedExponent.val := Nat.one_le_iff_ne_zero.mpr (by
      intro h; apply he; exact Fin.ext h)
    have he2 := x.biasedExponent.isLt
    let e : ℤ := (x.biasedExponent.val : ℤ) - 134
    have hp : (2:ℝ)^(-133:ℤ) ≤ (2:ℝ)^e :=
      zpow_le_zpow_right₀ (by norm_num) (by dsimp [e]; omega)
    have hq : (2:ℝ)^e ≤ (2:ℝ)^(120:ℤ) :=
      zpow_le_zpow_right₀ (by norm_num) (by dsimp [e]; omega)
    simp only [abs_bf16, he, ↓reduceIte]
    constructor
    · change (128 + (x.fraction.val : ℝ)) * (2:ℝ)^e ≤ (bfMax : ℝ)
      calc
        _ ≤ 255 * (2:ℝ)^(120:ℤ) := mul_le_mul (by linarith) hq (by positivity) (by norm_num)
        _ = _ := by norm_num [bfMax]
    · right
      change 1/2^133 ≤ (128 + (x.fraction.val : ℝ)) * (2:ℝ)^e
      calc
        (1:ℝ)/2^133 = 1 * (2:ℝ)^(-133:ℤ) := by norm_num
        _ ≤ _ := mul_le_mul (by linarith) hp (by positivity) (by positivity)

variable [Fintype ι]

/-- Original normalized row weights. -/
def prob (w : ι → ℝ) (i : ι) : ℝ := w i / ∑ j, w j

def mean [Fintype κ] (w : ι → ℝ) (v : ι → Vector κ) : Vector κ := ∑ i, prob w i • v i

def rms [Fintype κ] (w : ι → ℝ) (v : ι → Vector κ) : ℝ :=
  Real.sqrt (∑ i, prob w i * ‖v i‖^2)

theorem mean_apply [Fintype κ] (w : ι → ℝ) (v : ι → Vector κ) (j : κ) :
    mean w v j = ∑ i, prob w i * v i j := by
  change (∑ i, prob w i • v i).ofLp j = _
  rw [WithLp.ofLp_sum, Finset.sum_apply]
  rfl

theorem total_pos [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i) : 0 < ∑ i, w i :=
  Finset.sum_pos (fun i _ => hw i) Finset.univ_nonempty

theorem prob_nonneg {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (i : ι) : 0 ≤ prob w i :=
  div_nonneg (hw i) (Finset.sum_nonneg fun j _ => hw j)

theorem sum_prob {w : ι → ℝ} (ht : (∑ i, w i) ≠ 0) : ∑ i, prob w i = 1 := by
  simp only [prob, ← Finset.sum_div, div_self ht]

theorem rms_sq [Fintype κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (v : ι → Vector κ) :
    rms w v ^ 2 = ∑ i, prob w i * ‖v i‖ ^ 2 :=
  Real.sq_sqrt (Finset.sum_nonneg fun i _ => mul_nonneg (prob_nonneg hw i) (sq_nonneg _))

theorem rms_nonneg [Fintype κ] (w : ι → ℝ) (v : ι → Vector κ) : 0 ≤ rms w v :=
  Real.sqrt_nonneg _

private theorem weighted_square (p x : ι → ℝ) (hp : ∀ i, 0 ≤ p i) (h1 : ∑ i, p i = 1) :
    (∑ i, p i * x i)^2 ≤ ∑ i, p i * (x i)^2 := by
  have h := Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) Finset.univ
    (r := fun i => p i * x i) (f := p) (g := fun i => p i * (x i)^2)
    (fun i _ => hp i) (fun i _ => mul_nonneg (hp i) (sq_nonneg _))
    (fun i _ => (show (p i * x i)^2 = p i * (p i * (x i)^2) by ring).le)
  simpa [h1] using h

private theorem abs_weighted (p x : ι → ℝ) (hp : ∀ i, 0 ≤ p i) :
    |∑ i, p i * x i| ≤ ∑ i, p i * |x i| := by
  simpa only [abs_mul, abs_of_nonneg (hp _)] using
    Finset.abs_sum_le_sum_abs (fun i => p i * x i) Finset.univ

theorem mean_in_box [Fintype κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (ht : (∑ i, w i) ≠ 0)
    (v : ι → κ → FiniteBF16) (j : κ) : |mean w (values v) j| ≤ bfMax := by
  rw [mean_apply]
  exact (abs_weighted _ _ (prob_nonneg hw)).trans <| calc
    _ ≤ ∑ i, prob w i * (bfMax : ℝ) := Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (bf16_range (v i j)).1 (prob_nonneg hw i)
    _ = _ := by rw [← Finset.sum_mul, sum_prob ht, one_mul]

private theorem bf16_abs_energy (x : FiniteBF16) : |(x.toRat : ℝ)| / 2^133 ≤ (x.toRat : ℝ)^2 := by
  rcases (bf16_range x).2 with h | h
  · simp [h]
  · have hh := mul_le_mul_of_nonneg_right h (abs_nonneg (x.toRat : ℝ))
    rw [← sq, sq_abs] at hh
    linarith

private theorem rounded_coordinate [Fintype κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i)
    (ht : (∑ i, w i) ≠ 0) (v : ι → κ → FiniteBF16) (j : κ) :
    ((rounded (mean w (values v))) j - mean w (values v) j)^2 ≤
      (1/2^17) * ∑ i, prob w i * (values v i j)^2 := by
  let x : ℝ := mean w (values v) j
  let q : ℝ := ∑ i, prob w i * (values v i j)^2
  change ((roundReal x).decode - x)^2 ≤ (1/2^17) * q
  have hm : x^2 ≤ q := by
    dsimp only [x, q]
    rw [mean_apply]
    exact weighted_square _ _ (prob_nonneg hw) (sum_prob ht)
  by_cases hn : 1/2^126 ≤ |x|
  · have h := round_normal hn (mean_in_box hw ht v j)
    have hs := (sq_le_sq₀ (abs_nonneg _) (by positivity)).2 h
    rw [sq_abs, div_pow, sq_abs] at hs
    nlinarith [sq_nonneg x]
  · have h := le_min_iff.mp (round_subnormal (lt_of_not_ge hn))
    have hx : |x| / 2^133 ≤ q := by
      have ha : |x| ≤ ∑ i, prob w i * |values v i j| := by
        dsimp only [x]
        rw [mean_apply]
        exact abs_weighted _ _ (prob_nonneg hw)
      calc
        _ ≤ (∑ i, prob w i * |values v i j|) / 2^133 := by gcongr
        _ = ∑ i, prob w i * (|values v i j| / 2^133) := by
          rw [Finset.sum_div]; apply Finset.sum_congr rfl; intro i _; ring
        _ ≤ q := Finset.sum_le_sum fun i _ =>
          mul_le_mul_of_nonneg_left (bf16_abs_energy (v i j)) (prob_nonneg hw i)
    have hh := mul_le_mul h.2 h.1 (abs_nonneg _) (by norm_num)
    rw [← sq, sq_abs] at hh
    linarith

/-- Componentwise ties-to-even rounding of the original dense mean. -/
theorem rounded_mean_bound [Fintype κ] [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i)
    (v : ι → κ → FiniteBF16) :
    ‖rounded (mean w (values v)) - mean w (values v)‖ ≤ kappa * rms w (values v) := by
  have hw0 : ∀ i, 0 ≤ w i := fun i => (hw i).le
  apply (sq_le_sq₀ (norm_nonneg _) (mul_nonneg kappa_nonneg (rms_nonneg _ _))).mp
  rw [EuclideanSpace.real_norm_sq_eq, mul_pow, kappa_sq, rms_sq hw0]
  calc
    _ ≤ ∑ j, (1/2^17) * ∑ i, prob w i * (values v i j)^2 :=
      Finset.sum_le_sum fun j _ => rounded_coordinate hw0 (total_pos hw).ne' v j
    _ = _ := by
      rw [← Finset.mul_sum, Finset.sum_comm]
      simp only [EuclideanSpace.real_norm_sq_eq, Finset.mul_sum]

private theorem coordinate_norm_le [Fintype κ] (x y : Vector κ)
    (h : ∀ j, |x j| ≤ |y j|) : ‖x‖ ≤ ‖y‖ := by
  apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [EuclideanSpace.real_norm_sq_eq, EuclideanSpace.real_norm_sq_eq]
  exact Finset.sum_le_sum fun j _ => sq_le_sq.mpr (h j)

theorem clip_nearer {o : ℝ} (ho : |o| ≤ bfMax) (x : ℝ) :
    |clip x - o| ≤ |x-o| := by
  obtain ⟨hlo, hhi⟩ := abs_le.mp ho
  have hF : (0:ℝ) ≤ (bfMax:ℝ) := by norm_num [bfMax]
  unfold clip
  by_cases hl : x < -(bfMax:ℝ)
  · rw [min_eq_right (by linarith), max_eq_left hl.le, abs_of_nonpos (by linarith),
      abs_of_nonpos (by linarith)]
    linarith
  · by_cases hu : (bfMax:ℝ) < x
    · rw [min_eq_left hu.le, max_eq_right (by linarith), abs_of_nonneg (by linarith),
        abs_of_nonneg (by linarith)]
      linarith
    · rw [min_eq_right (le_of_not_gt hu), max_eq_right (le_of_not_gt hl)]

omit [Fintype ι] in
theorem rounded_nearest [Fintype κ] (y : Vector κ) (z : κ → Word) :
    ‖rounded y-y‖ ≤ ‖decoded z-y‖ :=
  coordinate_norm_le _ _ fun j => roundWord_nearest (y j) (z j)

private theorem rounded_proposal [Fintype κ] [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i)
    (v : ι → κ → FiniteBF16) (y : Vector κ) :
    ‖rounded y - mean w (values v)‖ ≤ kappa * rms w (values v) + 2*‖y-mean w (values v)‖ := by
  let o := mean w (values v)
  have hn := rounded_nearest y (fun j => roundReal (o j))
  change ‖rounded y-y‖ ≤ ‖rounded o-y‖ at hn
  have h1 := dist_triangle (rounded y) y o
  have h2 := dist_triangle (rounded o) o y
  simp only [dist_eq_norm] at h1 h2
  rw [norm_sub_rev o y] at h2
  change ‖rounded y-o‖ ≤ kappa * rms w (values v) + 2*‖y-o‖
  linarith [rounded_mean_bound hw v]

/-- The bound also covers proposals outside the finite BF16 box. -/
theorem clipped_proposal_bound [Fintype κ] [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i)
    (v : ι → κ → FiniteBF16) (y : Vector κ) {η : ℝ}
    (hy : ‖y - mean w (values v)‖ ≤ η * rms w (values v)) :
    ‖rounded (clipped y) - mean w (values v)‖ ≤ (kappa+2*η) * rms w (values v) := by
  have hc : ‖clipped y - mean w (values v)‖ ≤ ‖y - mean w (values v)‖ :=
    coordinate_norm_le _ _ fun j =>
      clip_nearer (mean_in_box (fun i => (hw i).le) (total_pos hw).ne' v j) _
  linarith [rounded_proposal hw v (clipped y)]

omit [Fintype ι] in
theorem rounded_ratVector (y : κ → ℚ) : rounded (ratVector y) = decoded (emitRat y) := by
  apply PiLp.ext
  intro j
  change (roundReal (y j : ℝ)).decode = (roundRat (y j)).decode
  rw [roundRat_cast]

/-- At a successful sparse check the exact rational conversion itself satisfies
the five-percent criterion, including zero energy. -/
theorem sparse_word_bound [Fintype κ] [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i)
    (v : ι → κ → FiniteBF16) (y : κ → ℚ)
    (hy : ‖ratVector y - mean w (values v)‖ ≤ rms w (values v) / 50) :
    ‖decoded (emitRat y) - mean w (values v)‖ ≤ rms w (values v) / 20 := by
  rw [← rounded_ratVector]
  have h := rounded_proposal hw v (ratVector y)
  have hk := mul_le_mul_of_nonneg_right kappa_le_hundredth (rms_nonneg w (values v))
  linarith

/-- Equivalently, the original numerator divided by its total weight. -/
theorem mean_eq_ratio [Fintype κ] (w : ι → ℝ) (v : ι → Vector κ) :
    mean w v = (∑ i, w i)⁻¹ • (∑ i, w i • v i) := by
  simp only [mean, Finset.smul_sum, smul_smul, prob, div_eq_inv_mul]

theorem rms_eq_ratio [Fintype κ] (w : ι → ℝ) (v : ι → Vector κ) :
    rms w v = Real.sqrt ((∑ i, w i * ‖v i‖^2) / ∑ i, w i) := by
  unfold rms prob
  rw [Finset.sum_div]
  congr 1
  exact Finset.sum_congr rfl fun i _ => by ring

theorem total_smul_mean [Fintype κ] {w : ι → ℝ} (ht : (∑ i, w i) ≠ 0) (v : ι → Vector κ) :
    (∑ i, w i) • mean w v = ∑ i, w i • v i := by
  rw [mean_eq_ratio, smul_smul, mul_inv_cancel₀ ht, one_smul]

private theorem centered_average_norm [Fintype κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i)
    (ht : (∑ i, w i) ≠ 0) (v : ι → Vector κ) :
    ∑ i, prob w i * ‖v i-mean w v‖ ≤ rms w v := by
  let o := mean w v
  have hi : (∑ i, prob w i * ⟪v i, o⟫_ℝ) = ‖o‖^2 := by
    have hh := congrArg (fun a : Vector κ => ⟪a, o⟫_ℝ) (show (∑ i, prob w i • v i) = o from rfl)
    simpa only [sum_inner, real_inner_smul_left, real_inner_self_eq_norm_sq] using hh
  have hc (i : ι) : prob w i * ‖v i-o‖^2 =
      prob w i * ‖v i‖^2 - 2 * (prob w i * ⟪v i, o⟫_ℝ) + prob w i * ‖o‖^2 := by
    rw [norm_sub_sq_real]; ring
  have hv : (∑ i, prob w i * ‖v i-o‖^2) ≤ rms w v^2 := by
    simp_rw [hc]
    rw [rms_sq hw, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      ← Finset.sum_mul, hi, sum_prob ht]
    linarith [sq_nonneg ‖o‖]
  have ha := weighted_square (prob w) (fun i => ‖v i-o‖) (prob_nonneg hw) (sum_prob ht)
  change (∑ i, prob w i * ‖v i-o‖) ≤ rms w v
  exact (sq_le_sq₀ (Finset.sum_nonneg fun i _ => mul_nonneg (prob_nonneg hw i) (norm_nonneg _))
    (rms_nonneg _ _)).mp (ha.trans hv)

/-- Positive weights with pointwise relative error at most ρ give the original
RMS error ρ/(1−ρ), without any minimum-energy hypothesis. -/
theorem dense_relative_bound [Fintype κ] [Nonempty ι] {w u : ι → ℝ}
    (hw : ∀ i, 0 < w i) (v : ι → Vector κ) {ρ : ℝ} (hρ : 0 ≤ ρ) (hρ1 : ρ < 1)
    (hrel : ∀ i, |u i-w i| ≤ ρ*w i) :
    ‖mean u v-mean w v‖ ≤ (ρ/(1-ρ)) * rms w v := by
  let D := ∑ i, w i
  let T := ∑ i, u i
  let o := mean w v
  have hD : 0 < D := total_pos hw
  have hlo (i : ι) : (1-ρ)*w i ≤ u i := by linarith [(abs_le.mp (hrel i)).1]
  have hu (i : ι) : 0 < u i := (mul_pos (sub_pos.mpr hρ1) (hw i)).trans_le (hlo i)
  have hT : 0 < T := total_pos hu
  have hden : (1-ρ)*D ≤ T := by
    dsimp only [D, T]
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => hlo i
  have hres : T • (mean u v-o) = ∑ i, (u i-w i) • (v i-o) := by
    rw [smul_sub, total_smul_mean hT.ne']
    calc
      _ = (∑ i, u i • v i) - T • o - ((∑ i, w i • v i) - D • o) := by
        rw [show D • o = ∑ i, w i • v i from total_smul_mean hD.ne' v]; abel
      _ = _ := by
        simp only [T, D, Finset.sum_smul, smul_sub, sub_smul, Finset.sum_sub_distrib]
        abel
  have hcent : (∑ i, w i * ‖v i-o‖) ≤ D * rms w v := by
    have h := mul_le_mul_of_nonneg_left (centered_average_norm (fun i => (hw i).le) hD.ne' v) hD.le
    refine le_trans (le_of_eq ?_) h
    rw [Finset.mul_sum]
    have hz : (∑ i, w i) ≠ 0 := hD.ne'
    exact Finset.sum_congr rfl fun i _ => by dsimp only [prob, D, o]; field_simp [hz]
  have hmain : T * ‖mean u v-o‖ ≤ ρ*(D*rms w v) := calc
    _ = ‖T • (mean u v-o)‖ := by rw [norm_smul, Real.norm_of_nonneg hT.le]
    _ = ‖∑ i, (u i-w i) • (v i-o)‖ := congrArg norm hres
    _ ≤ ∑ i, ‖(u i-w i) • (v i-o)‖ := norm_sum_le _ _
    _ ≤ ∑ i, ρ * (w i * ‖v i-o‖) := Finset.sum_le_sum fun i _ => by
      rw [norm_smul, Real.norm_eq_abs, ← mul_assoc]
      exact mul_le_mul_of_nonneg_right (hrel i) (norm_nonneg _)
    _ ≤ _ := by rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left hcent hρ
  have hl := mul_le_mul_of_nonneg_right hden (norm_nonneg (mean u v-o))
  have hmul : D*((1-ρ)*‖mean u v-o‖) ≤ D*(ρ*rms w v) := by
    nlinarith only [hl.trans hmain]
  have hb := (le_of_mul_le_mul_left hmul hD)
  change ‖mean u v-o‖ ≤ _
  rw [div_mul_eq_mul_div, le_div_iff₀ (sub_pos.mpr hρ1)]
  linarith

theorem rationalMean_cast [Fintype κ] (q : ι → ℚ) (v : ι → κ → FiniteBF16) :
    ratVector (rationalMean q v) = mean (fun i => (q i : ℝ)) (values v) := by
  apply PiLp.ext
  intro j
  rw [mean_apply]
  change ((rationalMean q v j : ℚ) : ℝ) = _
  unfold rationalMean prob
  push_cast
  rw [Finset.sum_div]
  exact Finset.sum_congr rfl fun i _ => by dsimp [values]; ring

private theorem denseWords_eq [Fintype κ] (q : ι → ℚ) (v : ι → κ → FiniteBF16) :
    decoded (denseWords q v) = rounded (clipped (mean (fun i => (q i : ℝ)) (values v))) := by
  rw [← rationalMean_cast]
  apply PiLp.ext
  intro j
  change (roundRat (clipRat (rationalMean q v j))).decode =
    (roundReal (clip ((rationalMean q v j : ℚ) : ℝ))).decode
  rw [← roundRat_cast]
  simp [clipRat, clip]

theorem dense_word_bound [Fintype κ] [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i)
    (v : ι → κ → FiniteBF16) (q : ι → ℚ)
    (hrel : ∀ i, |(q i : ℝ)-w i| ≤ w i/1024) :
    ‖decoded (denseWords q v) - mean w (values v)‖ ≤ rms w (values v) / 20 := by
  have hr := dense_relative_bound (u := fun i => (q i : ℝ)) hw (values v) (ρ := 1/1024)
    (by norm_num) (by norm_num) (fun i => by simpa [div_eq_inv_mul] using hrel i)
  norm_num at hr
  have h := clipped_proposal_bound hw v (mean (fun i => (q i : ℝ)) (values v)) hr
  rw [denseWords_eq]
  have hk := mul_le_mul_of_nonneg_right kappa_le_hundredth (rms_nonneg w (values v))
  linarith [rms_nonneg w (values v)]

/-- An outward weight enclosure of width at most a/1024 supplies the required
relative approximation when each original weight is at least a. -/
theorem dense_word_of_absolute_error [Fintype κ] [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i)
    (v : ι → κ → FiniteBF16) (q : ι → ℚ) {a : ℝ} (ha : ∀ i, a ≤ w i)
    (herr : ∀ i, |(q i : ℝ)-w i| ≤ a/1024) :
    ‖decoded (denseWords q v) - mean w (values v)‖ ≤ rms w (values v) / 20 :=
  dense_word_bound hw v q fun i => (herr i).trans (by gcongr; exact ha i)

end
end KVReads.SharedMarks.ChargedWords
