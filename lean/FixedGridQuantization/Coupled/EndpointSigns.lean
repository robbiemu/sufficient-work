module

public import FixedGridQuantization.Channels
public import FixedGridQuantization.Saturation
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Sign normalization for signed endpoint grids with either boundary convention. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

variable {n : Type*} [Fintype n]

/-- The sign-symmetric tie rule chooses whether the endpoint cell includes its boundary. -/
def Clears (closed : Bool) (threshold coefficient : ℝ) : Prop :=
  if closed then threshold ≤ coefficient else threshold < coefficient

theorem Clears.le {c : Bool} {t x : ℝ} (h : Clears c t x) : t ≤ x := by
  cases c
  · exact le_of_lt h
  · exact h

theorem Clears.trans_le {c : Bool} {t x y : ℝ} (h : Clears c t x) (hxy : x ≤ y) :
    Clears c t y := by
  cases c
  · exact lt_of_lt_of_le h hxy
  · exact le_trans h hxy

theorem clears_of_lt {c : Bool} {t x : ℝ} (h : t < x) : Clears c t x := by
  cases c
  · exact h
  · exact h.le

/-- Only these properties of a component quantizer enter the endpoint theorem. -/
structure EndpointGrid where
  quantize : ℝ → ℝ
  level : ℝ
  threshold : ℝ
  closed : Bool
  level_pos : 0 < level
  threshold_pos : 0 < threshold
  bound : ∀ x, |quantize x| ≤ level
  odd : ∀ x, quantize (-x) = -quantize x
  endpoint : ∀ x, quantize x = level ↔ Clears closed threshold x

/-- The actual rounded product must reach its positive endpoint in every entry. -/
def EndpointAttainable (g h : EndpointGrid) (K : Matrix n n ℝ) : Prop :=
  ∃ X Y : Matrix n n ℝ, X * Y = K ∧ X.map g.quantize * Y.map h.quantize =
    Matrix.of fun _ _ ↦ (Fintype.card n : ℝ) * (g.level * h.level)

private theorem product_cap {x y L M : ℝ} (hx : |x| ≤ L) (hy : |y| ≤ M) :
    x*y ≤ L*M :=
  (le_abs_self _).trans <| (abs_mul x y).le.trans <|
    mul_le_mul hx hy (abs_nonneg _) ((abs_nonneg _).trans hx)

private theorem endpoint_pair {x y L M : ℝ} (hL : 0 < L) (hM : 0 < M)
    (hx : |x| ≤ L) (hy : |y| ≤ M) (he : x*y=L*M) :
    (x=L ∧ y=M) ∨ (x = -L ∧ y = -M) := by
  have habs : L*M ≤ |x| * M := by
    calc
      _ = |x*y| := by rw [he, abs_of_pos (mul_pos hL hM)]
      _ ≤ _ := (abs_mul x y).le.trans (mul_le_mul_of_nonneg_left hy (abs_nonneg _))
  have hex := hx.antisymm (le_of_mul_le_mul_right habs hM)
  by_cases hsign : 0 ≤ x
  · rw [abs_of_nonneg hsign] at hex
    exact Or.inl ⟨hex, mul_left_cancel₀ hL.ne' (hex ▸ he)⟩
  · rw [abs_of_nonpos (le_of_not_ge hsign)] at hex
    have ex : x = -L := by linarith only [hex]
    refine Or.inr ⟨ex, mul_left_cancel₀ hL.ne' ?_⟩
    rw [ex] at he
    linarith only [he]

private theorem EndpointGrid.positive_input (g : EndpointGrid) {x : ℝ}
    (h : g.quantize x = g.level) : 0 < x :=
  g.threshold_pos.trans_le ((g.endpoint _).1 h).le

private theorem EndpointGrid.negative_input (g : EndpointGrid) {x : ℝ}
    (h : g.quantize x = -g.level) : x < 0 := by
  have he : g.quantize (-x) = g.level := by rw [g.odd, h, neg_neg]
  have hp := g.positive_input he
  linarith only [hp]

private theorem EndpointGrid.abs_clears (g : EndpointGrid) {x : ℝ}
    (h : g.quantize x = g.level ∨ g.quantize x = -g.level) : Clears g.closed g.threshold |x| := by
  apply (g.endpoint _).1
  rcases h with h | h
  · rwa [abs_of_pos (g.positive_input h)]
  · rw [abs_of_neg (g.negative_input h), g.odd, h, neg_neg]

/-- Saturation forces matched signs in each channel. Taking absolute values
therefore preserves each real contribution and clears both endpoint cells. -/
theorem endpoint_signs [Nonempty n] (g h : EndpointGrid) (K : Matrix n n ℝ) :
    EndpointAttainable g h K ↔ ∃ X Y : Matrix n n ℝ, X*Y = K ∧
      (∀ i j, Clears g.closed g.threshold (X i j)) ∧ (∀ j l, Clears h.closed h.threshold (Y j l)) := by
  constructor
  · rintro ⟨X,Y,hK,hr⟩
    let p : n := Classical.choice inferInstance
    have matched (i j l : n) :
        (g.quantize (X i j) = g.level ∧ h.quantize (Y j l) = h.level) ∨
        (g.quantize (X i j) = -g.level ∧ h.quantize (Y j l) = -h.level) := by
      apply endpoint_pair g.level_pos h.level_pos (g.bound _) (h.bound _)
      exact channel_eq_of_saturated_entry (U := X.map g.quantize) (V := Y.map h.quantize)
        i j l (g.level * h.level) (fun r ↦ product_cap (g.bound (X i r)) (h.bound (Y r l)))
        (by rw [hr]; rfl)
    refine ⟨X.map abs, Y.map abs, ?_, ?_, ?_⟩
    · rw [← hK]
      ext i l
      simp only [Matrix.mul_apply, Matrix.map_apply]
      apply Finset.sum_congr rfl
      intro j _
      rw [← abs_mul]
      rcases matched i j l with ⟨hx,hy⟩ | ⟨hx,hy⟩
      · exact abs_of_pos (mul_pos (g.positive_input hx) (h.positive_input hy))
      · exact abs_of_pos (mul_pos_of_neg_of_neg (g.negative_input hx) (h.negative_input hy))
    · intro i j
      exact g.abs_clears ((matched i j p).imp And.left And.left)
    · intro j l
      exact h.abs_clears ((matched p j l).imp And.right And.right)
  · rintro ⟨X,Y,hK,hX,hY⟩
    refine ⟨X,Y,hK,?_⟩
    ext i l
    simp [Matrix.mul_apply, fun i j ↦ (g.endpoint _).2 (hX i j),
      fun j l ↦ (h.endpoint _).2 (hY j l)]

private theorem clears_mul {g h : Bool} {t s x y : ℝ} (ht : 0 < t) (hs : 0 < s)
    (hx : Clears g t x) (hy : Clears h s y) : Clears (g && h) (t*s) (x*y) := by
  have hxp := ht.trans_le hx.le
  have hyp := hs.trans_le hy.le
  cases g <;> cases h
  · exact (mul_lt_mul_of_pos_right hx hs).trans (mul_lt_mul_of_pos_left hy hxp)
  · exact (mul_lt_mul_of_pos_right hx hs).trans_le (mul_le_mul_of_nonneg_left hy hxp.le)
  · exact (mul_le_mul_of_nonneg_right hx hs.le).trans_lt (mul_lt_mul_of_pos_left hy hxp)
  · exact mul_le_mul hx hy hs.le hxp.le

/-- Closed endpoint cells allow rescaling the least coefficient of each first
factor column exactly onto its boundary. -/
private theorem rescale_closed [Nonempty n] (X Y : Matrix n n ℝ) {s t : ℝ} (hs : 0 < s) (hX : Above X 0)
    (hm : ∀ i j l, s*t ≤ X i j * Y j l) :
    ∃ P Q : Matrix n n ℝ, P*Q=X*Y ∧ (∀ i j, s ≤ P i j) ∧ (∀ j l, t ≤ Q j l) := by
  classical
  have hh (j : n) : ∃ i, ∀ k, X i j ≤ X k j := Finite.exists_min (fun i ↦ X i j)
  choose i₀ hi₀ using hh
  let r (j : n) := s / X (i₀ j) j
  have hr (j : n) : 0 < r j := div_pos hs (hX _ _)
  refine ⟨Matrix.of (fun i j ↦ r j * X i j), Matrix.of (fun j l ↦ Y j l / r j), ?_, ?_, ?_⟩
  · ext i l
    simp only [Matrix.mul_apply, Matrix.of_apply]
    apply Finset.sum_congr rfl
    intro j _
    field_simp [(hr j).ne']
  · intro i j
    have he : r j * X (i₀ j) j = s := div_mul_cancel₀ _ (hX _ _).ne'
    exact he.symm.le.trans (mul_le_mul_of_nonneg_left (hi₀ j i) (hr j).le)
  · intro j l
    apply (le_div_iff₀ (hr j)).2
    change t * (s / X (i₀ j) j) ≤ Y j l
    rw [← mul_div_assoc, div_le_iff₀ (hX _ _)]
    linarith only [hm (i₀ j) j l]

/-- Rescaling each positive channel recovers the two endpoint cells. The floor
is inclusive exactly when both quantizers include their endpoint boundary. -/
theorem endpoint_channel_iff [Nonempty n] (g h : EndpointGrid) (K : Matrix n n ℝ) :
    EndpointAttainable g h K ↔ ∃ X Y : Matrix n n ℝ, X * Y = K ∧
      Above X 0 ∧ Above Y 0 ∧ ∀ i j l, Clears (g.closed && h.closed)
        (g.threshold * h.threshold) (X i j * Y j l) := by
  rw [endpoint_signs]
  constructor
  · rintro ⟨X, Y, hK, hX, hY⟩
    exact ⟨X, Y, hK, fun i j ↦ g.threshold_pos.trans_le (hX i j).le,
      fun j l ↦ h.threshold_pos.trans_le (hY j l).le,
      fun i j l ↦ clears_mul g.threshold_pos h.threshold_pos (hX i j) (hY j l)⟩
  · rintro ⟨X, Y, hK, hX, hY, hfloor⟩
    by_cases hc : g.closed && h.closed
    · obtain ⟨hg, hh⟩ := Bool.and_eq_true_iff.mp hc
      obtain ⟨P, Q, hpq, hp, hq⟩ := rescale_closed X Y g.threshold_pos hX
        (fun i j l ↦ (hfloor i j l).le)
      exact ⟨P, Q, hpq.trans hK, by simpa [Clears, hg] using hp,
        by simpa [Clears, hh] using hq⟩
    · have hstrict : ChannelAbove X Y (g.threshold * h.threshold) := by
        intro i j l
        simpa [Clears, hc] using hfloor i j l
      obtain ⟨P, Q, hpq, hp, hq⟩ := rescaleToEndpoints X Y g.threshold h.threshold
        g.threshold_pos h.threshold_pos hX hY hstrict
      exact ⟨P, Q, hpq.trans hK, fun i j ↦ clears_of_lt (hp i j),
        fun j l ↦ clears_of_lt (hq j l)⟩

/-- If either endpoint excludes its boundary, the positive factors can be
chosen strictly inside both cells, even for mixed tie rules. -/
theorem open_endpoint_factors [Nonempty n] (g h : EndpointGrid) (K : Matrix n n ℝ)
    (hopen : (g.closed && h.closed) = false) :
    EndpointAttainable g h K ↔ ∃ X Y : Matrix n n ℝ, X * Y = K ∧
      Above X g.threshold ∧ Above Y h.threshold := by
  rw [endpoint_channel_iff, endpointProduct_iff (k := n) K _ _ g.threshold_pos h.threshold_pos]
  simp only [hopen, Clears, Bool.false_eq_true, ↓reduceIte, ChannelAbove]

end FixedGridQuantization.Coupled
