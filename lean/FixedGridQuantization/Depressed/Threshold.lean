module

public import FixedGridQuantization.Coupled.EndpointSigns
public import FixedGridQuantization.Depressed.Optimization
public import FixedGridQuantization.Depressed.Witness
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

/-- The manuscript's supremum of exact positive channel minima is achieved. -/
theorem exact_floor {q δ : ℝ} (hsize : 2 ≤ Fintype.card n) (hδ : 0 < δ) (hδq : δ < q) :
    let k : ℝ := Fintype.card n
    IsGreatest {t : ℝ | ∃ X Y : Matrix n n ℝ, X*Y = twoLevel (-δ) q ∧
      Above X 0 ∧ Above Y 0 ∧ ∀ i j l, t ≤ X i j * Y j l}
      (((√(k*q-δ)-√((k-1)*δ))/k)^2) := by
  refine ⟨witness hsize hδ hδq, ?_⟩
  rintro t ⟨X,Y,hXY,hX,hY,ht⟩
  exact factor_bound hsize hδ hδq X Y hXY hX hY ht

theorem channelAbove_iff_floor {q δ t : ℝ} (hsize : 2 ≤ Fintype.card n)
    (hδ : 0 < δ) (hδq : δ < q) :
    (∃ X Y : Matrix n n ℝ, X*Y = twoLevel (-δ) q ∧ Above X 0 ∧ Above Y 0 ∧
      ChannelAbove X Y t) ↔
    let k : ℝ := Fintype.card n
    t < ((√(k*q-δ)-√((k-1)*δ))/k)^2 := by
  have hh := exact_floor (n := n) hsize hδ hδq
  constructor
  · rintro ⟨X,Y,hXY,hX,hY,ht⟩
    let v (p : n × n × n) := X p.1 p.2.1 * Y p.2.1 p.2.2
    obtain ⟨p,hp⟩ := Finite.exists_min v
    exact (ht p.1 p.2.1 p.2.2).trans_le (hh.2
      (show v p ∈ _ from ⟨X,Y,hXY,hX,hY,fun i j l ↦ hp (i,j,l)⟩))
  · intro ht
    obtain ⟨X,Y,hXY,hX,hY,hflo⟩ := hh.1
    exact ⟨X,Y,hXY,hX,hY,fun i j l ↦ ht.trans_le (hflo i j l)⟩

/-- The first squaring of the threshold, retaining the mixed radical term. -/
theorem floor_gt_iff_mixed {k q δ t : ℝ} (hk2 : 2 ≤ k) (hδ : 0 < δ) (hδq : δ < q)
    (ht : 0 ≤ t) :
    t < ((√(k*q-δ)-√((k-1)*δ))/k)^2 ↔ δ+k*t+2*√t*√((k-1)*δ)<q := by
  have hk : 0 < k := by linarith
  have hd : 0 < (k-1)*δ := mul_pos (by linarith) hδ
  have hdm : (k-1)*δ < k*q-δ := by linarith [mul_lt_mul_of_pos_left hδq hk]
  let a := √(k*q-δ)
  let b := √((k-1)*δ)
  let s := √t
  have ha : 0 ≤ a := Real.sqrt_nonneg _
  have hb : 0 ≤ b := Real.sqrt_nonneg _
  have hs : 0 ≤ s := Real.sqrt_nonneg _
  have hgap : b < a := Real.sqrt_lt_sqrt hd.le hdm
  have hf : t < ((a-b)/k)^2 ↔ k*s+b < a := by
    nth_rw 1 [← Real.sq_sqrt ht]
    rw [sq_lt_sq₀ hs (div_nonneg (sub_nonneg.mpr hgap.le) hk.le), lt_div_iff₀ hk]
    change s*k<a-b ↔ k*s+b<a
    constructor <;> intro h <;> linarith
  change t < ((a-b)/k)^2 ↔ δ+k*t+2*s*b<q
  rw [hf, ← sq_lt_sq₀ (add_nonneg (mul_nonneg hk.le hs) hb) ha]
  have he : (k*s+b)^2-a^2 = k*(δ+k*t+2*s*b-q) := by
    linear_combination k^2*Real.sq_sqrt ht + Real.sq_sqrt hd.le - Real.sq_sqrt (hd.trans hdm).le
  constructor
  · intro h
    have hneg : k*(δ+k*t+2*s*b-q)<0 := he ▸ sub_neg.mpr h
    linarith [neg_of_mul_neg_right hneg hk.le]
  · intro h
    have hneg := mul_neg_of_pos_of_neg hk (sub_neg.mpr h)
    linarith only [he,hneg]

private theorem mixed_iff_threshold {k q δ t : ℝ} (hk2 : 2 ≤ k) (hδ : 0 < δ)
    (ht : 0 < t) (htq : t < q/k) :
    δ+k*t+2*√t*√((k-1)*δ)<q ↔ δ < (√(q-t)-√(t*(k-1)))^2 := by
  have hk : 0 < k := by linarith
  have hkt : t*k < q := (lt_div_iff₀ hk).mp htq
  have hkt' : 0 ≤ k-1 := by linarith
  have hqt : 0 < q-t := by nlinarith [mul_nonneg ht.le hkt']
  let a := √(q-t)
  let b := √(t*(k-1))
  let e := √δ
  have ha : 0 ≤ a := Real.sqrt_nonneg _
  have hb : 0 ≤ b := Real.sqrt_nonneg _
  have he : 0 ≤ e := Real.sqrt_nonneg _
  have hgap : b < a := Real.sqrt_lt_sqrt (mul_nonneg ht.le hkt') (by linarith)
  have hprod : e*b = √t*√((k-1)*δ) := by
    dsimp [b,e]
    rw [Real.sqrt_mul ht.le, Real.sqrt_mul hkt']
    ring
  have hiden : (e+b)^2 - a^2 = δ + k*t + 2*√t*√((k-1)*δ) - q := by
    rw [mul_assoc 2, ← hprod]
    linear_combination Real.sq_sqrt hδ.le + Real.sq_sqrt (mul_nonneg ht.le hkt') - Real.sq_sqrt hqt.le
  change _ ↔ δ < (a-b)^2
  conv_rhs => lhs; rw [← Real.sq_sqrt hδ.le]
  rw [sq_lt_sq₀ he (sub_nonneg.mpr hgap.le)]
  calc
    _ ↔ (e+b)^2 < a^2 := by constructor <;> intro h <;> linarith only [hiden,h]
    _ ↔ e+b < a := sq_lt_sq₀ (add_nonneg he hb) ha
    _ ↔ _ := by change e+b<a ↔ e<a-b; constructor <;> intro h <;> linarith

/-- Strict endpoint rescaling and the depressed-diagonal threshold, for the
two actual endpoint levels whose product is t. -/
theorem endpoint_iff {q δ τX τY : ℝ} (hsize : 2 ≤ Fintype.card n) (hδ : 0 < δ)
    (hδq : δ < q) (hX : 0 < τX) (hY : 0 < τY) (htq : τX*τY < q/Fintype.card n) :
    (∃ X Y : Matrix n n ℝ, X*Y=twoLevel (-δ) q ∧ Above X τX ∧ Above Y τY) ↔
      δ < (√(q-τX*τY)-√(τX*τY*((Fintype.card n : ℝ)-1)))^2 := by
  have hk : 2 ≤ (Fintype.card n : ℝ) := by exact_mod_cast hsize
  rw [endpointProduct_iff _ _ _ hX hY, channelAbove_iff_floor hsize hδ hδq]
  exact (floor_gt_iff_mixed hk hδ hδq (mul_pos hX hY).le).trans
    (mixed_iff_threshold hk hδ (mul_pos hX hY) htq)

/-- For either open endpoint the sharp depressed-diagonal cutoff decides
attainability of the actual signed-grid rounded product in every dimension n ≥ 2. -/
theorem rounded_endpoint_iff (g h : Coupled.EndpointGrid) {q δ : ℝ}
    (hsize : 2 ≤ Fintype.card n) (hδ : 0 < δ) (hδq : δ < q)
    (hopen : (g.closed && h.closed) = false)
    (htq : g.threshold * h.threshold < q / Fintype.card n) :
    Coupled.EndpointAttainable g h (twoLevel (n := n) (-δ) q) ↔
      δ < (√(q - g.threshold * h.threshold) -
        √(g.threshold * h.threshold * ((Fintype.card n : ℝ) - 1))) ^ 2 :=
  (Coupled.open_endpoint_factors g h _ hopen).trans
    (endpoint_iff hsize hδ hδq g.threshold_pos h.threshold_pos htq)

/-- Exact ternary reachability, including the strict boundary tie. -/
theorem ternary_iff {q δ : ℝ} (hsize : 2 ≤ Fintype.card n) (hδ : 0 < δ)
    (hδq : δ < q) (htq : 1/4 < q/(Fintype.card n : ℝ)) :
    Attainable (twoLevel (n := n) (-δ) q) (allMaximum n) ↔
      δ < (√(q-1/4)-√((1/4)*((Fintype.card n : ℝ)-1)))^2 := by
  rw [allMaximum_iff_positiveFactors]
  simpa only [show (1/2 : ℝ)*(1/2)=1/4 by norm_num] using
    (endpoint_iff (τX := 1/2) (τY := 1/2) hsize hδ hδq (by norm_num) (by norm_num)
      (by norm_num at htq ⊢; exact htq))

end FixedGridQuantization.Depressed
