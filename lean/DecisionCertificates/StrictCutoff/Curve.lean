module

public import DecisionCertificates.StrictCutoff.CurveChallenge
public import DecisionCertificates.StrictCutoff.Template

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Mass

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α]
    [OrderedRing α] [DecidableEq ι]
variable {x s i z u : α} {w : Row α} {bit : Bool}

theorem expand (w : Row α) {i : α} (hi : 0 < i) (s z : α) (bit : Bool) :
    eval w s z =
      4 + (base bit - 4)/i*s - 8*(s-i)^2 +
      a w i bit + b w i bit*(s-i) + (w.w2+8)*(s-i)^2 + w.w2*z := by
  have : (base bit-4)/i*i = base bit-4 := Field.div_mul_cancel (Preorder.ne_of_gt hi)
  unfold eval a b
  simp only [eval]
  grind

private theorem small (h : x^2 ≤ 1/16) : -1/4 ≤ x ∧ x ≤ 1/4 := by
  have h1 : 0 ≤ (x-1/4)^2 := sq_nonneg
  have h2 : 0 ≤ (x+1/4)^2 := sq_nonneg
  grind

def Fit (w : Row α) (i : α) (bit : Bool) : Prop :=
  (-1/4 ≤ a w i bit ∧ a w i bit ≤ 1/4) ∧
  (-1/4 ≤ b w i bit ∧ b w i bit ≤ 1/4) ∧
  (-1/4 ≤ w.w2+8 ∧ w.w2+8 ≤ 1/4)

private theorem positive (w : Row α) (i : α) (bit : Bool) :
    0 ≤ error w i bit := by
  unfold error
  have : 0 ≤ (a w i bit)^2 := sq_nonneg
  have : 0 ≤ (b w i bit)^2 := sq_nonneg
  have : 0 ≤ (w.w2+8)^2 := sq_nonneg
  grind

omit [DecidableEq ι] in
theorem fit {l : List ι} {W : ι → Row α} {pos : ι → α} {bits : ι → Bool}
    (h : budget l W pos bits ≤ 1/16) (j : ι) (hj : j ∈ l) :
    Fit (W j) (pos j) (bits j) := by
  have nn (t : List ι) : 0 ≤ budget t W pos bits := by
    induction t with
    | nil => simp [budget, total]
    | cons k t ih =>
      simp only [budget, total, List.map_cons, List.sum_cons] at ih ⊢
      have := positive (W k) (pos k) (bits k)
      grind
  have he : error (W j) (pos j) (bits j) ≤ budget l W pos bits := by
    clear h
    induction l with
    | nil => contradiction
    | cons k t ih =>
      have h₁ := positive (W k) (pos k) (bits k)
      have h₂ := nn t
      simp only [budget, total, List.map_cons, List.sum_cons] at h₂ ih ⊢
      rcases List.mem_cons.mp hj with rfl | ht
      · grind
      · have := ih ht
        grind
  have hd := le_trans he h
  have : 0 ≤ (a (W j) (pos j) (bits j))^2 := sq_nonneg
  have : 0 ≤ (b (W j) (pos j) (bits j))^2 := sq_nonneg
  have : 0 ≤ ((W j).w2+8)^2 := sq_nonneg
  unfold error at hd
  exact ⟨small (by grind), small (by grind), small (by grind)⟩

private theorem slope_nonpos (hi : 0 < i) (bit : Bool) (hs : 0 ≤ s) :
    (base bit-4)/i*s ≤ 0 := by
  have hb : (base bit : α) ≤ 4 := by unfold base; split <;> grind
  have hn : 0 ≤ -((base bit-4)/i) := by
    rw [← mul_le_mul_iff_of_pos_right hi, Semiring.zero_mul, Ring.neg_mul,
      Field.div_mul_cancel (Preorder.ne_of_gt hi)]
    grind
  have := mul_nonneg hn hs
  grind

private theorem linear_cost (hx : -1/4 ≤ x ∧ x ≤ 1/4) (ht : 1 ≤ s ∨ s ≤ -1) :
    x*s ≤ 1/4*s^2 := by
  rcases ht with left | right
  · have := mul_nonneg (show 0 ≤ s by grind) (show 0 ≤ s/4-x by grind)
    grind
  · have := mul_nonneg (show 0 ≤ -s by grind) (show 0 ≤ x-s/4 by grind)
    grind

private theorem extra (hc : -1/4 ≤ x+8 ∧ x+8 ≤ 1/4) (hz : -1/40 ≤ z ∧ z ≤ 1/40) :
    -33/160 ≤ x*z ∧ x*z ≤ 33/160 := by
  have h1 := mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ z+1/40 by grind)
  have h2 := mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ 1/40-z by grind)
  grind

theorem own (h : Fit w i bit) (hz : -1/40 ≤ z ∧ z ≤ 1/40) :
    -1/2 ≤ eval w i z - base bit ∧ eval w i z - base bit ≤ 1/2 := by
  have e := extra h.2.2 hz
  have k := h.1
  unfold a eval at *
  grind

private theorem off (h : Fit w i bit) (hi : 0 < i) (hs : 0 ≤ s)
    (hd : 1 ≤ s-i ∨ s-i ≤ -1) :
    eval w s z ≤ 4 + 1/4 - 30/4*(s-i)^2 + w.w2*z := by
  have h1 := slope_nonpos hi bit hs
  have h2 := linear_cost h.2.1 hd
  have h3 := mul_le_mul_of_nonneg_right h.2.2.2 (show 0 ≤ (s-i)^2 from sq_nonneg)
  have h0 := h.1
  rw [expand w hi s z bit]
  grind

theorem valid_bound (h : Fit w i bit) (d : Nat) (hd : i = (d:α)+1) :
    eval w 0 0 ≤ -3 - 7*(d:α) := by
  have hn : (0:α) ≤ (d:α) := natCast_nonneg
  have hi : 0 < i := by grind
  have hb := off (z := (0:α)) h hi (le_refl 0) (by grind)
  have nn : 0 ≤ (d:α)^2 := sq_nonneg
  rw [show ((0:α)-i)^2 = (d:α)^2 + 2*(d:α)+1 by grind, Semiring.mul_zero] at hb
  grind

theorem other_bound (h : Fit w i bit) (hi : 0 < i) (hs : 0 ≤ s)
    (hz : -1/40 ≤ z ∧ z ≤ 1/40) (hu : u ≤ 3)
    (d : Nat) (hd : s-i = (d:α)+1 ∨ i-s = (d:α)+1) :
    eval w s z + u ≤ -1/32 - 7*(d:α) := by
  have hn : (0:α) ≤ (d:α) := natCast_nonneg
  have hb := off (z := z) h hi hs (by grind)
  have e := extra h.2.2 hz
  have nn : 0 ≤ (d:α)^2 := sq_nonneg
  have eqn : (s-i)^2 = (d:α)^2 + 2*(d:α)+1 := by grind
  rw [eqn] at hb
  grind

variable {rows rest left right : List ι} {W : ι → Row α} {pos : ι → α}
  {bits : ι → Bool} {j t y : ι} {dv dc : ι → Nat}

theorem of_fit (E : Exp α) (h : Layout rows rest left right W pos j t y dv dc z)
    (ok : ∀ i ∈ y :: rest, Fit (W i) (pos i) (bits i))
    (change : ι → α) (flag : Bool)
    (cj : change j = 0) (ct : change t = 0) (bound : ∀ i ∈ rest, change i ≤ 3)
    (at_y : base (bits y) + change y = base flag) :
    let S := truth E rows W pos y t z change
    (flag = true → 1/4 < S) ∧ (flag = false → S < 1/4) := by
  let candidate i := eval (W i) (pos y) z + change i
  let valid i := (W i).w0
  have aj : candidate j = 2 := by simp [candidate, h.high, cj, eval, Semiring.mul_zero, Semiring.add_zero]
  have at0 : candidate t = 0 := by simp [candidate, h.low, ct, eval, Semiring.mul_zero, Semiring.add_zero]
  have bj : valid j = 2 := by simp [valid, h.high]
  have bt : valid t = 0 := by simp [valid, h.low]
  have hp (r : ι) (hr : r ∈ y :: rest) : 0 < pos r := by
    have := h.positions r hr
    have hn : (0:α) ≤ (dv r : α) := natCast_nonneg
    grind
  have vb (r : ι) (hr : r ∈ y :: rest) : valid r ≤ -3 - 7 * (dv r : α) := by
    have hb := valid_bound (ok r hr) (dv r) (h.positions r hr)
    simpa only [valid, eval, Semiring.zero_mul, show (0:α)^2 = 0 by grind, Semiring.add_zero] using hb
  have cb (r : ι) (hr : r ∈ rest) : candidate r ≤ -1/32 - 7 * (dc r : α) := by
    have ha := List.mem_cons_of_mem y hr
    exact other_bound (ok r ha) (hp r ha) (le_of_lt (hp y List.mem_cons_self))
      h.offsets (bound r hr) _ (h.distances r hr)
  have ans := Template.of_distances E rows rest left right candidate valid j t y dv dc
    h.distinct h.partition h.sides aj at0 bj bt h.vn vb h.ln h.rn cb
  have middle := own (ok y List.mem_cons_self) h.offsets
  constructor
  · intro yes
    apply ans.2
    change eval (W y) (pos y) z + change y ≤ 3/2
    rw [yes, show (base true : α) = 1 by rfl] at at_y
    grind
  · intro no
    apply ans.1
    change 7/2 ≤ eval (W y) (pos y) z + change y
    rw [no, show (base false : α) = 4 by rfl] at at_y
    grind


theorem solve : Challenge ι α := by
  intro E rows rest left right W pos bits j t y dv dc z h ok
  exact of_fit E h (fit ok)

variable [DecidableLT α]

theorem answer (E : Exp α) (h : Layout rows rest left right W pos j t y dv dc z)
    (ok : budget (y :: rest) W pos bits ≤ 1/16) :
    decide (1/4 < truth E rows W pos y t z (fun _ => 0)) = bits y := by
  have H := solve E _ _ _ _ _ _ _ _ _ _ _ _ _ h ok (fun _ => 0) (bits y)
    rfl rfl (by intros; grind) (Semiring.add_zero _)
  cases eq : bits y with
  | true => exact decide_eq_true (H.1 eq)
  | false => exact decide_eq_false (not_lt_of_ge (le_of_lt (H.2 eq)))

/-- The shared Boolean records the matrix test. Its failure grants no
decisions and requires the fallback on the original input. -/
theorem checked (E : Exp α) (h : Layout rows rest left right W pos j t y dv dc z)
    (pass : Bool) (ok : pass = true → budget (y :: rest) W pos bits ≤ 1/16)
    (fallback : Unit → Bool)
    (correct : pass = false → fallback () = decide (1/4 < truth E rows W pos y t z (fun _ => 0))) :
    (if pass then bits y else fallback ()) = decide (1/4 < truth E rows W pos y t z (fun _ => 0)) := by
  cases pass
  · exact correct rfl
  · exact (answer E h (ok rfl)).symm

end DecisionCertificates.StrictCutoff.Curve
