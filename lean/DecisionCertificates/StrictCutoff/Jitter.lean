module

public import DecisionCertificates.StrictCutoff.JitterChallenge
public import DecisionCertificates.StrictCutoff.Label

/-! For peers, shifting u by η can increase the linear error term by
at most η/4 and decrease the absolute distance by at most η. Bounds
on the selected logit and the two tails then feed the label theorem. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve.Jitter

open Std Lean.Grind OrderedRing Field.IsOrdered Mass

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α]
    [OrderedRing α]

variable {i s u z : α} {w : Row α} {bit : Bool}

private theorem product {x y X Y : α} (hx : -X ≤ x ∧ x ≤ X) (hy : -Y ≤ y ∧ y ≤ Y) :
    -(X*Y) ≤ x*y ∧ x*y ≤ X*Y := by
  have := mul_nonneg (show 0 ≤ X+x by grind) (show 0 ≤ Y-y by grind)
  have := mul_nonneg (show 0 ≤ X-x by grind) (show 0 ≤ Y+y by grind)
  have := mul_nonneg (show 0 ≤ X+x by grind) (show 0 ≤ Y+y by grind)
  have := mul_nonneg (show 0 ≤ X-x by grind) (show 0 ≤ Y-y by grind)
  grind

private theorem slope (hi : 1 ≤ i) (bit : Bool) :
    -3 ≤ (base bit - 4)/i ∧ (base bit - 4)/i ≤ 0 := by
  have pos : 0 < i := by grind
  have : 1 ≤ (base bit : α) ∧ (base bit : α) ≤ 4 := by cases bit <;> simp [base] <;> grind
  constructor <;> rw [← mul_le_mul_iff_of_pos_right pos,
    Field.div_mul_cancel (Preorder.ne_of_gt pos)] <;> grind

theorem selected (h : Fit w i bit) (hi : 1 ≤ i) (hu : Near u i)
    (hz : -1/40 ≤ z ∧ z ≤ 1/40) :
    -1/2 + 3/4096 ≤ eval w u z - base bit ∧ eval w u z - base bit ≤ 1/2 - 3/4096 := by
  have hb := h.2.1
  have hc := h.2.2
  have := slope hi bit
  unfold b at hb
  unfold Near at hu
  have linear := product (show -(13/4) ≤ w.w1 + 2*i*w.w2 ∧ w.w1 + 2*i*w.w2 ≤ 13/4 by grind)
    (show -(1/4096) ≤ u-i ∧ u-i ≤ 1/4096 by grind)
  have bound : -(33/4) ≤ w.w2 ∧ w.w2 ≤ 33/4 := by grind
  have small : -(1/4096) ≤ u-i ∧ u-i ≤ 1/4096 := by grind
  have quad := product bound (product small small)
  have extra := product bound (show -(1/40) ≤ z ∧ z ≤ 1/40 by grind)
  have center := h.1
  unfold a eval at center
  unfold eval
  grind

private theorem distance (d : Nat) (near : Near u s)
    (hd : s-i = (d:α)+1 ∨ i-s = (d:α)+1) :
    (-((d:α)+1+1/4096) ≤ u-i ∧ u-i ≤ (d:α)+1+1/4096) ∧
    ((d:α)+1-1/4096)^2 ≤ (u-i)^2 := by
  have hn : (0:α) ≤ (d:α) := natCast_nonneg
  unfold Near at near
  refine ⟨by grind, ?_⟩
  let m := (d:α)+1-1/4096
  rcases hd with h | h
  · have := mul_nonneg (show 0 ≤ u-i-m by grind) (show 0 ≤ u-i+m by grind)
    grind
  · have := mul_nonneg (show 0 ≤ i-u-m by grind) (show 0 ≤ i-u+m by grind)
    grind

theorem other (h : Fit w i bit) (hi : 1 ≤ i) (hs : 1 ≤ s) (near : Near u s)
    (hz : -1/40 ≤ z ∧ z ≤ 1/40) {v : α} (hv : v ≤ 3 + 3/4096)
    (d : Nat) (hd : s-i = (d:α)+1 ∨ i-s = (d:α)+1) :
    eval w u z + v ≤ -1/32 - 7*(d:α) := by
  obtain ⟨box, lower⟩ := distance d near hd
  have hn : (0:α) ≤ (d:α) := natCast_nonneg
  have nn : 0 ≤ (d:α)^2 := sq_nonneg
  have slopeTerm := mul_nonpos_of_nonpos_of_nonneg (slope hi bit).2
    (show 0 ≤ u by unfold Near at near; grind)
  have hb := h.2.1
  have linear := (product (show -(1/4) ≤ b w i bit ∧ b w i bit ≤ 1/4 by grind) box).2
  have hc := h.2.2
  have extra := product (show -(33/4) ≤ w.w2 ∧ w.w2 ≤ 33/4 by grind)
    (show -(1/40) ≤ z ∧ z ≤ 1/40 by grind)
  have quad := mul_le_mul_of_nonneg_right hc.2 (show 0 ≤ (u-i)^2 from sq_nonneg)
  have center := h.1
  rw [expand w (show 0 < i by grind) u z bit]
  grind

variable {rows rest left right : List ι} {W : ι → Row α} {pos : ι → α} {bits : ι → Bool}
  {j t r : ι} {dv dc : ι → Nat} [DecidableEq ι]

theorem of_fit (E : Exp α) (h : Layout rows rest left right W pos j t r dv dc z)
    (ok : ∀ i ∈ r :: rest, Fit (W i) (pos i) (bits i))
    (near : Near u (pos r)) (change : ι → α) (flag : Bool)
    (cj : change j = 0) (ct : change t = 0) (bound : ∀ i ∈ rest, change i ≤ 3 + 3/4096)
    (at_r : -3/4096 ≤ base (bits r) + change r - base flag ∧
      base (bits r) + change r - base flag ≤ 3/4096) :
    Label.Separated (Label.truthAt E rows W t u z change) j t (r :: rest) flag := by
  have hp (k : ι) (hk : k ∈ r :: rest) : 1 ≤ pos k := by
    have := h.positions k hk
    have hn : (0:α) ≤ (dv k : α) := natCast_nonneg
    grind
  have hr := hp r List.mem_cons_self
  apply Label.of_bounds E h ok u change flag cj ct
  · have := selected (ok r List.mem_cons_self) hr near h.offsets
    grind
  intro i hi
  have ha := List.mem_cons_of_mem r hi
  exact other (ok i ha) (hp i ha) hr near h.offsets (bound i hi) _ (h.distances i hi)

theorem solve : Challenge ι α := by
  intro E rows rest left right W pos bits j t r dv dc u z h ok
  exact of_fit E h (fit ok)

variable [DecidableLT α]

theorem answer (E : Exp α) (h : Layout rows rest left right W pos j t r dv dc z)
    (ok : budget (r :: rest) W pos bits ≤ 1/16) (near : Near u (pos r))
    (y : ι) (hy : y ∈ rows) :
    decide (1/4 < Label.truthAt E rows W t u z (fun _ => 0) y) = Label.predict j t y (bits r) := by
  have sep := of_fit E h (fit ok) near (fun _ => 0) (bits r)
    rfl rfl (by intros; grind) (by grind)
  exact sep.answer h.partition y hy

/-- The guard can combine the head test with the neighborhood test.
An out-of-range feature requires fallback even if the head passed. -/
theorem checked (E : Exp α) (h : Layout rows rest left right W pos j t r dv dc z)
    (y : ι) (hy : y ∈ rows) (pass : Bool)
    (ok : pass = true → budget (r :: rest) W pos bits ≤ 1/16 ∧ Near u (pos r))
    (fallback : Unit → Bool)
    (correct : pass = false → fallback () =
      decide (1/4 < Label.truthAt E rows W t u z (fun _ => 0) y)) :
    (if pass then Label.predict j t y (bits r) else fallback ()) =
      decide (1/4 < Label.truthAt E rows W t u z (fun _ => 0) y) := by
  cases pass
  · exact correct rfl
  · exact (answer E h (ok rfl).1 (ok rfl).2 y hy).symm

end DecisionCertificates.StrictCutoff.Curve.Jitter
