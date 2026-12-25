module

/-! Multiplicative error bounds over an ordered field. For the real exponential
we need only its value at zero, the addition formula and the tangent at zero.
The budget is additive in the exponent. Zero is allowed on both sides. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mass

open Std Lean.Grind OrderedRing Field.IsOrdered

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

/-- Elementary exponential laws, independently of how a fast mass is formed. -/
structure Exp (α : Type) [Field α] [LE α] where
  exp : α → α
  zero : exp 0 = 1
  add : ∀ x y, exp (x + y) = exp x * exp y
  tangent : ∀ x, 1 + x ≤ exp x

structure Near (E : Exp α) (x y c : α) : Prop where
  left : 0 ≤ x
  right : 0 ≤ y
  cost : 0 ≤ c
  upper : x ≤ y * E.exp c
  lower : y ≤ x * E.exp c

/-- Unit roundoff and a slightly larger charge for a single rounding. -/
def u (α : Type) [Field α] : α := 1 / 9007199254740992
def δ (α : Type) [Field α] : α := 17 / 144115188075855872

/-- Relative arithmetic model. The condition is needed at the actual
nonnegative operand of each elementary rounding, including exact zero. -/
def Rounded (r : α → α) (x : α) : Prop :=
  (1 - u α) * x ≤ r x ∧ r x ≤ (1 + u α) * x

variable {E : Exp α} {x y z c d : α} {r : α → α}

theorem u_pos : (0 : α) < u α := by unfold u; grind
theorem δ_ge : u α ≤ δ α := by unfold u δ; grind
theorem δ_pos : (0 : α) < δ α := lt_of_lt_of_le u_pos δ_ge

omit [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
theorem Exp.inv (E : Exp α) (x : α) : E.exp (-x) = (E.exp x)⁻¹ := by
  apply Field.eq_inv_of_mul_eq_one
  rw [← E.add, Ring.neg_add_cancel, E.zero]

theorem Exp.one_le (E : Exp α) (h : 0 ≤ x) : 1 ≤ E.exp x := by
  have := E.tangent x
  grind

theorem Exp.pos (E : Exp α) (x : α) : 0 < E.exp x := by
  rcases le_total (a := 0) (b := x) with h | h
  · exact lt_of_lt_of_le zero_lt_one (E.one_le h)
  · apply inv_pos_iff.mp
    rw [← E.inv]
    exact lt_of_lt_of_le zero_lt_one (E.one_le (by grind))

theorem Exp.mono (E : Exp α) (h : x ≤ y) : E.exp x ≤ E.exp y := by
  have he := mul_le_mul_of_nonneg_left (E.one_le (show 0 ≤ y - x by grind))
    (le_of_lt (E.pos x))
  rwa [Semiring.mul_one, ← E.add, show x + (y - x) = y by grind] at he

omit [LT α] [LawfulOrderLT α] [OrderedRing α] in
theorem Near.refl (E : Exp α) (hx : 0 ≤ x) : Near E x x 0 := by
  have h : x ≤ x * E.exp 0 := by rw [E.zero, Semiring.mul_one]; exact le_refl _
  exact ⟨hx, hx, le_refl _, h, h⟩

omit [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
theorem Near.symm (h : Near E x y c) : Near E y x c :=
  ⟨h.right, h.left, h.cost, h.lower, h.upper⟩

theorem Near.weaken (h : Near E x y c) (hc : c ≤ d) : Near E x y d :=
  ⟨h.left, h.right, le_trans h.cost hc,
    le_trans h.upper (mul_le_mul_of_nonneg_left (E.mono hc) h.right),
    le_trans h.lower (mul_le_mul_of_nonneg_left (E.mono hc) h.left)⟩

theorem Near.trans (h : Near E x y c) (g : Near E y z d) : Near E x z (c+d) := by
  refine ⟨h.left, g.right, ?_, ?_, ?_⟩
  · have := h.cost
    have := g.cost
    grind
  · have m := le_trans h.upper (mul_le_mul_of_nonneg_right g.upper (le_of_lt (E.pos c)))
    rwa [Semiring.mul_assoc, ← E.add, Semiring.add_comm d] at m
  · have m := le_trans g.lower (mul_le_mul_of_nonneg_right h.lower (le_of_lt (E.pos d)))
    rwa [Semiring.mul_assoc, ← E.add] at m

theorem Near.add {a b : α} (h : Near E x y c) (g : Near E a b c) :
    Near E (x+a) (y+b) c := by
  refine ⟨?_, ?_, h.cost, ?_, ?_⟩
  · have := h.left
    have := g.left
    grind
  · have := h.right
    have := g.right
    grind
  · rw [Semiring.right_distrib]
    exact OrderedAdd.add_le_add h.upper g.upper
  · rw [Semiring.right_distrib]
    exact OrderedAdd.add_le_add h.lower g.lower

private theorem mul_bound {a b : α} (h : Near E x y c) (g : Near E a b d) :
    x*a ≤ y*b * E.exp (c+d) := by
  have m := le_trans (mul_le_mul_of_nonneg_right h.upper g.left)
    (mul_le_mul_of_nonneg_left g.upper (mul_nonneg h.right (le_of_lt (E.pos c))))
  rw [E.add]
  grind

theorem Near.mul {a b : α} (h : Near E x y c) (g : Near E a b d) :
    Near E (x*a) (y*b) (c+d) := by
  refine ⟨mul_nonneg h.left g.left, mul_nonneg h.right g.right,
    ?_, mul_bound h g, mul_bound h.symm g.symm⟩
  have := h.cost
  have := g.cost
  grind

theorem Near.pos (h : Near E x y c) (hy : 0 < y) : 0 < x := by
  have hi := lt_of_lt_of_le hy h.lower
  rw [← mul_lt_mul_iff_of_pos_right (E.pos c), Semiring.zero_mul]
  exact hi

theorem Near.div {a b : α} (h : Near E x y c) (g : Near E a b d) (hb : 0 < b) :
    Near E (x/a) (y/b) (c+d) := by
  have ha := g.pos hb
  have ar := le_of_lt (inv_pos_iff.mpr ha)
  have br := le_of_lt (inv_pos_iff.mpr hb)
  rw [Field.div_eq_mul_inv, Field.div_eq_mul_inv]
  apply h.mul
  refine ⟨ar, br, g.cost, ?_, ?_⟩
  · rw [CommRing.mul_comm, le_mul_inv_iff_mul_le _ _ hb, CommRing.mul_comm,
      ← mul_le_mul_iff_of_pos_right ha, Semiring.mul_assoc,
      Field.inv_mul_cancel (Preorder.ne_of_gt ha), Semiring.mul_one, CommRing.mul_comm]
    exact g.lower
  · rw [CommRing.mul_comm, le_mul_inv_iff_mul_le _ _ ha, CommRing.mul_comm,
      ← mul_le_mul_iff_of_pos_right hb, Semiring.mul_assoc,
      Field.inv_mul_cancel (Preorder.ne_of_gt hb), Semiring.mul_one, CommRing.mul_comm]
    exact g.upper

theorem Near.exp (E : Exp α) (hl : y ≤ x+c) (hu : x ≤ y+c) :
    Near E (E.exp x) (E.exp y) c := by
  refine ⟨le_of_lt (E.pos x), le_of_lt (E.pos y), by grind, ?_, ?_⟩
  · rw [← E.add]; exact E.mono hu
  · rw [← E.add]; exact E.mono hl

private theorem loss (E : Exp α) (hx : 0 ≤ x) (h : (1-u α)*x ≤ y) :
    x ≤ y * E.exp (δ α) := by
  have hl : 1 ≤ (1-u α) * (1+δ α) := by unfold u δ; grind
  have hu : 0 ≤ 1-u α := by unfold u; grind
  have hb := le_trans hl (mul_le_mul_of_nonneg_left (E.tangent _) hu)
  have hi := mul_le_mul_of_nonneg_left hb hx
  rw [Semiring.mul_one, ← Semiring.mul_assoc, CommRing.mul_comm x] at hi
  exact le_trans hi (mul_le_mul_of_nonneg_right h (le_of_lt (E.pos _)))

theorem Near.of_loss (E : Exp α) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hl : (1-u α)*x ≤ y) (hu : (1-u α)*y ≤ x) : Near E x y (δ α) :=
  ⟨hx, hy, le_of_lt δ_pos, loss E hx hl, loss E hy hu⟩

theorem Rounded.near (h : Rounded r x) (E : Exp α) (hx : 0 ≤ x) :
    Near E (r x) x (δ α) := by
  have hu : 0 ≤ 1-u α := by unfold u; grind
  refine Near.of_loss E (le_trans (mul_nonneg hu hx) h.1) hx ?_ h.1
  have hm : (1-u α)*(1+u α) ≤ 1 := by unfold u; grind
  have hi := mul_le_mul_of_nonneg_left h.2 hu
  rw [← Semiring.mul_assoc] at hi
  simpa [Semiring.one_mul] using le_trans hi (mul_le_mul_of_nonneg_right hm hx)

end DecisionCertificates.StrictCutoff.Mass
