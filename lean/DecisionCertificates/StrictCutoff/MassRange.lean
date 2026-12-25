module

public import DecisionCertificates.StrictCutoff.Mass

/-! Normal-range bridge for a single guarded row. Each nonzero value to be
rounded in the scalar mass calculation, starting at the maximum minus a
logit, lies between 2^-1022 and 2^40. The mass lies between 2^-448 and 1.
Neither claim assumes an exponential oracle. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mass

open Std Lean.Grind OrderedRing Field.IsOrdered

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

attribute [local instance 100] Semiring.natCast

/-- Arithmetic hypotheses restricted to the range used here. The last
law is exact power-of-two scaling of an already rounded difference. -/
structure Binary64 (r : α → α) : Prop where
  zero : r 0 = 0
  one : r 1 = 1
  mono : ∀ {x y : α}, 0 ≤ x → x ≤ y → y ≤ (2:α)^40 → r x ≤ r y
  normal : ∀ {x : α}, 1 ≤ (2:α)^1022*x → x ≤ (2:α)^40 → Rounded r x
  scale : ∀ {x : α}, 1 ≤ (2:α)^110*x → x ≤ (2:α)^40 → r (r x / 512) = r x / 512

/-- The logit hypotheses used here. The gap is automatic for logits on
the 2^-110 lattice. No gap is required at an exact maximum, even a tie. -/
structure Row (m low z : α) : Prop where
  min : low ≤ z
  max : z ≤ m
  envelope : m-low ≤ (2:α)^40
  gap : z = m ∨ 1 ≤ (2:α)^110*(m-z)

variable {r : α → α} {a m low z x : α} {k n : Nat}

private theorem easy (step : Rounded r x) (hx : 0 ≤ x) :
    63/64*x ≤ r x ∧ r x ≤ 257/256*x := by
  obtain ⟨hl, hu⟩ := step
  unfold u at hl hu
  grind

private theorem Binary64.local_step (model : Binary64 r)
    (lo : x = 0 ∨ 1 ≤ (2:α)^1022*x) (hi : x ≤ (2:α)^40) : Rounded r x := by
  rcases lo with rfl | h
  · unfold Rounded
    rw [model.zero]
    grind
  · exact model.normal h hi

theorem Binary64.guarded (model : Binary64 r) (row : Row m low z) (span : r (m-low) ≤ 256) :
    Guarded r m low z := by
  obtain ⟨hmin, hmax, cap, gap⟩ := row
  refine ⟨hmin, hmax, model.mono (by grind) (by grind) cap, span,
    model.local_step (by grind) (by grind), ?_⟩
  unfold argument
  rcases gap with rfl | h
  · rw [show z-z = 0 by grind, model.zero, show (0 : α)/512 = 0 by grind, model.zero]
  · exact model.scale h (by grind)

private theorem arg_gap (g : Guarded r m low z) (row : Row m low z) :
    argument r m z = 0 ∨ 1 ≤ (2:α)^120*argument r m z := by
  have hz := row.max
  have gap := row.gap
  have h := easy g.subtract (by grind)
  rw [g.scale]
  rcases gap with he | he
  · left
    apply le_antisymm <;> grind
  · right
    grind

private theorem ratio_range (model : Binary64 r)
    (ha : 0 ≤ a) (ha' : a ≤ 1/2) (gap : a = 0 ∨ 1 ≤ (2:α)^120*a) (hk : k+1 ≤ 16) :
    let b := a / ((k+1 : Nat) : α)
    Rounded r b ∧ 0 ≤ r b ∧ (r b = 0 ∨ 1 ≤ (2:α)^125*r b) ∧
    r b ≤ 257/512 ∧ (1 ≤ k → r b ≤ 257/1024) := by
  let d : α := ((k+1 : Nat) : α)
  let b := a / d
  have hd : 1 ≤ d := by unfold d; grind
  have hi : d ≤ 16 := by
    have t := natCast_le_natCast_of_le (R := α) _ _ hk
    unfold d
    grind
  have pos : 0 < d := by grind
  have hb : 0 ≤ b := by
    rw [show b = a * d⁻¹ by unfold b; rw [Field.div_eq_mul_inv]]
    exact mul_nonneg ha (inv_nonneg_iff.mpr (le_of_lt pos))
  have fact : b*d = a := Field.div_mul_cancel (Preorder.ne_of_gt pos)
  have lower := mul_le_mul_of_nonneg_left hd hb
  have upper := mul_le_mul_of_nonneg_left hi hb
  have step : Rounded r b := model.local_step (by grind) (by grind)
  have hround := easy step hb
  refine ⟨step, ?_, ?_, ?_, ?_⟩
  · change 0 ≤ r b
    grind
  · change r b = 0 ∨ 1 ≤ (2:α)^125*r b
    grind
  · change r b ≤ 257/512
    grind
  · intro h
    change r b ≤ 257/1024
    have lowerCast := natCast_le_natCast_of_le (R := α) _ _ h
    have h₂ := mul_le_mul_of_nonneg_left (show 2 ≤ d by unfold d; grind) hb
    grind

/-- The p ≤ 7/5 invariant applies to denominators at least 2. Only
the outermost update needs the weaker upper bound 7/4. -/
theorem Binary64.horner_range (model : Binary64 r) (ha : 0 ≤ a) (ha' : a ≤ 1/2)
    (gap : a = 0 ∨ 1 ≤ (2:α)^120*a) (size : k+n ≤ 16) :
    HornerSteps r a k n ∧ 1 ≤ horner r a k n ∧ horner r a k n ≤ 7/4 ∧
    (1 ≤ k → horner r a k n ≤ 7/5) := by
  induction n generalizing k with
  | zero =>
    rw [horner, HornerSteps]
    grind
  | succ n ih =>
    obtain ⟨steps, lo, _, hi⟩ := ih (k := k+1) (by omega)
    have top := hi (by omega)
    obtain ⟨divOp, tnn, tgap, thi, thi'⟩ := ratio_range model ha ha' gap
      (show k+1 ≤ 16 by omega)
    let t := r (a / ((k+1 : Nat) : α))
    let p := horner r a (k+1) n
    have lower := mul_le_mul_of_nonneg_left lo tnn
    have upper := mul_le_mul_of_nonneg_left top tnn
    have mulOp : Rounded r (t*p) := model.local_step (by grind) (by grind)
    have mulR := easy mulOp (by grind)
    have addOp : Rounded r (1+r (t*p)) := model.normal (by grind) (by grind)
    have addR := easy addOp (by grind)
    have one : 1 ≤ r (1+r (t*p)) := by
      have h := model.mono (x := 1) (y := 1+r (t*p)) zero_le_one (by grind) (by grind)
      rwa [model.one] at h
    rw [HornerSteps, horner]
    exact ⟨⟨steps, divOp, mulOp, addOp⟩, one, by grind, by grind⟩

private theorem reciprocal_range (model : Binary64 r) (lo : 1 ≤ x) (hi : x ≤ 7/4) :
    Rounded r (1/x) ∧ 9/16 ≤ r (1/x) ∧ r (1/x) ≤ 1 := by
  have hx := lt_of_lt_of_le zero_lt_one lo
  have lower : 4/7 ≤ 1/x := by
    rw [Field.div_eq_mul_inv (a := 1) (b := x), le_mul_inv_iff_mul_le _ _ hx]
    grind
  have upper : 1/x ≤ 1 := by
    rw [← mul_le_mul_iff_of_pos_right hx, Field.div_mul_cancel (Preorder.ne_of_gt hx)]
    grind
  have inv : Rounded r (1/x) := model.normal (by grind) (by grind)
  have bounds := easy inv (by grind)
  have cap := model.mono (by grind) upper (by grind)
  rw [model.one] at cap
  exact ⟨inv, by grind, cap⟩

private structure Between (r : α → α) (z : α) (n : Nat) (l : α) : Prop where
  steps : SquareSteps r z n
  lo : l ≤ squares r z n
  hi : squares r z n ≤ 1

private theorem Between.next {l : α} (s : Between r z n l) (model : Binary64 r)
    (l' : α) (pos : 0 ≤ l) (normal : 1 ≤ (2:α)^1022*(l*l)) (ok : l' ≤ 63/64*(l*l)) :
    Between r z (n+1) l' := by
  have nn := le_trans pos s.lo
  have lo := le_trans (mul_le_mul_of_nonneg_right s.lo pos)
    (mul_le_mul_of_nonneg_left s.lo nn)
  have hw := mul_le_mul_of_nonneg_left s.hi nn
  have hi := s.hi
  let p := squares r z n
  have step : Rounded r (p*p) := model.normal (by grind) (by grind)
  have lower := easy step (mul_nonneg nn nn)
  have cap := model.mono (mul_nonneg nn nn) (show p*p ≤ 1 by grind) (by grind)
  rw [model.one] at cap
  refine ⟨?_, ?_, ?_⟩
  · rw [SquareSteps]
    exact ⟨s.steps, step⟩
  · rw [squares]
    grind
  · rw [squares]
    exact cap

/-- Lower bounds at successive iterations. Three initial steps pay for
enough slack to double the exponent at each remaining step. -/
private theorem square_range (model : Binary64 r) (lo : 9/16 ≤ z) (hi : z ≤ 1) :
    SquareSteps r z 9 ∧ 1 ≤ (2:α)^448*squares r z 9 ∧ squares r z 9 ≤ 1 := by
  have a : Between r z 0 (9/16) := ⟨by rw [SquareSteps]; trivial, lo, hi⟩
  have b := a.next model (31/100) (by grind) (by grind) (by grind)
  have c := b.next model (3/32) (by grind) (by grind) (by grind)
  have d := c.next model (17/16/(2:α)^7) (by grind) (by grind) (by grind)
  have e := d.next model (17/16/(2:α)^14) (by grind) (by grind) (by grind)
  have f := e.next model (17/16/(2:α)^28) (by grind) (by grind) (by grind)
  have g := f.next model (17/16/(2:α)^56) (by grind) (by grind) (by grind)
  have h := g.next model (17/16/(2:α)^112) (by grind) (by grind) (by grind)
  have i := h.next model (17/16/(2:α)^224) (by grind) (by grind) (by grind)
  have j := i.next model (17/16/(2:α)^448) (by grind) (by grind) (by grind)
  have := j.lo
  exact ⟨j.steps, by grind, j.hi⟩

/-- The local obligations of the scalar theorem are consequences of one
normal-range arithmetic model and the guarded lattice hypotheses. -/
theorem Binary64.range (model : Binary64 r) (row : Row m low z) (span : r (m-low) ≤ 256) :
    Guarded r m low z ∧ KernelSteps r (argument r m z) ∧
    1 ≤ (2:α)^448*mass r m z ∧ mass r m z ≤ 1 := by
  have hg := model.guarded row span
  obtain ⟨ha, ha', _, _⟩ := hg.bounds
  obtain ⟨steps, lo, hi, _⟩ := model.horner_range ha ha' (arg_gap hg row)
    (show 0+16 ≤ 16 by decide)
  obtain ⟨inv, lo', hi'⟩ := reciprocal_range model lo hi
  obtain ⟨sq, bot, top⟩ := square_range model lo' hi'
  exact ⟨hg, ⟨steps, inv, sq⟩, bot, top⟩

theorem Binary64.logit_bound (model : Binary64 r) (E : Exp α) (row : Row m low z)
    (span : r (m-low) ≤ 256) {radius : α} (hx : x ≤ z + radius) (hz : z ≤ x + radius) :
    Near E (mass r m z) (E.exp (x-m)) (tolerance α + radius) := by
  obtain ⟨hg, steps, _⟩ := model.range row span
  exact Mass.logit_bound E hg steps hx hz

omit [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
/-- Every maximum, including tied maxima, produces an exact unit mass. -/
theorem Binary64.anchor (model : Binary64 r) (m : α) : mass r m m = 1 := by
  have poly (n k : Nat) : horner r 0 k n = 1 := by
    induction n generalizing k with
    | zero => rw [horner]
    | succ n ih =>
      rw [horner]
      simp only [ih, Field.div_eq_mul_inv, Semiring.zero_mul, model.zero,
        Semiring.add_zero, model.one]
  have sq (n : Nat) : squares r 1 n = 1 := by
    induction n with
    | zero => rw [squares]
    | succ n ih =>
      rw [squares]
      simp only [ih, Semiring.one_mul, model.one]
  have arg : argument r m m = 0 := by
    rw [argument, show m-m = 0 by grind, model.zero, Field.div_eq_mul_inv,
      Semiring.zero_mul, model.zero]
  rw [mass]
  simp only [arg, poly, Field.div_eq_mul_inv, Field.inv_one, Semiring.one_mul, model.one, sq]

end DecisionCertificates.StrictCutoff.Mass
