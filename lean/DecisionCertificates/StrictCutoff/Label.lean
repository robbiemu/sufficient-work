module

public import DecisionCertificates.StrictCutoff.LabelChallenge
public import DecisionCertificates.StrictCutoff.CurveLinear

/-! After clearing the candidate denominator D, only the term −D r_y
depends on the example label. Here r = q − e_t. We bound the remaining
numerator once and reuse it for every label, including j and t. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Mass

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α]
  [OrderedRing α]

namespace Label

open Mean Overlap

variable {rows ordinary : List ι} {j t s : ι} {a b : ι → α}

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
private theorem permute {l r : List ι} (h : l.Perm r) (f : ι → α) :
    total l f = total r f :=
  (h.map f).foldr_eq' (f := (· + ·)) (by intros; grind) 0

private theorem mass_range (E : Exp α) (l : List ι) (a : ι → α) :
    0 ≤ total l (masses E a) ∧ ∀ i ∈ l, E.exp (a i) ≤ total l (masses E a) := by
  induction l with
  | nil => exact ⟨le_refl _, by simp⟩
  | cons k l ih =>
    change 0 ≤ E.exp (a k) + total l (masses E a) ∧
      ∀ i ∈ k :: l, E.exp (a i) ≤ E.exp (a k) + total l (masses E a)
    have := E.pos (a k)
    refine ⟨by grind, ?_⟩
    intro i hi
    rcases List.mem_cons.mp hi with rfl | h
    · grind
    · have := ih.2 i h
      grind

private theorem denominator (E : Exp α) (partition : rows.Perm (j :: t :: ordinary))
    (aj : a j = 2) (at0 : a t = 0) :
    total rows (masses E a) = E.exp 2 + 1 + total ordinary (masses E a) ∧
    8 < total rows (masses E a) := by
  rw [permute partition]
  change E.exp (a j) + (E.exp (a t) + total ordinary (masses E a)) = _ ∧
    8 < E.exp (a j) + (E.exp (a t) + total ordinary (masses E a))
  rw [aj, at0, E.zero]
  have := (mass_range E ordinary a).1
  have := Template.seven_lt_exp_two E
  grind

private theorem dot_range (E : Exp α) (a r : ι → α)
    (box : ∀ i ∈ ordinary, 0 ≤ r i ∧ r i ≤ 1/48) :
    0 ≤ dot ordinary r (masses E a) ∧
      dot ordinary r (masses E a) ≤ 1/48 * total ordinary (masses E a) := by
  induction ordinary with
  | nil => simp [dot, total, Semiring.mul_zero]
  | cons k l ih =>
    obtain ⟨lo, hi⟩ := box k List.mem_cons_self
    obtain ⟨tl, tu⟩ := ih fun i hi => box i (List.mem_cons_of_mem k hi)
    have hp := le_of_lt (E.pos (a k))
    change 0 ≤ r k * E.exp (a k) + dot l r (masses E a) ∧
      _ ≤ 1/48 * (E.exp (a k) + total l (masses E a))
    rw [Semiring.left_distrib]
    exact ⟨by have := mul_nonneg lo hp; grind,
      OrderedAdd.add_le_add (mul_le_mul_of_nonneg_right hi hp) tu⟩

variable [DecidableEq ι]

private theorem validation (E : Exp α) (distinct : rows.Nodup)
    (partition : rows.Perm (j :: t :: ordinary)) (bj : b j = 2) (bt : b t = 0)
    (small : total ordinary (masses E b) ≤ 1/6) :
    let q := normalize rows (masses E b)
    let r := fun i => q i - oneHot t i
    total rows q = 1 ∧ (6/7 < r j ∧ r j ≤ 1) ∧ (-1 ≤ r t ∧ r t < -7/8) ∧
    ∀ i ∈ ordinary, 0 ≤ r i ∧ r i ≤ 1/48 := by
  intro q r
  obtain ⟨mass, lower⟩ := denominator E partition bj bt
  have pos : 0 < total rows (masses E b) := by grind
  have cancel (i : ι) : q i * total rows (masses E b) = E.exp (b i) :=
    Field.div_mul_cancel (Preorder.ne_of_gt pos)
  obtain ⟨nn, bounded⟩ := mass_range E ordinary b
  obtain ⟨fresh, tail⟩ := List.nodup_cons.mp (partition.nodup distinct)
  have tj : t ≠ j := by intro e; exact fresh (List.mem_cons.mpr (.inl e.symm))
  have := Template.seven_lt_exp_two E
  refine ⟨normalized (Preorder.ne_of_gt pos), ?_, ?_, ?_⟩
  · simp only [r, oneHot, tj, ↓reduceIte, AddCommGroup.sub_eq_add_neg, AddCommGroup.neg_zero, Semiring.add_zero]
    rw [← mul_lt_mul_iff_of_pos_right pos, ← mul_le_mul_iff_of_pos_right pos, cancel, bj]
    grind
  · have val := cancel t
    rw [bt, E.zero] at val
    simp only [r, oneHot, ↓reduceIte]
    rw [← mul_le_mul_iff_of_pos_right pos, ← mul_lt_mul_iff_of_pos_right pos]
    grind
  · intro i hi
    have ti : t ≠ i := by intro e; exact (List.nodup_cons.mp tail).1 (e ▸ hi)
    have := bounded i hi
    have := E.pos (b i)
    simp only [r, oneHot, ti, ↓reduceIte, AddCommGroup.sub_eq_add_neg, AddCommGroup.neg_zero, Semiring.add_zero]
    constructor <;> rw [← mul_le_mul_iff_of_pos_right pos, cancel] <;> grind

omit [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
private theorem clear_label (E : Exp α) (a b : ι → α) (y t : ι)
    (distinct : rows.Nodup) (hy : y ∈ rows) (hp : total rows (masses E a) ≠ 0)
    (hq : total rows (normalize rows (masses E b)) = 1) :
    let q := normalize rows (masses E b)
    let r := fun i => q i - oneHot t i
    (Template.gradient E rows a b y t + r y) * total rows (masses E a) =
      dot rows r (masses E a) := by
  intro q r
  have c : coefficient q y t 1 (-(r y)) = r := by
    funext i
    simp only [coefficient, r, Semiring.one_mul]
    grind
  have h := Mean.cleared distinct hy hp hq t 1 (-(r y))
  rw [c, AddCommGroup.sub_eq_add_neg, AddCommGroup.neg_neg] at h
  simpa only [Template.gradient, gradientScore, score, normalize, dot, Semiring.mul_one] using h

/-- M is the total ordinary candidate mass. Both the acceptance test and
the rejection test are independent of which ordinary label was supplied.
In particular rejection needs only a lower bound on M. -/
theorem of_mass (E : Exp α) (distinct : rows.Nodup)
    (partition : rows.Perm (j :: t :: ordinary)) (aj : a j = 2) (at0 : a t = 0)
    (bj : b j = 2) (bt : b t = 0) (small : total ordinary (masses E b) ≤ 1/6) :
    let S := fun y => Template.gradient E rows a b y t
    let M := total ordinary (masses E a)
    S j ≤ 0 ∧ 7/8 < S t ∧ ∀ y ∈ ordinary,
      (M ≤ 8 → 1/4 + 1/96 < S y) ∧ (7/2 * E.exp 2 ≤ M → S y < 1/4 - 1/96) := by
  intro S M
  let q := normalize rows (masses E b)
  let r := fun i => q i - oneHot t i
  let D := total rows (masses E a)
  let N := dot ordinary r (masses E a)
  obtain ⟨norm, high, target, box⟩ := validation E distinct partition bj bt small
  obtain ⟨mass, lower⟩ := denominator E partition aj at0
  have pos : 0 < D := lt_trans (by grind) lower
  have cleared (y : ι) (hy : y ∈ rows) :
      (S y + r y) * D = r j * E.exp 2 + (r t + N) := by
    rw [clear_label E a b y t distinct hy (Preorder.ne_of_gt pos) norm]
    rw [dot, permute partition]
    change r j * E.exp (a j) + (r t * E.exp (a t) + N) = _
    rw [aj, at0, E.zero, Semiring.mul_one]
  have hb := Template.seven_lt_exp_two E
  have lo := mul_lt_mul_of_pos_right high.1 (E.pos 2)
  have hi := mul_le_mul_of_nonneg_right high.2 (le_of_lt (E.pos 2))
  have nn : 0 ≤ M := (mass_range E ordinary a).1
  have tail : 0 ≤ N ∧ N ≤ 1/48 * M := dot_range E a r box
  change D = E.exp 2 + 1 + M at mass
  change -1 ≤ r t ∧ r t < -7/8 at target
  refine ⟨?_, ?_, ?_⟩
  · have h := cleared j (partition.mem_iff.mpr (by simp))
    have := mul_le_mul_of_nonneg_right (le_of_lt high.1) nn
    have split : r j * D = r j * E.exp 2 + r j + r j * M := by rw [mass]; grind
    rw [← mul_le_mul_iff_of_pos_right pos]
    grind
  · have h := cleared t (partition.mem_iff.mpr (by simp))
    have := mul_lt_mul_of_pos_right target.2 pos
    rw [← mul_lt_mul_iff_of_pos_right pos]
    grind
  · intro y hy
    have h := cleared y (partition.mem_iff.mpr (by simp [hy]))
    have := mul_nonneg (box y hy).1 (le_of_lt pos)
    have := mul_le_mul_of_nonneg_right (box y hy).2 (le_of_lt pos)
    constructor <;> intro bound <;> rw [← mul_lt_mul_iff_of_pos_right pos] <;> grind

/-- Two squarings of the tangent at 3/8 give (11/8)^4 > 7/2. -/
private theorem large (E : Exp α) {x : α} (hx : 7/2 ≤ x) :
    7/2 * E.exp 2 ≤ E.exp x := by
  have sq {l u : α} (h : l ≤ E.exp u) (hl : 0 ≤ l) : l*l ≤ E.exp (u+u) := by
    rw [E.add]
    exact le_trans (mul_le_mul_of_nonneg_left h hl)
      (mul_le_mul_of_nonneg_right h (le_of_lt (E.pos u)))
  have half := sq (E.tangent (3/8)) (by grind)
  have full := sq half (by grind)
  have lower : 7/2 ≤ E.exp (3/2) :=
    le_trans (le_trans (by grind) full) (E.mono (by grind))
  have h := mul_le_mul_of_nonneg_right lower (le_of_lt (E.pos 2))
  rw [← E.add] at h
  exact le_trans h (E.mono (by grind))

variable {rest left right : List ι} {W : ι → Row α} {pos : ι → α} {bits : ι → Bool}
  {dv dc : ι → Nat} {z : α}

omit [DecidableEq ι] in
private theorem peers (E : Exp α) (sides : rest.Perm (left ++ right))
    (ln : (left.map dc).Nodup) (rn : (right.map dc).Nodup)
    (bound : ∀ i ∈ rest, a i ≤ -1/32 - 7 * (dc i : α)) :
    total rest (masses E a) ≤ 2 := by
  have hl := Template.candidate_tail E dc ln fun i hi =>
    bound i (sides.mem_iff.mpr (List.mem_append_left right hi))
  have hr := Template.candidate_tail E dc rn fun i hi =>
    bound i (sides.mem_iff.mpr (List.mem_append_right left hi))
  letI : LeftIdentity (α := α) (· + ·) 0 := ⟨⟩
  letI : LawfulLeftIdentity (α := α) (· + ·) 0 := ⟨AddCommMonoid.zero_add⟩
  letI : Associative (α := α) (· + ·) := ⟨Semiring.add_assoc⟩
  rw [permute sides, total, List.map_append, List.sum_append]
  exact le_trans (OrderedAdd.add_le_add hl hr) (by grind)

/-- Reduce the query to a bound at its selected row and a pair of
distance tails. The actual evaluation coordinate u may differ from pos s. -/
theorem of_bounds (E : Exp α) (h : Layout rows rest left right W pos j t s dv dc z)
    (ok : ∀ i ∈ s :: rest, Fit (W i) (pos i) (bits i))
    (u : α) (change : ι → α) (flag : Bool) (cj : change j = 0) (ct : change t = 0)
    (middle : -1/2 ≤ eval (W s) u z + change s - base flag ∧
      eval (W s) u z + change s - base flag ≤ 1/2)
    (cb : ∀ i ∈ rest, eval (W i) u z + change i ≤ -1/32 - 7 * (dc i : α)) :
    Separated (truthAt E rows W t u z change) j t (s :: rest) flag := by
  let candidate i := eval (W i) u z + change i
  let valid i := (W i).w0
  have aj : candidate j = 2 := by simp [candidate, h.high, cj, eval, Semiring.mul_zero, Semiring.add_zero]
  have at0 : candidate t = 0 := by simp [candidate, h.low, ct, eval, Semiring.mul_zero, Semiring.add_zero]
  have bj : valid j = 2 := by simp [valid, h.high]
  have bt : valid t = 0 := by simp [valid, h.low]
  have vb (r : ι) (hr : r ∈ s :: rest) : valid r ≤ -3 - 7 * (dv r : α) := by
    have hb := valid_bound (ok r hr) (dv r) (h.positions r hr)
    simpa only [valid, eval, Semiring.zero_mul, show (0:α)^2 = 0 by grind, Semiring.add_zero] using hb
  obtain ⟨high, target, ordinary⟩ := of_mass E h.distinct h.partition aj at0 bj bt
    (Template.validation_tail E dv h.vn vb)
  refine ⟨high, target, fun y hy => ⟨?_, ?_⟩⟩
  · intro yes
    apply (ordinary y hy).1
    rw [yes, show (base true : α) = 1 by rfl] at middle
    have upper : candidate s ≤ 3/2 := by unfold candidate; grind
    have := lt_of_le_of_lt (E.mono upper) (Template.exp_three_halves E).2
    have := peers E (a := candidate) h.sides h.ln h.rn cb
    change E.exp (candidate s) + total rest (masses E candidate) ≤ 8
    grind
  · intro no
    apply (ordinary y hy).2
    rw [no, show (base false : α) = 4 by rfl] at middle
    have lower : 7/2 ≤ candidate s := by unfold candidate; grind
    exact le_trans (large E lower) ((mass_range E (s :: rest) candidate).2 s List.mem_cons_self)

/-- The componentwise test is enough. Both signs retain the margin
under simultaneous logit changes satisfying the face conditions. -/
theorem of_fit (E : Exp α) (h : Layout rows rest left right W pos j t s dv dc z)
    (ok : ∀ i ∈ s :: rest, Fit (W i) (pos i) (bits i))
    (change : ι → α) (flag : Bool)
    (cj : change j = 0) (ct : change t = 0) (bound : ∀ i ∈ rest, change i ≤ 3)
    (at_s : base (bits s) + change s = base flag) :
    Separated (truth E rows W pos s t z change) j t (s :: rest) flag := by
  apply of_bounds E h ok (pos s) change flag cj ct
  · have := own (ok s List.mem_cons_self) h.offsets
    grind
  have hp (r : ι) (hr : r ∈ s :: rest) : 0 < pos r := by
    have := h.positions r hr
    have hn : (0:α) ≤ (dv r : α) := natCast_nonneg
    grind
  intro r hr
  have ha := List.mem_cons_of_mem s hr
  exact other_bound (ok r ha) (hp r ha) (le_of_lt (hp s List.mem_cons_self))
    h.offsets (bound r hr) _ (h.distances r hr)

theorem solve : Challenge ι α := by
  intro E rows rest left right W pos bits j t s dv dc z h ok
  exact of_fit E h (fit ok)

variable [DecidableLT α]

/-- Special labels have constant answers. The default branch uses the
selected feature's bit, regardless of the ordinary one-hot label. -/
def predict (j t y : ι) (flag : Bool) : Bool :=
  if y = j then false else if y = t then true else flag

omit [DecidableEq ι] in
theorem Separated.ordinary_answer {S : ι → α} {flag : Bool}
    (sep : Separated S j t ordinary flag) (y : ι) (hy : y ∈ ordinary) :
    decide (1/4 < S y) = flag := by
  have H := sep.2.2 y hy
  cases eq : flag with
  | true => exact _root_.decide_eq_true (by have := H.1 eq; grind)
  | false => exact _root_.decide_eq_false (by have := H.2 eq; grind)

theorem Separated.answer {S : ι → α} {flag : Bool}
    (sep : Separated S j t ordinary flag)
    (partition : rows.Perm (j :: t :: ordinary)) (y : ι) (hy : y ∈ rows) :
    decide (1/4 < S y) = predict j t y flag := by
  unfold predict
  split
  · next eq => subst y; exact _root_.decide_eq_false (by have := sep.1; grind)
  · split
    · next eq => subst y; exact _root_.decide_eq_true (by have := sep.2.1; grind)
    · have cases := partition.mem_iff.mp hy
      exact sep.ordinary_answer y (by simp only [List.mem_cons] at cases; grind)

theorem answer (E : Exp α) (h : Layout rows rest left right W pos j t s dv dc z)
    (ok : budget (s :: rest) W pos bits ≤ 1/16) (y : ι) (hy : y ∈ rows) :
    decide (1/4 < truth E rows W pos s t z (fun _ => 0) y) = predict j t y (bits s) := by
  have sep := solve E _ _ _ _ _ _ _ _ _ _ _ _ _ h ok (fun _ => 0) (bits s)
    rfl rfl (by intros; grind) (Semiring.add_zero _)
  exact sep.answer h.partition y hy

/-- A failed template check requires the actual strict decision on the
same query, including its supplied label. Equality rejects. -/
theorem checked (E : Exp α) (h : Layout rows rest left right W pos j t s dv dc z)
    (y : ι) (hy : y ∈ rows) (pass : Bool)
    (ok : pass = true → budget (s :: rest) W pos bits ≤ 1/16)
    (fallback : Unit → Bool)
    (correct : pass = false → fallback () =
      decide (1/4 < truth E rows W pos s t z (fun _ => 0) y)) :
    (if pass then predict j t y (bits s) else fallback ()) =
      decide (1/4 < truth E rows W pos s t z (fun _ => 0) y) := by
  cases pass
  · exact correct rfl
  · exact (answer E h (ok rfl) y hy).symm

end Label

namespace Panel

open Prefix.Coefficients

variable {n k : Nat} [DecidableEq ι] [DecidableLT α] (p : Panel ι α n) (E : Exp α)
    (label : Fin n → ι)

/-- The selected indices still name the perturbed rows. The label map
names the one-hot labels and need not be injective. -/
def decisions_at (x : Vec n) (i : Fin n) : Bool :=
  decide (1/4 < Label.truth E p.rows (p.move x) p.pos (p.selected i)
    p.target (p.z i) (fun _ => 0) (label i))

theorem original_at (i : Fin n) (ordinary : label i ∈ p.selected i :: p.rest i) :
    p.decisions_at E label (fun _ => 0) i = p.bits (p.selected i) := by
  have h : p.move (fun _ => 0) = p.W := by
    funext r
    cases e : p.key r <;> simp [move, delta, e, p.cast.zero, Semiring.add_zero]
  unfold decisions_at
  rw [h]
  have sep := Label.solve E _ _ _ _ _ _ _ _ _ _ _ _ _ (p.layout i) (p.pass i)
    (fun _ => 0) (p.bits (p.selected i)) rfl rfl (by intros; grind) (Semiring.add_zero _)
  exact sep.ordinary_answer (label i) ordinary

theorem flips_at (ordinary : ∀ i, label i ∈ p.selected i :: p.rest i) :
    Linear.Flips (fun _ => 0) (p.decisions_at E label) p.sign p.scale := by
  intro i
  refine ⟨by unfold sign; split <;> simp, p.positive i, ?_⟩
  intro v small own
  let x := fun j => p.scale i * v j
  have moveEq :
      Label.truth E p.rows (p.move x) p.pos (p.selected i) p.target (p.z i) (fun _ => 0) =
      Label.truth E p.rows p.W p.pos (p.selected i) p.target (p.z i) (p.impact x i) := by
    funext y
    unfold Label.truth Label.truthAt
    simp only [Semiring.add_zero, variation]
    rfl
  obtain ⟨h1, h2, h3, h4⟩ := p.face i v small own
  have all := Label.solve E _ _ _ _ _ _ _ _ _ _ _ _ _ (p.layout i) (p.pass i)
    (p.impact x i) (!(p.bits (p.selected i))) h1 h2 (fun r _ => h3 r) h4
  simp only [Rat.zero_add, p.original_at E label i (ordinary i)]
  change p.decisions_at E label x i ≠ p.bits (p.selected i)
  unfold decisions_at
  rw [moveEq, all.ordinary_answer (label i) (ordinary i)]
  simp

/-- The lower bound counts distinct positions, even with repeated labels. -/
theorem necessary_at {t : Vec n → Fin n → Option Bool}
    (ordinary : ∀ i, label i ∈ p.selected i :: p.rest i)
    (reads : Linear.Reads (fun _ => 0) k t)
    (claimed : ∀ i, ∃ b, t (fun _ => 0) i = some b)
    (sound : ∀ x i b, t x i = some b → b = p.decisions_at E label x i) : n ≤ k :=
  Linear.certified (p.flips_at E label ordinary) reads claimed sound

/-- One fixed ordinary label suffices for all n positions. -/
theorem necessary_fixed (y : ι) (hy : y ∈ p.rows) (hj : y ≠ p.high) (ht : y ≠ p.target)
    {t : Vec n → Fin n → Option Bool}
    (reads : Linear.Reads (fun _ => 0) k t)
    (claimed : ∀ i, ∃ b, t (fun _ => 0) i = some b)
    (sound : ∀ x i b, t x i = some b → b = p.decisions_at E (fun _ => y) x i) : n ≤ k := by
  refine p.necessary_at E (fun _ => y) ?_ reads claimed sound
  intro i
  have cases := (p.layout i).partition.mem_iff.mp hy
  simpa only [List.mem_cons, hj, ht, false_or] using cases

end Panel

end DecisionCertificates.StrictCutoff.Curve
