module

public import DecisionCertificates.StrictCutoff.MeanChallenge

/-! A tangent at each target yields a weighted Jensen bound. We then sum
disjoint groups and compare against the normalized gradient score. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mean

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Overlap Mass

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α] {rows J g : List ι} {groups : List (List ι)}
    {a b v : ι → α} {z : α} {Z : List ι → α}

private theorem total_const {f : ι → α} (h : ∀ i ∈ g, f i = z) :
    total g f = (g.length : α) * z := by
  induction g with
  | nil => simp [total, Semiring.natCast_zero, Semiring.zero_mul]
  | cons i g ih =>
    change f i + total g f = _
    rw [h i List.mem_cons_self, ih (fun j hj => h j (List.mem_cons_of_mem i hj)),
      List.length_cons, Semiring.natCast_succ]
    grind

private theorem total_append (l r : List ι) (f : ι → α) :
    total (l ++ r) f = total l f + total r f := by
  induction l with
  | nil => exact (AddCommMonoid.zero_add _).symm
  | cons i l ih =>
    change f i + total (l ++ r) f = (f i + total l f) + _
    rw [ih, Semiring.add_assoc]

private theorem total_perm {l r : List ι} (h : l.Perm r) (f : ι → α) :
    total l f = total r f := by
  induction h with
  | nil => rfl
  | cons x _ ih => exact congrArg (f x + ·) ih
  | swap x y l =>
    change f y + (f x + total l f) = f x + (f y + total l f)
    grind
  | trans _ _ ih₁ ih₂ => exact ih₁.trans ih₂

private theorem dot_neg (l : List ι) (b p : ι → α) :
    dot l (fun i => -b i) p = -dot l b p := by
  induction l with
  | nil => exact (AddCommGroup.neg_zero).symm
  | cons i l ih =>
    change -b i * p i + dot l _ p = -(b i * p i + dot l b p)
    rw [ih]
    grind

/-- Clear the candidate denominator, including the cutoff at each row.
The validation vector q is already normalized. -/
theorem cleared [DecidableEq ι] {p q : ι → α} {y : ι} (distinct : rows.Nodup)
    (hy : y ∈ rows) (hp : total rows p ≠ 0) (hq : total rows q = 1) (t : ι) (H τ : α) :
    (score rows (normalize rows p) q y t H - τ) * total rows p =
      dot rows (coefficient q y t H τ) p := by
  have hs := score_identity (P := p) (R := q) (ω := fun _ => 1) distinct hy
    (by simpa only [Semiring.mul_one] using hp) (by rw [hq]; exact Ne.symm Field.zero_ne_one) t H
  simp only [gradientScore, psi, residual, Semiring.mul_one, hq, Field.div_eq_mul_inv,
    Field.inv_one] at hs
  rw [AddCommGroup.sub_eq_add_neg, Semiring.right_distrib, Ring.neg_mul]
  simp only [score, dot, normalize, Field.div_eq_mul_inv, hs]
  clear distinct hy hp hq hs
  induction rows with
  | nil => simp [total, Semiring.mul_zero, AddCommGroup.neg_zero, AddCommMonoid.zero_add]
  | cons i l ih =>
    simp only [total, List.map_cons, List.sum_cons] at ih ⊢
    unfold coefficient at *
    grind

variable [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α]
    {E : Exp α}

private theorem tangent (E : Exp α) {a b v z : α} (hz : 0 ≤ z) (h : z ≤ b * E.exp v) :
    z * (1 + (a-v)) ≤ b * E.exp a := by
  have ht := le_trans (mul_le_mul_of_nonneg_left (E.tangent (a-v)) hz)
    (mul_le_mul_of_nonneg_right h (le_of_lt (E.pos (a-v))))
  rwa [Semiring.mul_assoc, ← E.add, show v + (a-v) = a by grind] at ht

/-- The targets need only lower-bound the logit sum. -/
theorem weighted (cert : Group E g a b z) :
    (g.length : α) * z ≤ dot g b (masses E a) := by
  obtain ⟨hz, v, budget, fit⟩ := cert
  suffices (g.length : α) * z + z * (total g a - total g v) ≤ dot g b (masses E a) by
    have := mul_nonneg hz (OrderedAdd.sub_nonneg_iff.mpr budget)
    grind
  clear budget
  induction g with
  | nil => simp [dot, total, Semiring.natCast_zero, Semiring.zero_mul, Semiring.mul_zero,
      AddCommGroup.sub_self, AddCommMonoid.zero_add]
  | cons i g ih =>
    have head := tangent E (a := a i) hz (fit i List.mem_cons_self)
    have tail := ih (fun j hj => fit j (List.mem_cons_of_mem i hj))
    rw [List.length_cons, Semiring.natCast_succ]
    change _ + z * ((a i + total g a) - (v i + total g v)) ≤
      b i * E.exp (a i) + dot g b (masses E a)
    grind

/-- A mean m and any common nonnegative lower bound c on the coefficients. -/
theorem of_mean (E : Exp α) {m c : α} (hc : 0 ≤ c) (floor : ∀ i ∈ g, c ≤ b i)
    (mean : (g.length : α) * m ≤ total g a) : Group E g a b (c * E.exp m) := by
  have hp := le_of_lt (E.pos m)
  refine ⟨mul_nonneg hc hp, fun _ => m, ?_, fun i hi => mul_le_mul_of_nonneg_right (floor i hi) hp⟩
  rwa [total_const (z := m) (fun _ _ => rfl)]

/-- Equalizing targets attain the minimum among all logits of the same sum.
This is conditional on the witnesses. No existence of logarithms is used. -/
theorem equalized (hz : 0 ≤ z) (fit : ∀ i ∈ g, b i * E.exp (v i) = z) :
    dot g b (masses E v) = (g.length : α) * z ∧
    ∀ a : ι → α, total g v = total g a → (g.length : α) * z ≤ dot g b (masses E a) := by
  refine ⟨total_const fit, fun a ha => weighted ⟨hz, v, ?_, ?_⟩⟩
  · exact le_of_eq ha
  · intro i hi
    exact le_of_eq (fit i hi).symm

/-- Empty groups contribute zero. Disjointness when partitioning the class
list is enforced in the decision theorem. -/
theorem grouped (cert : Certified E groups a b Z) :
    0 ≤ bound groups Z ∧ bound groups Z ≤ dot groups.flatten b (masses E a) := by
  induction groups with
  | nil => exact ⟨le_refl _, le_refl _⟩
  | cons g groups ih =>
    have head := cert g List.mem_cons_self
    obtain ⟨hn, ht⟩ := ih (fun k hk => cert k (List.mem_cons_of_mem g hk))
    change 0 ≤ (g.length : α) * Z g + bound groups Z ∧ _ ≤ _
    constructor
    · have := mul_nonneg (natCast_nonneg (a := g.length)) head.1
      grind
    · rw [List.flatten_cons, dot, total_append]
      exact OrderedAdd.add_le_add (weighted head) ht

private theorem mass_pos (E : Exp α) (a : ι → α) (h : rows ≠ []) :
    0 < total rows (masses E a) := by
  induction rows with
  | nil => contradiction
  | cons i l ih =>
    have tail : 0 ≤ total l (masses E a) := by
      by_cases empty : l = []
      · subst l; exact le_refl _
      · exact le_of_lt (ih empty)
    have := E.pos (a i)
    change 0 < E.exp (a i) + total l (masses E a)
    grind

theorem solve [DecidableEq ι] : Challenge ι α := by
  intro E rows J groups a q y t H τ Z distinct hy partition hq p b S L truth
  have positive := mass_pos E a (List.ne_nil_of_mem hy)
  have sign : τ < truth ↔ 0 < S + dot groups.flatten b p := by
    rw [← OrderedAdd.sub_pos_iff, ← mul_lt_mul_iff_of_pos_right positive, Semiring.zero_mul]
    rw [cleared distinct hy (Preorder.ne_of_gt positive) hq t H τ]
    rw [dot, total_perm partition, total_append]
    rfl
  constructor
  · intro cert above
    exact sign.mpr (lt_of_lt_of_le above
      (OrderedAdd.add_le_add (le_refl _) (grouped cert).2))
  · intro cert below
    have upper := (grouped cert).2
    rw [dot_neg] at upper
    have limit : S ≤ -dot groups.flatten b p := le_trans below upper
    apply not_lt.mp
    rw [sign]
    grind

/-- Exact repair is required only on the branch where this side cannot
decide. A lower endpoint equal to the cutoff goes to repair. -/
theorem checked [DecidableEq ι] [DecidableLE α] [DecidableLT α]
    (E : Exp α) (a q : ι → α) (y t : ι) (H τ : α) (Z : List ι → α)
    (accept : Bool) (fallback : Unit → Bool) (distinct : rows.Nodup) (hy : y ∈ rows)
    (partition : rows.Perm (J ++ groups.flatten)) (hq : total rows q = 1) :
    let p := masses E a
    let b := coefficient q y t H τ
    let S := dot J b p
    let L := bound groups Z
    let truth := score rows (normalize rows p) q y t H
    Certified E groups a (if accept then b else fun i => -b i) Z →
    ((if accept then S + L ≤ 0 else L < S) → fallback () = decide (τ < truth)) →
    read accept S L fallback = decide (τ < truth) := by
  intro p b S L truth cert repair
  obtain ⟨above, below⟩ := solve E rows J groups a q y t H τ Z distinct hy partition hq
  cases accept with
  | true =>
    simp only [read, ↓reduceIte] at cert repair ⊢
    split
    · next h => exact (decide_eq_true (above cert h)).symm
    · next h => exact repair (not_lt.mp h)
  | false =>
    simp only [read, Bool.false_eq_true, ↓reduceIte] at cert repair ⊢
    split
    · next h => exact (decide_eq_false (not_lt.mpr (below cert h))).symm
    · next h => exact repair (not_le.mp h)

/-- Specialize to the candidate denominator, with one arithmetic mean
(or lower bound on it) per omitted group. -/
theorem mass_floor (E : Exp α) (m : List ι → α)
    (means : ∀ g ∈ groups, (g.length : α) * m g ≤ total g a) :
    let L := bound groups (fun g => E.exp (m g))
    0 ≤ L ∧ L ≤ total groups.flatten (masses E a) := by
  have cert : Certified E groups a (fun _ => 1) (fun g => E.exp (m g)) := by
    intro g hg
    simpa only [Semiring.one_mul] using of_mean E (le_of_lt zero_lt_one)
      (b := fun _ => 1) (fun _ _ => le_refl _) (means g hg)
  simpa only [dot, Semiring.one_mul] using grouped cert

private theorem tail_range {r : ι → α} {M : α} (E : Exp α) (a : ι → α)
    (box : ∀ i ∈ g, 0 ≤ r i ∧ r i ≤ M) :
    0 ≤ dot g r (masses E a) ∧ dot g r (masses E a) ≤ M * total g (masses E a) := by
  induction g with
  | nil => simp [dot, total, Semiring.mul_zero]
  | cons i g ih =>
    obtain ⟨hn, hu⟩ := box i List.mem_cons_self
    obtain ⟨ln, lu⟩ := ih fun j hj => box j (List.mem_cons_of_mem i hj)
    have hp := le_of_lt (E.pos (a i))
    change 0 ≤ r i * E.exp (a i) + dot g r (masses E a) ∧
      _ ≤ M * (E.exp (a i) + total g (masses E a))
    rw [Semiring.left_distrib]
    exact ⟨by have := mul_nonneg hn hp; grind,
      OrderedAdd.add_le_add (mul_le_mul_of_nonneg_right hu hp) lu⟩

section Convex

variable [Min α] [LawfulOrderInf α] [Max α] [LawfulOrderSup α]

/-- The observed numerator N may be signed. The tail has mass T ≥ L
and numerator U between 0 and M*T. No upper bound on T is used. -/
theorem convex {D N L M T U : α} (hd : 0 < D) (hl : 0 ≤ L) (ht : L ≤ T)
    (hu : 0 ≤ U) (hm : U ≤ M*T) :
    min 0 (N/(D+L)) ≤ (N+U)/(D+T) ∧ (N+U)/(D+T) ≤ max M ((N+M*L)/(D+L)) := by
  have base : 0 < D+L := by grind
  have den : 0 < D+T := by grind
  have diff := OrderedAdd.sub_nonneg_iff.mpr ht
  constructor
  · let lo := min 0 (N/(D+L))
    have left := mul_le_mul_of_nonneg_right (show lo ≤ N/(D+L) from min_le_right)
      (le_of_lt base)
    rw [Field.div_mul_cancel (Preorder.ne_of_gt base)] at left
    have := mul_nonpos_of_nonpos_of_nonneg (show lo ≤ 0 from min_le_left) diff
    rw [← mul_le_mul_iff_of_pos_right den, Field.div_mul_cancel (Preorder.ne_of_gt den)]
    grind
  · let hi := max M ((N+M*L)/(D+L))
    have right := mul_le_mul_of_nonneg_right (show (N+M*L)/(D+L) ≤ hi from right_le_max)
      (le_of_lt base)
    rw [Field.div_mul_cancel (Preorder.ne_of_gt base)] at right
    have := mul_le_mul_of_nonneg_right (show M ≤ hi from left_le_max) diff
    rw [← mul_le_mul_iff_of_pos_right den, Field.div_mul_cancel (Preorder.ne_of_gt den)]
    grind

/-- An expectation enclosure from finite groups. For r = q − e_t the box
is needed only on omitted IDs, so the observed numerator can include t. -/
theorem expectation (E : Exp α) (m : List ι → α) (r : ι → α) (M : α) (seen : J ≠ [])
    (partition : rows.Perm (J ++ groups.flatten))
    (means : ∀ g ∈ groups, (g.length : α) * m g ≤ total g a)
    (box : ∀ i ∈ groups.flatten, 0 ≤ r i ∧ r i ≤ M) :
    let p := masses E a
    let D := total J p
    let N := dot J r p
    let L := bound groups (fun g => E.exp (m g))
    let R := dot rows r p / total rows p
    min 0 (N/(D+L)) ≤ R ∧ R ≤ max M ((N+M*L)/(D+L)) := by
  intro p D N L
  obtain ⟨hl, ht⟩ := mass_floor E m means
  obtain ⟨hu, hm⟩ := tail_range E a box
  have denom := total_perm partition p
  have numer := total_perm partition (fun i => r i * p i)
  rw [total_append] at denom numer
  dsimp only [dot]
  rw [denom, numer]
  exact convex (N := N) (mass_pos E a seen) hl ht hu hm

end Convex

/-- For coefficients (1, exp 2) and zero mean, the common-coefficient
bound is 2. Equalization gives the larger sharp value 2 exp 1. -/
theorem gain (E : Exp α) :
    let g := [false, true]
    let b := fun i : Bool => if i then E.exp 2 else 1
    let v := fun i : Bool => if i then (-1 : α) else 1
    total g v = 0 ∧ dot g b (masses E v) = 2 * E.exp 1 ∧ 2 < 2 * E.exp 1 ∧
      ∀ a : Bool → α, total g a = 0 → 2 * E.exp 1 ≤ dot g b (masses E a) := by
  intro g b v
  have sum : total g v = 0 := by simp [g, v, total]; grind
  have fit : ∀ i ∈ g, b i * E.exp (v i) = E.exp 1 := by
    intro i _
    cases i
    · exact Semiring.one_mul _
    · change E.exp 2 * E.exp (-1) = _
      rw [← E.add, show (2 : α) + -1 = 1 by grind]
  obtain ⟨value, lower⟩ := equalized (le_of_lt (E.pos 1)) fit
  have size : (g.length : α) = 2 := by
    change ((Nat.succ (Nat.succ 0) : Nat) : α) = 2
    grind
  rw [size] at value lower
  exact ⟨sum, value, by have := E.tangent 1; grind, fun a ha => lower a (sum.trans ha.symm)⟩

/-- Unit candidate masses (zero logits), uniform q, and t = 0 observed.
The exact score equals the cutoff 1/3. Reversing H and the cutoff makes
the lower test an equality, which must invoke the fallback. -/
theorem equality :
    let rows := [0, 1, 2]
    let q := fun _ : Nat => (1 : Rat)/3
    let p := fun _ : Nat => (1 : Rat)
    let b := coefficient q 1 0 (-1) (1/3)
    let rev := coefficient q 1 0 1 (-1/3)
    let S := dot [0] b p
    let L := bound [[1, 2]] (fun _ => (1 : Rat)/3)
    (total rows q = 1 ∧ b 1 = -1/3 ∧ b 2 = -1/3 ∧ S = L ∧ L = 2/3 ∧
      score rows (normalize rows p) q 1 0 (-1) = 1/3 ∧
      read false S L (fun _ => true) = false ∧
      dot [0] rev p = -S ∧ rev 1 = 1/3 ∧ rev 2 = 1/3) ∧
    (∀ f, read true (-S) L f = f ()) := by
  dsimp only
  refine ⟨by decide +kernel, fun f => ?_⟩
  simp only [read, ↓reduceIte]
  exact ite_eq_right (by decide +kernel)

end DecisionCertificates.StrictCutoff.Mean
