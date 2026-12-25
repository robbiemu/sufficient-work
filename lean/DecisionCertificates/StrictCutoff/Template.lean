module

public import DecisionCertificates.StrictCutoff.TemplateChallenge
public import DecisionCertificates.StrictCutoff.Mean

/-! Exact scalar separation by the label logit. The exponential estimates
come from the tangent and addition laws. Clearing the positive candidate
denominator reduces the strict comparison to a sum with bounded coefficients. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Template

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Overlap Mass Mean

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
    [LawfulOrderLT α] [OrderedRing α]

section Exponential

private theorem double (E : Exp α) {x l : α} (h : l ≤ E.exp x) (hl : 0 ≤ l) :
    l*l ≤ E.exp (x+x) := by
  rw [E.add]
  exact le_trans (mul_le_mul_of_nonneg_left h hl)
    (mul_le_mul_of_nonneg_right h (le_of_lt (E.pos x)))

/-- Six doublings of the tangent at 1/32 give (33/32)^64 > 7. -/
theorem seven_lt_exp_two (E : Exp α) : 7 < E.exp 2 := by
  have h₀ := E.tangent (1/32)
  have h₁ := double E h₀ (by grind)
  have h₂ := double E h₁ (by grind)
  have h₃ := double E h₂ (by grind)
  have h₄ := double E h₃ (by grind)
  have h₅ := double E h₄ (by grind)
  have h₆ := double E h₅ (by grind)
  exact lt_of_lt_of_le (lt_of_lt_of_le (by grind) h₆) (E.mono (by grind))

/-- Apply the tangent on both signs and clear the inverse for the upper bound. -/
theorem exp_three_halves (E : Exp α) : 3 < E.exp (3/2) ∧ E.exp (3/2) < 6 := by
  have h₀ := E.tangent (-3/16)
  have h₁ := double E h₀ (by grind)
  have h₂ := double E h₁ (by grind)
  have h₃ := double E h₂ (by grind)
  have pos : 1/6 < E.exp (-(3/2)) :=
    lt_of_lt_of_le (lt_of_lt_of_le (by grind) h₃) (E.mono (by grind))
  have bound := mul_lt_mul_of_pos_right pos (E.pos (3/2))
  rw [← E.add, Ring.neg_add_cancel, E.zero] at bound
  have lower := double E (E.tangent (3/4)) (by grind)
  exact ⟨lt_of_lt_of_le (lt_of_lt_of_le (by grind) lower) (E.mono (by grind)), by grind⟩

end Exponential

variable {rows rest : List ι} {a b : ι → α} {j t y : ι}

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
private theorem permute {l r : List ι} (h : l.Perm r) (f : ι → α) :
    total l f = total r f :=
  (h.map f).foldr_eq' (f := (· + ·)) (by intros; grind) 0

private theorem mass_nonneg (E : Exp α) (a : ι → α) (l : List ι) :
    0 ≤ total l (masses E a) := by
  induction l with
  | nil => exact le_refl _
  | cons i l ih =>
    have := E.pos (a i)
    change 0 ≤ E.exp (a i) + total l (masses E a)
    grind

private theorem mass_le_total (E : Exp α) (a : ι → α) {l : List ι} {i : ι} (hi : i ∈ l) :
    E.exp (a i) ≤ total l (masses E a) := by
  induction l with
  | nil => contradiction
  | cons j l ih =>
    change E.exp (a i) ≤ E.exp (a j) + total l (masses E a)
    rcases List.mem_cons.mp hi with rfl | h
    · have := mass_nonneg E a l
      grind
    · have := ih h
      have := E.pos (a j)
      grind

private theorem denominator (E : Exp α) (partition : rows.Perm (j :: t :: y :: rest))
    (hj : a j = 2) (ht : a t = 0) :
    total rows (masses E a) = E.exp 2 + 1 + total (y :: rest) (masses E a) ∧
    8 < total rows (masses E a) := by
  rw [permute partition]
  change E.exp (a j) + (E.exp (a t) + total (y :: rest) (masses E a)) = _ ∧
    8 < E.exp (a j) + (E.exp (a t) + total (y :: rest) (masses E a))
  rw [hj, ht, E.zero]
  have := mass_nonneg E a (y :: rest)
  have := seven_lt_exp_two E
  grind

private theorem validation (E : Exp α) (partition : rows.Perm (j :: t :: y :: rest))
    (hj : b j = 2) (ht : b t = 0) (small : total (y :: rest) (masses E b) ≤ 1/6) :
    let q := normalize rows (masses E b)
    total rows q = 1 ∧ (6/7 < q j ∧ q j ≤ 1) ∧ (0 ≤ q t ∧ q t ≤ 1) ∧
      ∀ i ∈ y :: rest, 0 ≤ q i ∧ q i ≤ 1/48 := by
  intro q
  obtain ⟨mass, lower⟩ := denominator E partition hj ht
  have pos : 0 < total rows (masses E b) := by grind
  have cancel (i : ι) : q i * total rows (masses E b) = E.exp (b i) :=
    Field.div_mul_cancel (Preorder.ne_of_gt pos)
  have := mass_nonneg E b (y :: rest)
  have := seven_lt_exp_two E
  refine ⟨normalized (Preorder.ne_of_gt pos), ?_, ?_, ?_⟩
  · rw [← mul_lt_mul_iff_of_pos_right pos, ← mul_le_mul_iff_of_pos_right pos, cancel, hj]
    grind
  · constructor <;> rw [← mul_le_mul_iff_of_pos_right pos, cancel, ht, E.zero] <;> grind
  · intro i hi
    have := mass_le_total E b hi
    have := E.pos (b i)
    constructor <;> rw [← mul_le_mul_iff_of_pos_right pos, cancel] <;> grind

private theorem coefficients [DecidableEq ι] (E : Exp α) (distinct : rows.Nodup)
    (partition : rows.Perm (j :: t :: y :: rest))
    (hj : b j = 2) (ht : b t = 0) (small : total (y :: rest) (masses E b) ≤ 1/6) :
    let q := normalize rows (masses E b)
    let c := coefficient q y t 1 (1/4)
    total rows q = 1 ∧ (1/2 < c j ∧ c j ≤ 3/4) ∧ (-61/48 ≤ c t ∧ c t ≤ 0) ∧
      c y = -1/4 ∧ ∀ i ∈ rest, -13/48 ≤ c i ∧ c i ≤ 0 := by
  intro q c
  obtain ⟨norm, high, label, low⟩ := validation E partition hj ht small
  have head := partition.nodup distinct
  obtain ⟨h₁, h₂⟩ := List.nodup_cons.mp head
  have tj : t ≠ j := by intro eq; exact h₁ (List.mem_cons.mpr (.inl eq.symm))
  have ty := (List.nodup_cons.mp h₂).1
  have ne : t ≠ y := by intro eq; exact ty (List.mem_cons.mpr (.inl eq))
  have hy := low y List.mem_cons_self
  refine ⟨norm, ?_, ?_, ?_, ?_⟩
  · simp only [c, coefficient, oneHot, tj, ne, ↓reduceIte, Semiring.one_mul, q]
    grind
  · simp only [c, coefficient, oneHot, ne, ↓reduceIte, Semiring.one_mul, q]
    grind
  · simp only [c, coefficient, Semiring.one_mul]
    grind
  · intro i hi
    have ti : t ≠ i := by
      intro eq
      exact ty (List.mem_cons_of_mem y (eq ▸ hi))
    have := low i (List.mem_cons_of_mem y hi)
    simp only [c, coefficient, oneHot, ti, ne, ↓reduceIte, Semiring.one_mul, q]
    grind

private theorem remainder (E : Exp α) (a : ι → α) {c : ι → α}
    (bounds : ∀ i ∈ rest, -13/48 ≤ c i ∧ c i ≤ 0) :
    -13/48 * total rest (masses E a) ≤ dot rest c (masses E a) ∧
      dot rest c (masses E a) ≤ 0 := by
  induction rest with
  | nil => simp [dot, total, Semiring.mul_zero]
  | cons i l ih =>
    obtain ⟨lower, upper⟩ := bounds i List.mem_cons_self
    obtain ⟨tailLo, tailHi⟩ := ih fun k hk => bounds k (List.mem_cons_of_mem i hk)
    have pos := le_of_lt (E.pos (a i))
    change -13/48 * (E.exp (a i) + total l (masses E a)) ≤
        c i * E.exp (a i) + dot l c (masses E a) ∧
      c i * E.exp (a i) + dot l c (masses E a) ≤ 0
    rw [Semiring.left_distrib]
    refine ⟨OrderedAdd.add_le_add (mul_le_mul_of_nonneg_right lower pos) tailLo, ?_⟩
    have := mul_nonpos_of_nonpos_of_nonneg upper pos
    grind

omit [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] in
/-- The unit multiplier in the exact gradient lets us apply the existing
clearing identity without assuming a score correspondence. -/
private theorem clear_gradient [DecidableEq ι] (E : Exp α) (a b : ι → α) (t : ι)
    (distinct : rows.Nodup) (hy : y ∈ rows) (hp : total rows (masses E a) ≠ 0)
    (hq : total rows (normalize rows (masses E b)) = 1) :
    let c := coefficient (normalize rows (masses E b)) y t 1 (1/4)
    (gradient E rows a b y t - 1/4) * total rows (masses E a) =
      dot rows c (masses E a) := by
  simpa only [gradient, gradientScore, score, normalize, dot, Semiring.mul_one] using
    Mean.cleared distinct hy hp hq t 1 (1/4)

theorem solve [DecidableEq ι] : Challenge ι α := by
  intro E rows rest a b j t y distinct partition aj at' bj bt small truth
  let p := masses E a
  let q := normalize rows (masses E b)
  let c := coefficient q y t 1 (1/4)
  have hy : y ∈ rows := partition.mem_iff.mpr (by simp)
  obtain ⟨hq, high, label, own, low⟩ := coefficients E distinct partition bj bt small
  have pos : 0 < total rows p :=
    lt_trans (by grind) (denominator E partition aj at').2
  have cleared : (truth - 1/4) * total rows p =
      c j * E.exp 2 + (c t + (-1/4 * E.exp (a y) + dot rest c p)) := by
    rw [clear_gradient E a b t distinct hy (Preorder.ne_of_gt pos) hq]
    rw [dot, permute partition]
    change c j * E.exp (a j) + (c t * E.exp (a t) +
      (c y * E.exp (a y) + dot rest c p)) = _
    change c y = -1/4 at own
    rw [aj, at', E.zero, Semiring.mul_one, own]
  have ht : -61/48 ≤ c t ∧ c t ≤ 0 := label
  obtain ⟨tailLo, tailHi⟩ := remainder (rest := rest) (c := c) E a low
  obtain ⟨above, below⟩ := exp_three_halves E
  constructor
  · intro reject
    have big : 3 * E.exp 2 < E.exp (a y) := by
      have h := mul_lt_mul_of_pos_right above (E.pos 2)
      rw [← E.add] at h
      exact lt_of_lt_of_le h (E.mono (by grind))
    have limit : c j * E.exp 2 ≤ 3/4 * E.exp 2 :=
      mul_le_mul_of_nonneg_right high.2 (le_of_lt (E.pos 2))
    rw [← mul_lt_mul_iff_of_pos_right pos]
    change dot rest c p ≤ 0 at tailHi
    grind
  · intro accept budget
    have little := lt_of_le_of_lt (E.mono accept) below
    have limit : 1/2 * E.exp 2 < c j * E.exp 2 :=
      mul_lt_mul_of_pos_right high.1 (E.pos 2)
    have := seven_lt_exp_two E
    rw [← mul_lt_mul_iff_of_pos_right pos]
    change -13/48 * total rest p ≤ dot rest c p at tailLo
    change total rest p ≤ 2 at budget
    grind

section Tails

private theorem inverse_bound (E : Exp α) {x l : α} (lower : l ≤ E.exp x) :
    l * E.exp (-x) ≤ 1 := by
  have h := mul_le_mul_of_nonneg_right lower (le_of_lt (E.pos (-x)))
  rwa [← E.add, show x + -x = 0 by grind, E.zero] at h

private theorem tail_costs (E : Exp α) :
    E.exp (-1/32) ≤ 32/33 ∧ E.exp (-3) ≤ 1/8 ∧ E.exp (-7) ≤ 1/128 := by
  have initial := inverse_bound E (E.tangent (1/32))
  have h₃ : 8 ≤ E.exp 3 :=
    le_trans (le_trans (by grind) (double E (le_of_lt (exp_three_halves E).1) (by grind)))
      (E.mono (by grind))
  have h₄ := double E (le_of_lt (seven_lt_exp_two E)) (by grind)
  have h₇ : 128 ≤ E.exp 7 := by
    have h := le_trans (mul_le_mul_of_nonneg_left h₃ (show (0:α) ≤ 7 * 7 by grind))
      (mul_le_mul_of_nonneg_right h₄ (le_of_lt (E.pos 3)))
    rw [← E.add, show (2:α) + 2 + 3 = 7 by grind] at h
    exact le_trans (by grind) h
  have := inverse_bound E h₃
  have := inverse_bound E h₇
  rw [show (-1:α)/32 = -(1/32) by grind]
  grind

/-- Rows are temporarily ordered by their distance. Induct with a bound
starting at k, so gaps in the distance sequence cost nothing. -/
private theorem ordered_tail (E : Exp α) (d : ι → Nat) {x u : α} (hu : 0 ≤ u)
    (step : E.exp x + u * E.exp (-7) ≤ u)
    (order : rows.Pairwise (fun i j => d i < d j))
    (bound : ∀ i ∈ rows, a i ≤ x - 7 * (d i : α)) (k : Nat)
    (start : ∀ i ∈ rows, k ≤ d i) :
    total rows (masses E a) ≤ u * E.exp (-7 * (k : α)) := by
  induction rows generalizing k with
  | nil => exact mul_nonneg hu (le_of_lt (E.pos _))
  | cons i l ih =>
    obtain ⟨later, sorted⟩ := List.pairwise_cons.mp order
    have tail := ih sorted (fun j hj => bound j (List.mem_cons_of_mem i hj))
      (d i + 1) later
    have head := bound i List.mem_cons_self
    have first : (k : α) ≤ (d i : α) := by
      obtain ⟨n, eq⟩ := Nat.exists_eq_add_of_le (start i List.mem_cons_self)
      rw [eq, Semiring.natCast_add]
      have : 0 ≤ (n : α) := natCast_nonneg
      grind
    have price := mul_le_mul_of_nonneg_right step (le_of_lt (E.pos (-7 * (d i : α))))
    rw [Semiring.right_distrib, ← E.add, Semiring.mul_assoc, ← E.add] at price
    rw [Semiring.natCast_succ, show -7 * ((d i : α) + 1) = -7 + -7 * (d i : α) by grind] at tail
    refine le_trans (le_trans (OrderedAdd.add_le_add (E.mono ?_) tail) price)
      (mul_le_mul_of_nonneg_left (E.mono ?_) hu) <;> grind

private theorem geometric (E : Exp α) (d : ι → Nat) {x u : α} (hu : 0 ≤ u)
    (step : E.exp x + u * E.exp (-7) ≤ u)
    (distinct : (rows.map d).Nodup) (bound : ∀ i ∈ rows, a i ≤ x - 7 * (d i : α)) :
    total rows (masses E a) ≤ u := by
  let cmp := fun i j => decide (d i ≤ d j)
  have p := List.mergeSort_perm rows cmp
  have sorted : (rows.mergeSort cmp).Pairwise (fun i j => d i ≤ d j) := by
    simpa only [cmp, decide_eq_true_eq] using List.pairwise_mergeSort (le := cmp)
      (by simp [cmp]; omega) (by simp [cmp]; omega) rows
  have fresh : (rows.mergeSort cmp).Pairwise (fun i j => d i ≠ d j) :=
    List.pairwise_map.mp ((p.symm.map d).nodup distinct)
  have order := (List.pairwise_and_iff.mpr ⟨sorted, fresh⟩).imp
    (fun h => Nat.lt_of_le_of_ne h.1 h.2)
  have h := ordered_tail E d hu step order (fun i hi => bound i (p.mem_iff.mp hi)) 0
    (fun _ _ => Nat.zero_le _)
  rwa [permute p, Semiring.natCast_zero, Semiring.mul_zero, E.zero, Semiring.mul_one] at h

/-- One side of the candidate label, with distances counted from zero. -/
theorem candidate_tail (E : Exp α) (d : ι → Nat) (distinct : (rows.map d).Nodup)
    (bound : ∀ i ∈ rows, a i ≤ -1/32 - 7 * (d i : α)) :
    total rows (masses E a) ≤ 1 := by
  obtain ⟨initial, _, ratio⟩ := tail_costs E
  exact geometric E d (by grind) (by grind) distinct bound

/-- The whole validation tail, including the candidate label. -/
theorem validation_tail (E : Exp α) (d : ι → Nat) (distinct : (rows.map d).Nodup)
    (bound : ∀ i ∈ rows, a i ≤ -3 - 7 * (d i : α)) :
    total rows (masses E a) ≤ 1/6 := by
  obtain ⟨_, initial, ratio⟩ := tail_costs E
  exact geometric E d (by grind) (by grind) distinct bound

end Tails

/-- No mass budgets remain as hypotheses. Distances may repeat across
the two sides of y. Within each side they must be distinct. -/
theorem of_distances [DecidableEq ι] (E : Exp α) (rows rest left right : List ι)
    (a b : ι → α) (j t y : ι) (dv dc : ι → Nat)
    (distinct : rows.Nodup) (partition : rows.Perm (j :: t :: y :: rest))
    (sides : rest.Perm (left ++ right))
    (aj : a j = 2) (at0 : a t = 0) (bj : b j = 2) (bt : b t = 0)
    (vn : ((y :: rest).map dv).Nodup)
    (vb : ∀ i ∈ y :: rest, b i ≤ -3 - 7 * (dv i : α))
    (ln : (left.map dc).Nodup) (rn : (right.map dc).Nodup)
    (cb : ∀ i ∈ rest, a i ≤ -1/32 - 7 * (dc i : α)) :
    let truth := gradient E rows a b y t
    (7/2 ≤ a y → truth < 1/4) ∧ (a y ≤ 3/2 → 1/4 < truth) := by
  obtain ⟨reject, accept⟩ := solve E rows rest a b j t y distinct partition aj at0 bj bt
    (validation_tail E dv vn vb)
  refine ⟨reject, fun h => accept h ?_⟩
  have hl := candidate_tail E dc ln fun i hi =>
    cb i (sides.mem_iff.mpr (List.mem_append_left right hi))
  have hr := candidate_tail E dc rn fun i hi =>
    cb i (sides.mem_iff.mpr (List.mem_append_right left hi))
  letI : LeftIdentity (α := α) (· + ·) 0 := ⟨⟩
  letI : LawfulLeftIdentity (α := α) (· + ·) 0 := ⟨AddCommMonoid.zero_add⟩
  letI : Associative (α := α) (· + ·) := ⟨Semiring.add_assoc⟩
  rw [permute sides, total, List.map_append, List.sum_append]
  exact le_trans (OrderedAdd.add_le_add hl hr) (by grind)

end DecisionCertificates.StrictCutoff.Template
