module

/-!
The logit dot in scripts/tc_strict_dot.cpp, for one row and one example.
Each multiplication and addition carries its own relative perturbation.
There is no assumption on the error in a whole logit. The caller must
justify the local model (including range and rounding), the mapping of
the compiled loop and its inputs to this tree, and any measured norm bounds.
-/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Dot

open Std Lean.Grind

attribute [local instance] Semiring.natCast

variable {α : Type}

section Error
variable [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α] {u : α} {D : Nat}

private theorem growth (hu : 0 ≤ u) (n : Nat) : 1 ≤ (1 + u) ^ n := by
  induction n with
  | zero => rw [Semiring.pow_zero]; exact le_refl _
  | succ n ih =>
    rw [Semiring.pow_succ]
    have := OrderedRing.mul_nonneg (le_trans OrderedRing.zero_le_one ih) hu
    grind

/-- The denominator estimate holds even before imposing the smallness condition. -/
private theorem cross (hu : 0 ≤ u) (n : Nat) :
    (1 + u) ^ n * (1 - (n : α) * u) ≤ 1 := by
  induction n with
  | zero => rw [Semiring.pow_zero, Semiring.natCast_zero]; grind
  | succ n ih =>
    have hn : 0 ≤ (n : α) := OrderedRing.natCast_nonneg
    have loss := OrderedRing.mul_nonneg (show 0 ≤ (n : α) + 1 by grind)
      (OrderedRing.mul_nonneg hu hu)
    have step : (1 + u) * (1 - ((n : α) + 1) * u) ≤ 1 - (n : α) * u := by grind
    rw [Semiring.pow_succ, Semiring.natCast_succ, Semiring.mul_assoc]
    exact le_trans (OrderedRing.mul_le_mul_of_nonneg_left step
      (le_trans OrderedRing.zero_le_one (growth hu n))) ih

/-- The fractional bound retains slack for measured norms. -/
def gamma (D : Nat) (u : α) : α := (D : α) * u / (1 - (D : α) * u)

/-- The guard is D u ≤ 1/2, including equality. -/
theorem gamma_bound (hu : 0 ≤ u) (small : 2 * (D : α) * u ≤ 1) :
    (1 + u) ^ D - 1 ≤ gamma D u ∧ gamma D u ≤ 2 * (D : α) * u := by
  unfold gamma
  have pos : 0 < 1 - (D : α) * u := by grind
  have nonneg := OrderedRing.mul_nonneg (OrderedRing.natCast_nonneg (a := D)) hu
  constructor <;> apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right pos).mp <;>
    rw [Field.div_mul_cancel (Preorder.ne_of_gt pos)]
  · have := cross hu D
    grind
  · have := OrderedRing.mul_nonneg nonneg (OrderedAdd.sub_nonneg_iff.mpr small)
    grind

variable [Max α] [LawfulOrderSup α]

def mag (a : α) := max a (-a)

private theorem mag_nonneg (a : α) : 0 ≤ mag a := by
  have h : a ≤ mag a := left_le_max
  have k : -a ≤ mag a := right_le_max
  grind

private theorem mag_zero : mag (0 : α) = 0 := by
  apply le_antisymm _ (mag_nonneg _)
  exact max_le_iff.mpr ⟨le_refl _, by grind⟩

omit [LawfulOrderLT α] in
private theorem triangle (a b : α) : mag (a + b) ≤ mag a + mag b := by
  apply max_le_iff.mpr
  refine ⟨OrderedAdd.add_le_add left_le_max left_le_max, ?_⟩
  rw [show -(a + b) = -a + -b by grind]
  exact OrderedAdd.add_le_add right_le_max right_le_max

private theorem perturbed {δ : α} (hd : mag δ ≤ u) (a : α) :
    mag (δ * a) ≤ u * mag a := by
  have hu := le_trans (mag_nonneg _) hd
  obtain ⟨hp, hn⟩ := max_le_iff.mp hd
  rcases le_total (a := 0) (b := a) with ha | ha
  · apply le_trans _ (OrderedRing.mul_le_mul_of_nonneg_left (show a ≤ mag a from left_le_max) hu)
    have := OrderedRing.mul_le_mul_of_nonneg_right hp ha
    have := OrderedRing.mul_le_mul_of_nonneg_right hn ha
    apply max_le_iff.mpr
    grind
  · apply le_trans _ (OrderedRing.mul_le_mul_of_nonneg_left (show -a ≤ mag a from right_le_max) hu)
    have := OrderedRing.mul_le_mul_of_nonpos_right hp ha
    have := OrderedRing.mul_le_mul_of_nonpos_right hn ha
    apply max_le_iff.mpr
    grind

/-- One rounding acts on the computed operand, including its earlier errors. -/
private theorem step {δ a b m : α} (hd : mag δ ≤ u) (hb : mag b ≤ m)
    (prev : mag (a - b) ≤ ((1 + u) ^ D - 1) * m) :
    mag (a * (1 + δ) - b) ≤ ((1 + u) ^ (D + 1) - 1) * m := by
  have ha : mag a ≤ (1 + u) ^ D * m := by
    have h := triangle (a - b) b
    rw [show a - b + b = a by grind] at h
    grind
  have hδ := le_trans (perturbed hd a)
    (OrderedRing.mul_le_mul_of_nonneg_left ha (le_trans (mag_nonneg δ) hd))
  rw [show a * (1 + δ) - b = (a - b) + δ * a by grind, Semiring.pow_succ]
  exact le_trans (triangle _ _) (by grind)

/-- A zero accumulator, a rounded product at index j, or a rounded addition. -/
inductive Tree (α : Type) where
  | zero
  | prod (j : Nat) (δ : α)
  | add (left right : Tree α) (δ : α)

namespace Tree

def depth : Tree α → Nat
  | .zero => 0
  | .prod .. => 1
  | .add l r _ => max l.depth r.depth + 1

def Valid (u : α) : Tree α → Prop
  | .zero => True
  | .prod _ δ => mag δ ≤ u
  | .add l r δ => l.Valid u ∧ r.Valid u ∧ mag δ ≤ u

/-- The sum over product leaves with no perturbations. -/
def sum (f : Nat → α) : Tree α → α
  | .zero => 0
  | .prod j _ => f j
  | .add l r _ => l.sum f + r.sum f

/-- f j is the unrounded product of the operands actually used. -/
def rounded (f : Nat → α) : Tree α → α
  | .zero => 0
  | .prod j δ => f j * (1 + δ)
  | .add l r δ => (l.rounded f + r.rounded f) * (1 + δ)

private theorem mag_sum (t : Tree α) (f : Nat → α) : mag (t.sum f) ≤ t.sum (mag ∘ f) := by
  induction t with
  | zero => rw [sum, sum, mag_zero]; exact le_refl _
  | prod => exact le_refl _
  | add l r _ ihl ihr => exact le_trans (triangle _ _) (OrderedAdd.add_le_add ihl ihr)

omit [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [Max α]
  [LawfulOrderSup α] in
private theorem sum_sub (t : Tree α) (f g : Nat → α) :
    t.sum f - t.sum g = t.sum (fun j => f j - g j) := by
  induction t with
  | zero => rw [sum, sum, sum]; grind
  | prod => rfl
  | add l r _ ihl ihr => rw [sum, sum, sum, ← ihl, ← ihr]; grind

variable {t : Tree α}

/-- The bound uses absolute products, including for a vanishing exact dot. -/
theorem roundoff (hu : 0 ≤ u) (h : t.Valid u) (depth_le : t.depth ≤ D) (f : Nat → α) :
    mag (t.rounded f - t.sum f) ≤ ((1 + u) ^ D - 1) * t.sum (mag ∘ f) := by
  induction t generalizing D with
  | zero =>
    rw [rounded, sum, sum, Semiring.mul_zero, AddCommGroup.sub_self, mag_zero]
    exact le_refl _
  | prod j δ =>
    cases D with
    | zero => simp [depth] at depth_le
    | succ D =>
      apply step h (le_refl _)
      rw [sum, AddCommGroup.sub_self, mag_zero]
      exact OrderedRing.mul_nonneg (OrderedAdd.sub_nonneg_iff.mpr (growth hu D)) (mag_nonneg _)
  | add l r δ ihl ihr =>
    obtain ⟨hl, hr, hd⟩ := h
    cases D with
    | zero => simp [depth] at depth_le
    | succ D =>
      obtain ⟨dl, dr⟩ := Nat.max_le.mp (Nat.le_of_succ_le_succ depth_le)
      apply step hd (mag_sum (.add l r δ) f)
      rw [sum, sum, Semiring.left_distrib,
        show l.rounded f + r.rounded f - (l.sum f + r.sum f) =
          (l.rounded f - l.sum f) + (r.rounded f - r.sum f) by grind]
      exact le_trans (triangle _ _) (OrderedAdd.add_le_add (ihl hl dl) (ihr hr dr))

/-- The original feature x and packed feature z need no proximity assumption. -/
theorem packed (hu : 0 ≤ u) (h : t.Valid u) (depth_le : t.depth ≤ D)
    (small : 2 * (D : α) * u ≤ 1) (w x z : Nat → α) :
    mag (t.rounded (fun j => w j * z j) - t.sum (fun j => w j * x j)) ≤
      t.sum (fun j => mag (w j * (z j - x j))) +
        gamma D u * t.sum (fun j => mag (w j * z j)) := by
  let f := fun j => w j * z j
  let g := fun j => w j * x j
  have pack : mag (t.sum f - t.sum g) ≤ t.sum (fun j => mag (w j * (z j - x j))) := by
    rw [sum_sub, show (fun j => f j - g j) = (fun j => w j * (z j - x j)) by
      funext j; dsimp only [f, g]; grind]
    exact mag_sum _ _
  have mass := le_trans (mag_nonneg _) (mag_sum t f)
  have arithmetic := le_trans (roundoff hu h depth_le f)
    (OrderedRing.mul_le_mul_of_nonneg_right (gamma_bound hu small).1 mass)
  change mag (t.rounded f - t.sum g) ≤ _
  rw [show t.rounded f - t.sum g = (t.sum f - t.sum g) + (t.rounded f - t.sum f) by grind]
  exact le_trans (triangle _ _) (OrderedAdd.add_le_add pack arithmetic)

end Tree

end Error

/-- Accumulate increasing indices, with a rounded addition even at index zero. -/
def serial (f : Nat → Tree α) (δ : Nat → α) : Nat → Tree α
  | 0 => .zero
  | n+1 => .add (serial f δ n) (f n) (δ n)

structure Errors (α : Type) where
  product : Nat → α
  lane : Nat → α
  horizontal : Nat → α

/-- The two inner reductions in tile, including all sixteen lanes. -/
def tile (d : Nat) (e : Errors α) : Tree α :=
  serial (fun l => serial (fun k => .prod (16 * k + l) (e.product (16 * k + l)))
    (fun k => e.lane (16 * k + l)) (d / 16)) e.horizontal 16

private theorem serial_depth {f : Nat → Tree α} {n m : Nat} (δ : Nat → α)
    (h : ∀ j < n, (f j).depth ≤ m) : (serial f δ n).depth ≤ m + n := by
  induction n with
  | zero => exact Nat.zero_le _
  | succ n ih =>
    rw [serial, Tree.depth]
    have := ih fun j hj => h j (by omega)
    have := h n (by omega)
    omega

theorem tile_depth (d : Nat) (e : Errors α) : (tile d e).depth ≤ d / 16 + 17 := by
  rw [show d / 16 + 17 = 1 + d / 16 + 16 by omega]
  refine serial_depth _ fun l _ => serial_depth _ fun k _ => ?_
  exact Nat.le_refl _

variable [Field α]

/-- Sum f over indices 0 through n−1 in the exact field. -/
def sumTo (n : Nat) (f : Nat → α) : α :=
  Nat.rec 0 (fun j acc => acc + f j) n

private theorem serial_sum (f : Nat → Tree α) (δ : Nat → α) (n : Nat) (g : Nat → α) :
    (serial f δ n).sum g = sumTo n (fun j => (f j).sum g) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [serial, Tree.sum, ih]; rfl

private theorem sumTo_add (n : Nat) (f g : Nat → α) :
    sumTo n (fun j => f j + g j) = sumTo n f + sumTo n g := by
  induction n with
  | zero => exact (Semiring.add_zero _).symm
  | succ n ih =>
    change sumTo n _ + (f n + g n) = (sumTo n f + f n) + (sumTo n g + g n)
    rw [ih]
    grind

private theorem sumTo_append (m n : Nat) (f : Nat → α) :
    sumTo (m + n) f = sumTo m f + sumTo n (fun j => f (m + j)) := by
  induction n with
  | zero => exact (Semiring.add_zero _).symm
  | succ n ih =>
    change sumTo (m+n) f + f (m+n) = sumTo m f + (sumTo n _ + f (m+n))
    rw [ih, Semiring.add_assoc]

private theorem blocks (n : Nat) (f : Nat → α) :
    sumTo 16 (fun l => sumTo n (fun k => f (16 * k + l))) = sumTo (16 * n) f := by
  induction n with
  | zero =>
    suffices ∀ j : Nat, sumTo j (fun _ => (0 : α)) = 0 from this 16
    intro j
    induction j with
    | zero => rfl
    | succ j ih => exact (Semiring.add_zero _).trans ih
  | succ n ih =>
    change sumTo 16 (fun l => sumTo n (fun k => f (16 * k + l)) + f (16 * n + l)) = _
    rw [sumTo_add, ih, Nat.mul_succ, sumTo_append]

/-- Exact coverage, independent of the perturbations or the summand. -/
theorem tile_sum {d : Nat} (full : 16 ∣ d) (e : Errors α) (f : Nat → α) :
    (tile d e).sum f = sumTo d f := by
  simp only [tile, serial_sum, Tree.sum, blocks, Nat.mul_div_cancel' full]

variable [Max α] [LE α] {u : α} {d : Nat} {e : Errors α}

/-- Only the perturbations actually consumed are constrained. -/
structure Errors.Valid (e : Errors α) (d : Nat) (u : α) : Prop where
  product : ∀ j < d, mag (e.product j) ≤ u
  lane : ∀ j < d, mag (e.lane j) ≤ u
  horizontal : ∀ j < 16, mag (e.horizontal j) ≤ u

private theorem serial_valid {n : Nat} {f : Nat → Tree α} {δ : Nat → α}
    (hf : ∀ j < n, (f j).Valid u) (hδ : ∀ j < n, mag (δ j) ≤ u) :
    (serial f δ n).Valid u := by
  induction n with
  | zero => exact True.intro
  | succ n ih =>
    exact ⟨ih (fun j hj => hf j (by omega)) (fun j hj => hδ j (by omega)),
      hf n (by omega), hδ n (by omega)⟩

theorem tile_valid (h : e.Valid d u) : (tile d e).Valid u := by
  refine serial_valid (fun l hl => serial_valid ?_ ?_) h.horizontal
  · exact fun k hk => h.product (16 * k + l) (by omega)
  · exact fun k hk => h.lane (16 * k + l) (by omega)

variable [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α] [LawfulOrderSup α]

/-- A packed or unpacked logit compared to the original dot. -/
theorem tile_error (full : 16 ∣ d) (hu : 0 ≤ u) (h : e.Valid d u)
    (small : 2 * ((d / 16 + 17 : Nat) : α) * u ≤ 1) (w x z : Nat → α) :
    mag ((tile d e).rounded (fun j => w j * z j) - sumTo d (fun j => w j * x j)) ≤
      sumTo d (fun j => mag (w j * (z j - x j))) +
        gamma (d / 16 + 17) u * sumTo d (fun j => mag (w j * z j)) := by
  simpa only [tile_sum full] using
    Tree.packed hu (tile_valid h) (tile_depth d e) small w x z

/-- Upper bound on an exact Euclidean norm, with no square-root primitive. -/
def NormBound (d : Nat) (x : Nat → α) (M : α) : Prop :=
  0 ≤ M ∧ sumTo d (fun j => x j ^ 2) ≤ M ^ 2

private theorem scaled (d : Nat) (w z : Nat → α) (a b : α) :
    2 * a * b * sumTo d (fun j => mag (w j * z j)) ≤
      a ^ 2 * sumTo d (fun j => w j ^ 2) + b ^ 2 * sumTo d (fun j => z j ^ 2) := by
  induction d with
  | zero =>
    change 2 * a * b * 0 ≤ a ^ 2 * 0 + b ^ 2 * 0
    grind
  | succ d ih =>
    have term : 2 * a * b * mag (w d * z d) ≤ a ^ 2 * w d ^ 2 + b ^ 2 * z d ^ 2 := by
      unfold mag
      rcases max_eq_or (a := w d * z d) (b := -(w d * z d)) with h | h
      · have := OrderedRing.sq_nonneg (a := a * w d - b * z d)
        rw [h]
        grind
      · have := OrderedRing.sq_nonneg (a := a * w d + b * z d)
        rw [h]
        grind
    change 2 * a * b * (sumTo d _ + mag (w d * z d)) ≤
      a ^ 2 * (sumTo d _ + w d ^ 2) + b ^ 2 * (sumTo d _ + z d ^ 2)
    grind

/-- Scale by S+N² and S+M² where S is the absolute product sum.
The excess factors as (2S+M²+N²)(S²−M²N²), avoiding division at a zero norm. -/
theorem absolute_products {w z : Nat → α} {M N : α}
    (hw : NormBound d w M) (hz : NormBound d z N) :
    sumTo d (fun j => mag (w j * z j)) ≤ M * N := by
  let S := sumTo d (fun j => mag (w j * z j))
  have scaled_bound (a b : α) : 2 * a * b * S ≤ a ^ 2 * M ^ 2 + b ^ 2 * N ^ 2 :=
    le_trans (scaled d w z a b) (OrderedAdd.add_le_add
      (OrderedRing.mul_le_mul_of_nonneg_left hw.2 OrderedRing.sq_nonneg)
      (OrderedRing.mul_le_mul_of_nonneg_left hz.2 OrderedRing.sq_nonneg))
  apply not_lt.mp
  intro bad
  have mn := OrderedRing.mul_nonneg hw.1 hz.1
  have pos : 0 < S := lt_of_le_of_lt mn bad
  have aa : 0 ≤ M ^ 2 := OrderedRing.sq_nonneg
  have bb : 0 ≤ N ^ 2 := OrderedRing.sq_nonneg
  have excess := OrderedRing.mul_pos (show 0 < 2*S + M^2 + N^2 by grind)
    (OrderedRing.mul_pos (show 0 < S - M*N by exact OrderedAdd.sub_pos_iff.mpr bad)
      (show 0 < S + M*N by grind))
  have := scaled_bound (S + N ^ 2) (S + M ^ 2)
  grind

/-- Uniform logit error from ideal upper bounds on the three norms. -/
theorem logit (full : 16 ∣ d) (hu : 0 ≤ u) (h : e.Valid d u)
    (small : 2 * ((d / 16 + 17 : Nat) : α) * u ≤ 1)
    {w x z : Nat → α} {M E Z : α}
    (hw : NormBound d w M) (he : NormBound d (fun j => z j - x j) E) (hz : NormBound d z Z) :
    mag ((tile d e).rounded (fun j => w j * z j) - sumTo d (fun j => w j * x j)) ≤
      M * (E + gamma (d / 16 + 17) u * Z) := by
  apply le_trans (tile_error full hu h small w x z)
  have k := le_trans (OrderedAdd.sub_nonneg_iff.mpr (growth hu _)) (gamma_bound hu small).1
  apply le_trans (OrderedAdd.add_le_add (absolute_products hw he)
    (OrderedRing.mul_le_mul_of_nonneg_left (absolute_products hw hz) k))
  grind

/-- A binary64 reduction in features or norm. Different reductions may use
different orders. Each must include each of the d products once. Exact adds
to zero can be omitted, so even a serial sum can use depth d. -/
structure Reduction (t : Tree α) (d : Nat) : Prop where
  localError : t.Valid (1 / (2 : α) ^ 53)
  depth : t.depth ≤ 1024
  coverage : ∀ f : Nat → α, t.sum f = sumTo d f

theorem reduction_error {t : Tree α} (h : Reduction t d) (f : Nat → α) :
    mag (t.rounded f - sumTo d f) ≤ 1 / 2 ^ 42 * sumTo d (mag ∘ f) := by
  have unit : (0 : α) ≤ 1 / 2 ^ 53 := by grind
  have cap : 2 * ((1024 : Nat) : α) * (1 / 2 ^ 53) = 1 / 2 ^ 42 := by
    grind
  have small : 2 * ((1024 : Nat) : α) * (1 / 2 ^ 53) ≤ 1 := by rw [cap]; grind
  have mass := le_trans (mag_nonneg _) (Tree.mag_sum t f)
  obtain ⟨lo, hi⟩ := gamma_bound unit small
  rw [← h.coverage, ← h.coverage]
  exact le_trans (Tree.roundoff unit h.localError h.depth f)
    (OrderedRing.mul_le_mul_of_nonneg_right (le_trans lo (cap ▸ hi)) mass)

private theorem mag_idem (x : α) : mag (mag x) = mag x := by
  have := mag_nonneg x
  exact le_antisymm (max_le_iff.mpr ⟨le_refl _, by grind⟩) left_le_max

/-- The 2⁻⁴¹ factor multiplies the *computed* sum of absolute products.
The radius and the two endpoints here are exact field expressions.
An implementation must scale exactly or outwards, and enclose these endpoints. -/
theorem feature {t s : Tree α} (signed : Reduction t d) (absolute : Reduction s d)
    (x v : Nat → α) :
    let f := fun j => x j * v j
    let H := t.rounded f
    let r := 1 / (2 : α) ^ 41 * s.rounded (mag ∘ f)
    H - r ≤ sumTo d f ∧ sumTo d f ≤ H + r := by
  dsimp only
  let f := fun j => x j * v j
  have ha := reduction_error absolute (mag ∘ f)
  rw [show mag ∘ (mag ∘ f) = mag ∘ f by funext j; exact mag_idem _] at ha
  have nonneg := le_trans (mag_nonneg _) (Tree.mag_sum t f)
  rw [signed.coverage] at nonneg
  have lower := (max_le_iff.mp ha).2
  have radius : 1 / (2 : α) ^ 42 * sumTo d (mag ∘ f) ≤
      1 / (2 : α) ^ 41 * s.rounded (mag ∘ f) := by grind
  obtain ⟨lo, hi⟩ := max_le_iff.mp (le_trans (reduction_error signed f) radius)
  grind

/-- The second horizontal addition loses a unit at the binary32 midpoint.
The next product cancels 2²⁴, changing a strict comparison with zero.
The exact sum of absolute products still controls the error. -/
theorem cancellation :
    let e : Errors Rat := ⟨fun _ => 0, fun _ => 0, fun j => if j = 1 then -1/16777217 else 0⟩
    let f : Nat → Rat := fun j =>
      if j = 0 then 4096 * 4096 else if j = 1 then 1 else if j = 2 then -4096 * 4096 else 0
    e.Valid 16 (1 / 2 ^ 24) ∧ (tile 16 e).depth = 18 ∧
      (tile 16 e).rounded f = 0 ∧ sumTo 16 f = 1 ∧ sumTo 16 (mag ∘ f) = 33554433 ∧
      2 * 18 * (1 / 2 ^ 24 : Rat) < 1 := by
  dsimp only
  refine ⟨⟨?_, ?_, ?_⟩, ?_⟩
  · intro _ _; dsimp only; decide +kernel
  · intro _ _; dsimp only; decide +kernel
  · intro j _; dsimp only; split <;> decide +kernel
  · decide +kernel

/-- In binary64, summing 2²⁴, 2⁻³⁰ and −2²⁴ in order loses the middle term.
Both signed and absolute sums use an admissible tree. The radius is 2⁻¹⁶. -/
theorem feature_example :
    let e : Errors Rat := ⟨fun _ => 0, fun _ => 0,
      fun j => if j = 1 then -1 / (2 ^ 54 + 1) else 0⟩
    let f : Nat → Rat := fun j =>
      if j = 0 then 2 ^ 24 else if j = 1 then 1 / 2 ^ 30 else if j = 2 then -(2 ^ 24) else 0
    Reduction (tile 16 e) 16 ∧ (tile 16 e).rounded f = 0 ∧ sumTo 16 f = 1 / 2 ^ 30 ∧
      1 / 2 ^ 41 * (tile 16 e).rounded (mag ∘ f) = 1 / 65536 := by
  dsimp only
  refine ⟨⟨tile_valid ⟨?_, ?_, ?_⟩, le_trans (tile_depth _ _) (by decide +kernel),
    tile_sum (by decide +kernel) _⟩, by decide +kernel⟩
  · intro _ _; dsimp only; decide +kernel
  · intro _ _; dsimp only; decide +kernel
  · intro j _; dsimp only; split <;> decide +kernel

/-- At D u = 1/2 the gamma comparison is tight. Past the guard it can fail. -/
theorem boundary :
    let γ : Rat → Rat := fun u => 2 * u / (1 - 2 * u)
    γ (1/4) = 2 * 2 * (1/4) ∧ 2 * 2 * (3/8) < γ (3/8) := by
  decide +kernel

end DecisionCertificates.StrictCutoff.Dot
