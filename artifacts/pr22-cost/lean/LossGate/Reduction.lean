module

public import LossGate.Model

/-! Eliminate an option only with endpoint dominance. Keep every
remaining combination, including optimistic non-frontier points. -/

@[expose] public section

namespace LossGate

abbrev Beats (x y : Point) : Prop :=
  Earlier x.hi.price x.mask y.lo.price y.mask ∧ x.hi.cost ≤ y.lo.cost

def keep (r : Rows) (i : Nat) : List Bool :=
  let x := tile r i false
  let y := tile r i true
  if Beats x y then [false] else if Beats y x then [true] else [false, true]

/-- Actual losses are absent from both keep and the Cartesian product. -/
def points (r : Rows) : Nat → List Point
  | 0 => [⟨⟨⟨0,0⟩, ⟨0,0⟩⟩, 0⟩]
  | i+1 =>
    let xs := points r i
    (keep r i).flatMap (fun b => xs.map (Point.add (tile r i b)))

def count (r : Rows) : Nat → Nat
  | 0 => 1
  | i+1 => (keep r i).length * count r i

theorem countPoints (r : Rows) (n : Nat) : (points r n).length = count r n := by
  induction n with
  | zero => rfl
  | succ i ih =>
    simp only [points, count, List.length_flatMap, List.length_map, ih,
      List.map_const', List.sum_replicate_nat]

theorem keepCovers {priced : Bool} {r : Rows} {t : Truth} {i : Nat}
    (valid : ∀ b, Contains priced (r i b) (t i b)) (b : Bool) :
    ∃ a ∈ keep r i, NoWorse (t i a) (bit i a) (t i b) (bit i b) := by
  have h₀ := valid false
  have h₁ := valid true
  simp only [NoWorse, AtMost, Contains] at h₀ h₁ ⊢
  by_cases left : Beats (tile r i false) (tile r i true)
  · refine ⟨false, by simp [keep, ite_eq_left left], ?_⟩
    simp only [Beats, Earlier, tile] at left
    cases b <;> omega
  by_cases right : Beats (tile r i true) (tile r i false)
  · refine ⟨true, by simp [keep, ite_eq_right left, ite_eq_left right], ?_⟩
    simp only [Beats, Earlier, tile] at right
    cases b <;> omega
  exact ⟨b, by cases b <;> simp [keep, left, right], by omega⟩

private theorem memStep {r : Rows} {i : Nat} {x : Point} :
    x ∈ points r (i+1) ↔
      ∃ b ∈ keep r i, ∃ y ∈ points r i, (tile r i b).add y = x := by
  simp only [points, List.mem_flatMap, List.mem_map]

variable {priced : Bool} {r : Rows} {t : Truth} {n : Nat}

/-- The enumerator sums exactly the endpoints of each selected mask. -/
theorem endpoints (x : Point) (hx : x ∈ points r n) :
    x.mask < 2^n ∧ x.toBounds = ⟨total (lower r) n x.mask, total (upper r) n x.mask⟩ := by
  induction n generalizing x with
  | zero =>
    simp only [points, List.mem_singleton] at hx
    subst x
    exact ⟨by decide, rfl⟩
  | succ i ih =>
    obtain ⟨b, _, y, hy, rfl⟩ := memStep.mp hx
    obtain ⟨small, bound⟩ := ih y hy
    refine ⟨joinMask b small, ?_⟩
    simp only [Point.add, tile, bound, totalStep _ b small]
    rfl

theorem retainedValid (valid : Valid priced r t n) (x : Point) (hx : x ∈ points r n) :
    x.mask < 2^n ∧ Contains priced x.toBounds (total t n x.mask) := by
  obtain ⟨small, eq⟩ := endpoints x hx
  exact ⟨small, eq.symm ▸ totalValid valid small⟩

/-- Simultaneously replace all discarded bits. A retained witness is
    no dearer on either the true key or the true cost. -/
theorem retainedCover (valid : Valid priced r t n) (m : Nat) (hm : m < 2^n) :
    ∃ x ∈ points r n, NoWorse (total t n x.mask) x.mask (total t n m) m := by
  induction n generalizing m with
  | zero =>
    have : m = 0 := by simpa using hm
    subst m
    simp [points, NoWorse, AtMost]
  | succ i ih =>
    obtain ⟨b, k, small, rfl⟩ := splitMask hm
    obtain ⟨a, ha, row⟩ := keepCovers (valid i (by omega)) b
    have prev : Valid priced r t i := fun j hj => valid j (by omega)
    obtain ⟨y, hy, tail⟩ := ih prev k small
    have h := (retainedValid prev y hy).1
    refine ⟨(tile r i a).add y, memStep.mpr ⟨a, ha, y, hy, rfl⟩, ?_⟩
    simp only [Point.add, tile, totalStep t a h, totalStep t b small]
    exact row.add tail

end LossGate
