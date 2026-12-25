module

public import SharedPareto.Challenge

/-! Ordered insertion with weak dominance. Equal pairs retain one witness. -/

@[expose] public section

namespace SharedPareto

theorem Cost.NoWorse.refl (x : Cost) : x.NoWorse x :=
  ⟨Nat.le_refl _, Nat.le_refl _⟩

theorem Cost.NoWorse.trans {x y z : Cost} (h : x.NoWorse y) (k : y.NoWorse z) :
    x.NoWorse z :=
  ⟨Nat.le_trans h.1 k.1, Nat.le_trans h.2 k.2⟩

/-- Every kept witness is allowed, and every allowed witness is covered. -/
structure Represents (valid : Point → Prop) (kept : List Point) : Prop where
  sound : ∀ x ∈ kept, valid x
  covers : ∀ x, valid x → ∃ y ∈ kept, y.cost.NoWorse x.cost

variable {xs ys : List Point} {p q : Point}

theorem Represents.refl (xs : List Point) : Represents (· ∈ xs) xs :=
  ⟨fun _ h => h, fun x h => ⟨x, h, .refl _⟩⟩

theorem Represents.trans {valid : Point → Prop} (h : Represents valid xs)
    (k : Represents (· ∈ xs) ys) : Represents valid ys := by
  refine ⟨fun x hx => h.sound x (k.sound x hx), ?_⟩
  intro x hx
  obtain ⟨y, hy, hyx⟩ := h.covers x hx
  obtain ⟨z, hz, hzy⟩ := k.covers y hy
  exact ⟨z, hz, hzy.trans hyx⟩

theorem Represents.cons (h : Represents (· ∈ xs) ys) (x : Point) :
    Represents (· ∈ x :: xs) (x :: ys) := by
  constructor
  · intro y hy
    exact List.mem_cons.mpr ((List.mem_cons.mp hy).imp_right (h.sound y))
  · intro y hy
    rcases List.mem_cons.mp hy with rfl | hy
    · exact ⟨y, List.mem_cons_self, .refl _⟩
    obtain ⟨z, hz, hzy⟩ := h.covers y hy
    exact ⟨z, List.mem_cons_of_mem _ hz, hzy⟩

theorem Represents.swap (h : Represents (· ∈ p :: q :: xs) ys) :
    Represents (· ∈ q :: p :: xs) ys := by
  have eq : (· ∈ p :: q :: xs) = (· ∈ q :: p :: xs) := by
    funext x
    simp only [List.mem_cons, or_left_comm]
  rw [← eq]
  exact h

theorem Represents.drop (hq : q ∈ xs) (h : q.cost.NoWorse p.cost) :
    Represents (· ∈ p :: xs) xs := by
  refine ⟨fun _ hx => List.mem_cons_of_mem _ hx, ?_⟩
  intro x hx
  rcases List.mem_cons.mp hx with rfl | hx
  · exact ⟨q, hq, h⟩
  · exact ⟨x, hx, .refl _⟩

/-- Skip a covered candidate, remove covered incumbents and insert an
incomparable point in increasing order of second loss. -/
def insert (p : Point) : List Point → List Point
  | [] => [p]
  | q :: tail =>
    if q.cost.NoWorse p.cost then q :: tail
    else if p.cost.NoWorse q.cost then insert p tail
    else if p.cost.second < q.cost.second then p :: q :: tail
    else q :: insert p tail

theorem insert_represents (x : Point) (xs : List Point) :
    Represents (· ∈ x :: xs) (insert x xs) := by
  induction xs with
  | nil => exact .refl _
  | cons y ys ih =>
    rw [insert]
    split
    · rename_i h
      exact .drop List.mem_cons_self h
    split
    · rename_i h
      exact ((Represents.drop List.mem_cons_self h).trans ih).swap
    split
    · exact .refl _
    · exact (ih.cons y).swap

theorem incomparable_before (h : ¬ p.cost.NoWorse q.cost) (k : ¬ q.cost.NoWorse p.cost)
    (le : p.cost.second ≤ q.cost.second) : Before p q := by
  have first : q.cost.first < p.cost.first := Nat.lt_of_not_ge (fun ge => h ⟨ge, le⟩)
  exact ⟨Nat.lt_of_not_ge (fun ge => k ⟨Nat.le_of_lt first, ge⟩), first⟩

theorem insert_ordered (x : Point) (h : xs.Pairwise Before) :
    (insert x xs).Pairwise Before := by
  induction xs with
  | nil => simp [insert]
  | cons y ys ih =>
    obtain ⟨head, tail⟩ := List.pairwise_cons.mp h
    rw [insert]
    split
    · exact h
    split
    · exact ih tail
    rename_i hyx hxy
    split
    · rename_i hs
      have b := incomparable_before hxy hyx (Nat.le_of_lt hs)
      refine List.pairwise_cons.mpr ⟨?_, h⟩
      intro z hz
      rcases List.mem_cons.mp hz with rfl | hz
      · exact b
      have c := head z hz
      exact ⟨Nat.lt_trans b.1 c.1, Nat.lt_trans c.2 b.2⟩
    · rename_i hs
      refine List.pairwise_cons.mpr ⟨?_, ih tail⟩
      intro z hz
      rcases List.mem_cons.mp ((insert_represents x ys).sound z hz) with rfl | hz
      · exact incomparable_before hyx hxy (Nat.le_of_not_gt hs)
      · exact head z hz

def prune (xs : List Point) : List Point := xs.foldr insert []

theorem prune_represents (xs : List Point) : Represents (· ∈ xs) (prune xs) := by
  induction xs with
  | nil => exact .refl _
  | cons x xs ih => exact (ih.cons x).trans (insert_represents x (prune xs))

theorem prune_ordered (xs : List Point) : (prune xs).Pairwise Before := by
  induction xs with
  | nil => exact .nil
  | cons x xs ih => exact insert_ordered x ih

end SharedPareto
