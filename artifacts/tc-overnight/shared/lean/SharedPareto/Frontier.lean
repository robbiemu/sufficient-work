module

public import SharedPareto.Prune

/-! Solve a suffix once, extend it by each local option and prune again. -/

@[expose] public section

namespace SharedPareto

def extend (choice : Cost × Nat) (q : Point) : Point :=
  ⟨choice.1.add q.cost, choice.2 :: q.choices⟩

def expand (row : Row) (xs : List Point) : List Point :=
  row.zipIdx.flatMap fun choice => xs.map (extend choice)

def frontier : Table → List Point
  | [] => [⟨⟨0, 0⟩, []⟩]
  | row :: rows => prune (expand row (frontier rows))

variable {row : Row} {rows : Table} {xs : List Point}

/-- Membership in the original table is tested independently by indexing. -/
theorem valid_cons (p : Point) :
    Valid (row :: rows) p ↔
      ∃ choice ∈ row.zipIdx, ∃ q, Valid rows q ∧ extend choice q = p := by
  constructor
  · obtain ⟨cost, _ | ⟨i, rest⟩⟩ := p
    · simp [Valid, evaluate]
    intro h
    cases hc : row[i]? with
    | none => simp [Valid, evaluate, hc] at h
    | some c =>
      cases hd : evaluate rows rest with
      | none => simp [Valid, evaluate, hc, hd] at h
      | some d =>
        simp [Valid, evaluate, hc, hd] at h
        exact ⟨(c, i), List.mem_zipIdx_iff_getElem?.mpr hc, ⟨d, rest⟩, hd, by rw [← h]; rfl⟩
  · rintro ⟨⟨c, i⟩, hi, q, hq, rfl⟩
    have h : row[i]? = some c := List.mem_zipIdx_iff_getElem?.mp hi
    unfold Valid at hq
    simp [Valid, extend, evaluate, h, hq]

/-- A common row choice preserves the dominance comparison on the suffix. -/
theorem extend_noWorse (choice : Cost × Nat) {p q : Point}
    (h : p.cost.NoWorse q.cost) :
    (extend choice p).cost.NoWorse (extend choice q).cost :=
  ⟨Nat.add_le_add_left h.1 _, Nat.add_le_add_left h.2 _⟩

theorem expand_represents (row : Row) (h : Represents (Valid rows) xs) :
    Represents (Valid (row :: rows)) (expand row xs) := by
  constructor
  · intro p hp
    obtain ⟨choice, hc, hmem⟩ := List.mem_flatMap.mp hp
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmem
    exact (valid_cons _).mpr ⟨choice, hc, q, h.sound q hq, rfl⟩
  · intro p hp
    obtain ⟨choice, hc, q, hq, rfl⟩ := (valid_cons _).mp hp
    obtain ⟨r, hr, hrq⟩ := h.covers q hq
    exact ⟨extend choice r, List.mem_flatMap.mpr
      ⟨choice, hc, List.mem_map.mpr ⟨r, hr, rfl⟩⟩, extend_noWorse choice hrq⟩

theorem frontier_represents (rows : Table) : Represents (Valid rows) (frontier rows) := by
  induction rows with
  | nil =>
    constructor
    · intro x hx
      obtain rfl := List.mem_singleton.mp hx
      rfl
    · rintro ⟨c, _ | ⟨i, rest⟩⟩ h
      · simp [Valid, evaluate] at h
        subst c
        exact ⟨_, List.mem_cons_self, .refl _⟩
      · simp [Valid, evaluate] at h
  | cons row rows ih => exact (expand_represents row ih).trans (prune_represents _)

theorem frontier_ordered (rows : Table) : (frontier rows).Pairwise Before := by
  cases rows with
  | nil => simp [frontier]
  | cons row rows => exact prune_ordered _

/-- Distinct entries of a strict staircase cannot cover one another. -/
theorem ordered_unique (h : xs.Pairwise Before) {x y : Point} (hx : x ∈ xs) (hy : y ∈ xs)
    (hxy : x.cost.NoWorse y.cost) : x = y := by
  apply List.Pairwise.forall_of_forall_of_flip
    (R := fun x y => x.cost.NoWorse y.cost → x = y) _ _ _ hx hy hxy
  · exact fun _ _ _ => rfl
  · exact h.imp fun b d => (Nat.not_le_of_lt b.2 d.1).elim
  · exact h.imp fun b d => (Nat.not_le_of_lt b.1 d.2).elim

theorem frontier_exact (rows : Table) : ExactFrontier rows (frontier rows) := by
  have rep := frontier_represents rows
  have ord := frontier_ordered rows
  refine ⟨ord, rep.sound, ?_⟩
  intro c
  constructor
  · intro hc
    obtain ⟨p, hp, rfl⟩ := List.mem_map.mp hc
    refine ⟨⟨p.choices, rep.sound p hp⟩, ?_⟩
    intro w d hd hdp
    obtain ⟨q, hq, hqd⟩ := rep.covers ⟨d, w⟩ hd
    have eq := ordered_unique ord hq hp (hqd.trans hdp)
    subst q
    exact Cost.ext (Nat.le_antisymm hdp.1 hqd.1) (Nat.le_antisymm hdp.2 hqd.2)
  · rintro ⟨⟨w, hw⟩, minimal⟩
    obtain ⟨p, hp, hpc⟩ := rep.covers ⟨c, w⟩ hw
    exact List.mem_map.mpr ⟨p, hp, minimal p.choices p.cost (rep.sound p hp) hpc⟩

end SharedPareto
