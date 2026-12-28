import LossRectangles.Corner

/-! The dynamic program uses the stride of the completed mask at every
prefix, so appending a common option adds an identical amount to both keys. -/
namespace LossRectangles

def Box.init {n : Nat} (r : Box (n + 1)) : Box n := ⟨r.price.1, r.cost.1⟩

def World.init {n : Nat} (v : World (n + 1)) : World n := ⟨v.price.1, v.cost.1⟩

theorem dominates_append {n stride : Nat} {r : Box (n + 1)} {x m : Mask n}
    (dom : Dominates stride r.init x m) (b : Bool) :
    Dominates stride r (x, b) (m, b) := by
  intro v valid
  have prefixValid : Valid r.init v.init := ⟨valid.1.1, valid.2.1⟩
  obtain ⟨hc, hk⟩ := dom v.init prefixValid
  change total v.cost.1 x ≤ total v.cost.1 m at hc
  change stride * total v.price.1 x + unsigned x < stride * total v.price.1 m + unsigned m at hk
  simp only [DominatesAt, key, total, unsigned, Nat.mul_add]
  omega

/-- Every descending dominance chain can be replaced by a possible
dominator. Its key decreases strictly in the single all-low world. -/
theorem possible_cover {n stride : Nat} (r : Box n) (m : Mask n) :
    ∃ x, Possible stride r x ∧ (x = m ∨ Dominates stride r x m) := by
  let rank (x : Mask n) := key stride (endpoint r false) x
  generalize eqn : rank m = k
  induction k using Nat.strongRecOn generalizing m with
  | ind k ih =>
    by_cases beaten : ∃ y, Dominates stride r y m
    · obtain ⟨y, ym⟩ := beaten
      have smaller : rank y < k := eqn ▸ (ym _ (endpoint_valid r false)).2
      obtain ⟨x, hx, same | xy⟩ := ih (rank y) smaller y rfl
      · exact ⟨x, hx, Or.inr (same ▸ ym)⟩
      · exact ⟨x, hx, Or.inr (dominates_trans xy ym)⟩
    · exact ⟨m, possible_iff_nondominated.mpr (fun y hy => beaten ⟨y, hy⟩), Or.inl rfl⟩

def extend {n : Nat} (xs : List (Mask n)) : List (Mask (n + 1)) :=
  xs.flatMap fun x => [(x, false), (x, true)]

theorem mem_extend {n : Nat} (xs : List (Mask n)) (m : Mask (n + 1)) :
    m ∈ extend xs ↔ m.1 ∈ xs := by
  obtain ⟨x, b⟩ := m
  change (x, b) ∈ (xs.flatMap fun a => [(a, false), (a, true)] : List (Mask n × Bool)) ↔ x ∈ xs
  rw [List.mem_flatMap]
  cases b <;> simp

theorem extend_nodup {n : Nat} {xs : List (Mask n)} (unique : xs.Nodup) : (extend xs).Nodup := by
  induction xs with
  | nil => exact .nil
  | cons x xs ih =>
    obtain ⟨fresh, rest⟩ := List.nodup_cons.mp unique
    change ((x, false) :: (x, true) :: extend xs).Nodup
    refine List.nodup_cons.mpr ⟨?_, List.nodup_cons.mpr ⟨?_, ih rest⟩⟩
    · intro member
      rcases List.mem_cons.mp member with same | memberTail
      · exact Bool.noConfusion (congrArg Prod.snd same)
      · exact fresh ((mem_extend _ _).mp memberTail)
    · exact fun member => fresh ((mem_extend _ _).mp member)

def prune {n : Nat} (stride : Nat) (r : Box n) (xs : List (Mask n)) : List (Mask n) :=
  xs.filter fun m => !(xs.any fun x => decide (DominatesAt stride (favorable r m) x m))

theorem mem_prune {n stride : Nat} {r : Box n} {xs : List (Mask n)} {m : Mask n} :
    m ∈ prune stride r xs ↔ m ∈ xs ∧ ∀ x ∈ xs, ¬ Dominates stride r x m := by
  simp [prune, List.any_eq_false, dominates_iff_corner]

def Covered {n : Nat} (stride : Nat) (r : Box n) (xs : List (Mask n)) : Prop :=
  ∀ m, ∃ x ∈ xs, x = m ∨ Dominates stride r x m

private theorem prune_exact {n stride : Nat} {r : Box n} {xs : List (Mask n)}
    (cover : Covered stride r xs) (m : Mask n) : m ∈ prune stride r xs ↔ Possible stride r m := by
  rw [mem_prune, possible_iff_nondominated]
  constructor
  · rintro ⟨_, within⟩ y ym
    obtain ⟨x, member, same | xy⟩ := cover y
    · exact within x member (same ▸ ym)
    · exact within x member (dominates_trans xy ym)
  · intro nd
    obtain ⟨x, member, same | xm⟩ := cover m
    · exact ⟨same ▸ member, fun y _ => nd y⟩
    · exact False.elim (nd x xm)

def survivors : {n : Nat} → Nat → Box n → List (Mask n)
  | 0, _, _ => [()]
  | _ + 1, stride, r => prune stride r (extend (survivors stride r.init))

theorem survivors_nodup {n : Nat} (stride : Nat) (r : Box n) : (survivors stride r).Nodup := by
  induction n with
  | zero => exact List.nodup_cons.mpr ⟨List.not_mem_nil, .nil⟩
  | succ n ih => exact List.Pairwise.filter _ (extend_nodup (ih r.init))

/-- The executable prunes both one-bit extensions at every stage. Its final
list contains exactly the masks that can win in at least one realization. -/
theorem survivors_iff_possible {n : Nat} (stride : Nat) (r : Box n) (m : Mask n) :
    m ∈ survivors stride r ↔ Possible stride r m := by
  induction n with
  | zero =>
    refine iff_of_true (by cases m; exact List.mem_cons_self) ?_
    exact ⟨endpoint r false, endpoint_valid _ _, 0, Nat.le_refl _, fun _ _ => Nat.le_refl _⟩
  | succ n ih =>
    apply prune_exact
    intro p
    obtain ⟨x, hx, same | better⟩ := possible_cover (stride := stride) r.init p.1
    · exact ⟨p, (mem_extend _ _).mpr ((ih _ _).mpr (same ▸ hx)), Or.inl rfl⟩
    · exact ⟨(x, p.2), (mem_extend _ _).mpr ((ih _ _).mpr hx),
        Or.inr (dominates_append better p.2)⟩

/-- For a fixed budget it suffices to screen possible rivals. Strict
comparison excludes the queried mask even without a separate inequality. -/
theorem always_wins_iff_possible_rivals {n stride budget : Nat} {r : Box n} {m : Mask n} :
    (∀ v, Valid r v → Wins stride v budget m) ↔
    total (ends r.cost true) m ≤ budget ∧
    ¬ ∃ y, Possible stride r y ∧ total (ends r.cost false) y ≤ budget ∧
      key stride (adverse r m) y < key stride (adverse r m) m := by
  rw [always_wins_iff]
  constructor
  · rintro ⟨fits, wins⟩
    refine ⟨fits, ?_⟩
    rintro ⟨y, _, affordable, better⟩
    exact Nat.not_lt_of_ge (wins.2 y affordable) better
  · rintro ⟨fits, noRival⟩
    have lowFits := Nat.le_trans (total_bounds (ends_admitted r.cost true) m).1 fits
    refine ⟨fits, lowFits, ?_⟩
    intro x affordable
    apply Nat.le_of_not_lt
    intro cheaper
    obtain ⟨y, possible, same | better⟩ := possible_cover (stride := stride) r x
    · subst y
      exact noRival ⟨x, possible, affordable, cheaper⟩
    · obtain ⟨hc, hk⟩ := better _ (adverse_valid r m)
      exact noRival ⟨y, possible, Nat.le_trans hc affordable, Nat.lt_trans hk cheaper⟩

def certain {n : Nat} (stride : Nat) (r : Box n) (budget : Nat) (m : Mask n) : Bool :=
  decide (total (ends r.cost true) m ≤ budget) &&
    !(survivors stride r).any (fun y => decide (total (ends r.cost false) y ≤ budget ∧
      key stride (adverse r m) y < key stride (adverse r m) m))

theorem certain_iff {n stride budget : Nat} {r : Box n} {m : Mask n} :
    certain stride r budget m = true ↔ ∀ v, Valid r v → Wins stride v budget m := by
  rw [always_wins_iff_possible_rivals]
  simp [certain, List.any_eq_false, survivors_iff_possible]

end LossRectangles
