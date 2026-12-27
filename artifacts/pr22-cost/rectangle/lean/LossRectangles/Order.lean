import LossRectangles.Reply

namespace LossRectangles

def Adjacent {α : Type} (R : α → α → Prop) : List α → Prop
  | [] | [_] => True
  | a :: b :: rest => R a b ∧ Adjacent R (b :: rest)

private theorem adjacent_of_pairwise {α : Type} {R : α → α → Prop} :
    ∀ {xs : List α}, xs.Pairwise R → Adjacent R xs
  | [], _ | [_], _ => trivial
  | _ :: _ :: _, h => ⟨(List.pairwise_cons.mp h).1 _ List.mem_cons_self,
      adjacent_of_pairwise h.of_cons⟩

private theorem pairwise_of_adjacent {α : Type} {R : α → α → Prop}
    (trans : ∀ {a b c}, R a b → R b c → R a c) :
    ∀ {xs : List α}, Adjacent R xs → xs.Pairwise R
  | [], _ => .nil
  | [_], _ => by simp
  | a :: b :: rest, h => by
    have tail := pairwise_of_adjacent (R := R) (xs := b :: rest) trans h.2
    refine List.pairwise_cons.mpr ⟨?_, tail⟩
    intro x mem
    rcases List.mem_cons.mp mem with rfl | hr
    · exact h.1
    · exact trans h.1 ((List.pairwise_cons.mp tail).1 _ hr)

theorem pairwise_compare {α : Type} {R : α → α → Prop} {xs : List α}
    (ordered : xs.Pairwise R) {a b : α} (ha : a ∈ xs) (hb : b ∈ xs) :
    a = b ∨ R a b ∨ R b a := by
  induction xs with
  | nil => simp at ha
  | cons x xs ih =>
    obtain ⟨first, tail⟩ := List.pairwise_cons.mp ordered
    rcases List.mem_cons.mp ha with rfl | aTail
    · rcases List.mem_cons.mp hb with rfl | bTail
      · exact Or.inl rfl
      · exact Or.inr (Or.inl (first _ bTail))
    · rcases List.mem_cons.mp hb with rfl | bTail
      · exact Or.inr (Or.inr (first _ aTail))
      · exact ih tail aTail bTail

abbrev Before {n : Nat} (stride : Nat) (v : World n) (a b : Mask n) :=
  total v.cost a < total v.cost b ∧ key stride v b < key stride v a

/-- A complete winning sequence lists exactly the replies that occur, in
order of their first affordable budgets. A winner first occurs at its own cost. -/
def WinningList {n : Nat} (stride : Nat) (v : World n) (xs : List (Mask n)) : Prop :=
  (∀ m, m ∈ xs ↔ ∃ b, Wins stride v b m) ∧ xs.Pairwise (fun a b => total v.cost a < total v.cost b)

def OrderedPossible {n : Nat} (stride : Nat) (r : Box n) (xs : List (Mask n)) : Prop :=
  (∀ m, m ∈ xs ↔ Possible stride r m) ∧
    ∀ v, Valid r v → Adjacent (Before stride v) xs

theorem OrderedPossible.pairwise {n stride : Nat} {r : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible stride r xs) {v : World n} (valid : Valid r v) :
    xs.Pairwise (Before stride v) :=
  pairwise_of_adjacent (fun h g => ⟨Nat.lt_trans h.1 g.1, Nat.lt_trans g.2 h.2⟩) (cert.2 v valid)

private theorem listed_wins {n stride : Nat} {r : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible stride r xs) {v : World n} (valid : Valid r v)
    {m : Mask n} (hm : m ∈ xs) : Wins stride v (total v.cost m) m := by
  refine ⟨Nat.le_refl _, ?_⟩
  intro x fits
  obtain ⟨a, possible, cover⟩ := possible_cover (stride := stride) r x
  have dominated : total v.cost a ≤ total v.cost x ∧ key stride v a ≤ key stride v x := by
    rcases cover with same | better
    · subst a
      exact ⟨Nat.le_refl _, Nat.le_refl _⟩
    · exact ⟨(better v valid).1, Nat.le_of_lt (better v valid).2⟩
  have fitsA := Nat.le_trans dominated.1 fits
  rcases pairwise_compare (cert.pairwise valid) hm ((cert.1 a).mpr possible) with same | ma | am
  · exact same ▸ dominated.2
  · exact False.elim (Nat.not_lt_of_ge fitsA ma.1)
  · exact Nat.le_trans (Nat.le_of_lt am.2) dominated.2

/-- The adjacent strict tests characterize a common full winning list.
The converse starts only with membership of actual winners and cost order. -/
theorem common_order_iff {n stride : Nat} (wide : 2 ^ n ≤ stride) {r : Box n} {xs : List (Mask n)} :
    (∀ v, Valid r v → WinningList stride v xs) ↔ OrderedPossible stride r xs := by
  constructor
  · intro common
    refine ⟨?_, ?_⟩
    · intro m
      constructor
      · intro hm
        exact ⟨_, endpoint_valid r false, ((common _ (endpoint_valid r false)).1 m).mp hm⟩
      · rintro ⟨v, valid, b, win⟩
        exact ((common v valid).1 m).mpr ⟨b, win⟩
    · intro v valid
      obtain ⟨members, increasing⟩ := common v valid
      apply adjacent_of_pairwise
      refine increasing.imp_of_mem ?_
      intro a b _ hb costOrder
      obtain ⟨_, winner⟩ := (members b).mp hb
      have keyOrder := (wins_own_cost winner).2 a (Nat.le_of_lt costOrder)
      have different : key stride v b ≠ key stride v a := by
        intro same
        obtain rfl := key_injective wide same
        exact Nat.lt_irrefl _ costOrder
      exact ⟨costOrder, Nat.lt_of_le_of_ne keyOrder different⟩
  · intro cert v valid
    refine ⟨?_, (cert.pairwise valid).imp (fun h => h.1)⟩
    intro m
    constructor
    · intro hm
      exact ⟨_, listed_wins cert valid hm⟩
    · rintro ⟨b, win⟩
      exact (cert.1 m).mpr ⟨_, valid, b, win⟩

/-- For each strict comparison put the later side of the inequality at
its favorable corner, maximizing the earlier-minus-later difference. -/
theorem before_iff_corners {n stride : Nat} {r : Box n} {a b : Mask n} :
    (∀ v, Valid r v → Before stride v a b) ↔
    total (favorable r b).cost a < total (favorable r b).cost b ∧
      key stride (favorable r a) b < key stride (favorable r a) a := by
  constructor
  · intro h
    exact ⟨(h _ (favorable_valid r b)).1, (h _ (favorable_valid r a)).2⟩
  · rintro ⟨costOrder, keyOrder⟩ v valid
    have dc := (tilt_differences valid.2 b a).1
    change total (tilt r.cost b false) a < total (tilt r.cost b false) b at costOrder
    have dk := favorable_key_difference stride valid a b
    exact ⟨by omega, by omega⟩

def orderPass {n : Nat} (stride : Nat) (r : Box n) : List (Mask n) → Bool
  | [] | [_] => true
  | a :: b :: rest =>
    decide (total (favorable r b).cost a < total (favorable r b).cost b ∧
      key stride (favorable r a) b < key stride (favorable r a) a) &&
    orderPass stride r (b :: rest)

theorem orderPass_iff {n stride : Nat} {r : Box n} : ∀ xs : List (Mask n),
    orderPass stride r xs = true ↔ ∀ v, Valid r v → Adjacent (Before stride v) xs
  | [] | [_] => iff_of_true rfl (fun _ _ => trivial)
  | _ :: b :: rest => by
    rw [orderPass, Bool.and_eq_true, decide_eq_true_eq, ← before_iff_corners, orderPass_iff (b :: rest)]
    exact ⟨fun h v valid => ⟨h.1 v valid, h.2 v valid⟩,
      fun h => ⟨fun v valid => (h v valid).1, fun v valid => (h v valid).2⟩⟩

theorem common_order_iff_checks {n stride : Nat} (wide : 2 ^ n ≤ stride) (r : Box n)
    (xs : List (Mask n)) :
    (∀ v, Valid r v → WinningList stride v xs) ↔
      (∀ m, m ∈ xs ↔ m ∈ survivors stride r) ∧ orderPass stride r xs = true := by
  rw [common_order_iff wide, orderPass_iff]
  simp only [OrderedPossible, survivors_iff_possible]

end LossRectangles
