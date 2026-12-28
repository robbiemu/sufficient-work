import RelativeMenu.Decision

namespace RelativeMenu
open LossRectangles

private theorem head_relation {α : Type} {R : α → α → Prop} {xs : List α} {r a : α}
    (ord : xs.Pairwise R) (first : xs.head? = some r) (member : a ∈ xs) : r = a ∨ R r a := by
  obtain ⟨tail, rfl⟩ := List.head?_eq_some_iff.mp first
  rcases List.mem_cons.mp member with eqn | hm
  · exact Or.inl eqn.symm
  · exact Or.inr ((List.pairwise_cons.mp ord).1 _ hm)

private theorem last_relation {α : Type} {R : α → α → Prop} {xs : List α} {q a : α}
    (ord : xs.Pairwise R) (last : xs.getLast? = some q) (member : a ∈ xs) : a = q ∨ R a q := by
  obtain ⟨front, rfl⟩ := List.getLast?_eq_some_iff.mp last
  rcases List.mem_append.mp member with hm | same
  · exact Or.inr ((List.pairwise_append.mp ord).2.2 _ hm _ List.mem_cons_self)
  · exact Or.inl (List.mem_singleton.mp same)

/-- The endpoints of the certified list implement the client's two lexicographic optimizers. -/
theorem endpoint_optima {n stride : Nat} (wide : 2 ^ n ≤ stride) {box : Box n}
    {xs : List (Mask n)} (cert : OrderedPossible stride box xs) {r q : Mask n}
    (first : xs.head? = some r) (last : xs.getLast? = some q) {v : World n} (hv : Valid box v) :
    (∀ x, total v.cost r ≤ total v.cost x ∧
      (total v.cost r = total v.cost x → key stride v r ≤ key stride v x)) ∧
    (∀ x, key stride v q ≤ key stride v x) := by
  have order := cert.pairwise hv
  have members := ((common_order_iff wide).mpr cert v hv).1
  obtain ⟨_, rWins⟩ := (members r).mp (List.mem_of_head? first)
  have cover (x : Mask n) : ∃ a ∈ xs, total v.cost a ≤ total v.cost x ∧
      key stride v a ≤ key stride v x := by
    obtain ⟨a, possible, same | dom⟩ := possible_cover (stride := stride) box x
    · exact ⟨a, (cert.1 _).mpr possible, same ▸ Nat.le_refl _, same ▸ Nat.le_refl _⟩
    · exact ⟨a, (cert.1 _).mpr possible, (dom v hv).1, Nat.le_of_lt (dom v hv).2⟩
  constructor
  · intro x
    obtain ⟨a, ha, hc, _⟩ := cover x
    refine ⟨?_, fun eqn => (wins_own_cost rWins).2 x (Nat.le_of_eq eqn.symm)⟩
    rcases head_relation order first ha with rfl | before
    · exact hc
    · exact Nat.le_trans (Nat.le_of_lt before.1) hc
  · intro x
    obtain ⟨a, ha, _, hk⟩ := cover x
    rcases last_relation order last ha with rfl | before
    · exact hk
    · exact Nat.le_trans (Nat.le_of_lt before.2) hk

/-- Every position is feasible, even when the two optimizers coincide. -/
theorem menu_feasible {n stride left right : Nat} (wide : 2 ^ n ≤ stride)
    (positive : 0 < left + right) {box : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible stride box xs) {r q : Mask n}
    (first : xs.head? = some r) (last : xs.getLast? = some q) {v : World n} (hv : Valid box v) :
    ∃ m, menuReply stride left right v r q = some m := by
  have order := ((endpoint_optima wide cert first last hv).1 q).1
  have affordable := (affordable_iff_fits positive v.cost r q r).mpr
    (Nat.add_le_add_left (Nat.mul_le_mul_left right order) _)
  cases e : menuReply stride left right v r q with
  | some m => exact ⟨m, rfl⟩
  | none => exact False.elim (Nat.not_lt_of_ge affordable (reply_none_iff.mp e r))

theorem equal_endpoint_cost {n stride left right : Nat} (wide : 2 ^ n ≤ stride)
    (positive : 0 < left + right) {box : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible stride box xs) {r q : Mask n}
    (first : xs.head? = some r) (last : xs.getLast? = some q) {v : World n} (hv : Valid box v)
    (same : total v.cost r = total v.cost q) : menuReply stride left right v r q = some q := by
  rw [menuReply, allowance, same, ← Nat.add_mul, Nat.mul_div_cancel_left _ positive]
  exact (reply_some_iff wide).mpr ⟨Nat.le_refl _, fun x _ => (endpoint_optima wide cert first last hv).2 x⟩

theorem single_winner {n stride left right : Nat} (wide : 2 ^ n ≤ stride)
    (positive : 0 < left + right) {box : Box n} {r : Mask n}
    (cert : OrderedPossible stride box [r]) {v : World n} (hv : Valid box v) :
    menuReply stride left right v r r = some r := by
  exact equal_endpoint_cost wide positive cert (r := r) (q := r) rfl rfl hv rfl

/-- An agreed low/high reply persists at every enclosed budget, in any world and with any list. -/
theorem reply_between {n stride lo mid hi : Nat} (wide : 2 ^ n ≤ stride) (v : World n)
    (lower : lo ≤ mid) (upper : mid ≤ hi) (same : reply stride v lo = reply stride v hi) :
    reply stride v mid = reply stride v lo := by
  cases e : reply stride v lo with
  | none =>
    have high := reply_none_iff.mp (same.symm.trans e)
    exact reply_none_iff.mpr (fun m => Nat.lt_of_le_of_lt upper (high m))
  | some a =>
    have low := (reply_some_iff wide).mp e
    have high := (reply_some_iff wide).mp (same.symm.trans e)
    exact (reply_some_iff wide).mpr ⟨Nat.le_trans low.1 lower,
      fun x hx => high.2 x (Nat.le_trans hx upper)⟩

private theorem allowance_mono {n : Nat} (left right : Nat) (u v : Values n) (r q : Mask n)
    (hr : total u r ≤ total v r) (hq : total u q ≤ total v q) :
    allowance left right u r q ≤ allowance left right v r q :=
  Nat.div_le_div_right (Nat.add_le_add (Nat.mul_le_mul_left _ hr) (Nat.mul_le_mul_left _ hq))

/-- Uniformly certified replies at the bounding absolute ceilings certify the fractional query. -/
theorem sandwich {n stride : Nat} (wide : 2 ^ n ≤ stride) (box : Box n) (left right : Nat)
    (r q : Mask n) (answer : Option (Mask n))
    (atLow : ∀ v, Valid box v → reply stride v (allowance left right (ends box.cost false) r q) = answer)
    (atHigh : ∀ v, Valid box v → reply stride v (allowance left right (ends box.cost true) r q) = answer)
    {v : World n} (hv : Valid box v) : menuReply stride left right v r q = answer := by
  have hr := total_bounds hv.2 r
  have hq := total_bounds hv.2 q
  exact (reply_between wide v (allowance_mono left right _ _ r q hr.1 hq.1)
    (allowance_mono left right _ _ r q hr.2 hq.2) ((atLow _ hv).trans (atHigh _ hv).symm)).trans (atLow _ hv)

end RelativeMenu
