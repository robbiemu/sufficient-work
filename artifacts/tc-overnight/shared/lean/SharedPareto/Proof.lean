module

public import SharedPareto.Frontier

/-! The last affordable point has the lowest first loss. -/

@[expose] public section

namespace SharedPareto

def queryBudget (xs : List Point) (budget : Budget) : Option Point :=
  match xs with
  | [] => none
  | p :: ps =>
    if budget.fits p.cost.second then some ((queryBudget ps budget).getD p)
    else none

theorem query_ordered {xs : List Point} (h : xs.Pairwise Before) (budget : Budget) :
    Certificate (· ∈ xs) budget (queryBudget xs budget) := by
  induction xs with
  | nil => simp [queryBudget, Certificate]
  | cons p ps ih =>
    obtain ⟨head, tail⟩ := List.pairwise_cons.mp h
    have cert := ih tail
    rw [queryBudget]
    split
    · rename_i hp
      cases hq : queryBudget ps budget with
      | none =>
        rw [hq] at cert
        refine ⟨List.mem_cons_self, hp, ?_⟩
        intro r hr hb
        rcases List.mem_cons.mp hr with rfl | hr
        · exact Nat.le_refl _
        · exact (cert r hr hb).elim
      | some q =>
        rw [hq] at cert
        obtain ⟨hq', hb, low⟩ := cert
        refine ⟨List.mem_cons_of_mem _ hq', hb, ?_⟩
        intro r hr hbr
        rcases List.mem_cons.mp hr with rfl | hr
        · exact Nat.le_of_lt (head q hq').2
        · exact low r hr hbr
    · rename_i hp
      intro r hr hb
      rcases List.mem_cons.mp hr with rfl | hr
      · exact hp hb
      · exact hp (budget.lower (Nat.le_of_lt (head r hr).1) hb)

/-- The coverage invariant lifts a lower bound over retained points to a
lower bound over the entire feasible set. It lifts infeasibility as well. -/
theorem Represents.certify {valid : Point → Prop} {xs : List Point}
    (rep : Represents valid xs) {budget : Budget} {answer : Option Point}
    (h : Certificate (· ∈ xs) budget answer) : Certificate valid budget answer := by
  cases answer with
  | none =>
    intro q hq hb
    obtain ⟨p, hp, hpq⟩ := rep.covers q hq
    exact h p hp (budget.lower hpq.2 hb)
  | some p =>
    obtain ⟨hp, hb, low⟩ := h
    refine ⟨rep.sound p hp, hb, ?_⟩
    intro q hq hqb
    obtain ⟨r, hr, hrq⟩ := rep.covers q hq
    exact Nat.le_trans (low r hr (budget.lower hrq.2 hqb)) hrq.1

theorem solve : Challenge frontier queryBudget :=
  fun rows => ⟨frontier_exact rows, fun budget =>
    (frontier_represents rows).certify (query_ordered (frontier_ordered rows) budget)⟩

/-- Executable inclusive rational budgets, including fractional and negative values. -/
def query (xs : List Point) (budget : Rat) : Option Point :=
  queryBudget xs (.atMost budget)

theorem rational (rows : Table) (budget : Rat) :
    Certificate (Valid rows) (.atMost budget) (query (frontier rows) budget) :=
  (solve rows).2 _

/-- No outcome is possible exactly when every index list fails the budget
or fails to select a valid option in each row. -/
theorem infeasible_iff (rows : Table) (budget : Rat) :
    query (frontier rows) budget = none ↔
      ¬ ∃ w c, evaluate rows w = some c ∧ (c.second : Rat) ≤ budget := by
  have cert := rational rows budget
  cases h : query (frontier rows) budget with
  | none =>
    rw [h] at cert
    refine ⟨fun _ => ?_, fun _ => rfl⟩
    rintro ⟨w, c, hw, hb⟩
    exact cert ⟨c, w⟩ hw hb
  | some p =>
    rw [h] at cert
    obtain ⟨hp, hb, _⟩ := cert
    exact ⟨by simp, fun hn => (hn ⟨p.choices, p.cost, hp, hb⟩).elim⟩

theorem optimal {rows : Table} {budget : Rat} {p : Point}
    (h : query (frontier rows) budget = some p) :
    evaluate rows p.choices = some p.cost ∧ (p.cost.second : Rat) ≤ budget ∧
    ∀ w c, evaluate rows w = some c → (c.second : Rat) ≤ budget → p.cost.first ≤ c.first := by
  have cert := rational rows budget
  rw [h] at cert
  obtain ⟨hp, hb, low⟩ := cert
  exact ⟨hp, hb, fun w c => low ⟨c, w⟩⟩

/-- Each retained point is returned at its own inclusive threshold. -/
theorem breakpoint {rows : Table} {p : Point} (hp : p ∈ frontier rows) :
    query (frontier rows) p.cost.second = some p := by
  have ord := frontier_ordered rows
  have cert : Certificate (· ∈ frontier rows) (.atMost p.cost.second)
      (query (frontier rows) p.cost.second) := query_ordered ord _
  cases h : query (frontier rows) p.cost.second with
  | none =>
    rw [h] at cert
    exact (cert p hp Rat.le_refl).elim
  | some q =>
    rw [h] at cert
    obtain ⟨hq, hb, low⟩ := cert
    exact congrArg some (ordered_unique ord hq hp
      ⟨low p hp Rat.le_refl, Rat.natCast_le_natCast.mp hb⟩)

end SharedPareto
