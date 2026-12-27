module

public import LossGate.GlobalPlan
public import LossGate.Decision

/-! Query the cost-sorted global plan and certify the actual, tie-broken
    winner against all original masks. -/

@[expose] public section

namespace LossGate.Global

def eligible (xs : List State) (limit : Nat) : List State :=
  xs.takeWhile (fun x => decide (x.cost ≤ limit))

theorem memEligible {xs : List State} {s : State} {limit : Nat} (sorted : CostSorted xs) :
    s ∈ eligible xs limit ↔ s ∈ xs ∧ s.cost ≤ limit := by
  induction xs with
  | nil => simp [eligible]
  | cons x xs ih =>
    obtain ⟨first, tail⟩ := List.pairwise_cons.mp sorted
    by_cases ok : x.cost ≤ limit
    · have tailMem := ih tail
      simp [eligible, ok] at tailMem ⊢
      grind
    · simp [eligible, ok]; grind

private theorem eligibleCover {xs : List State} {s : State} {limit : Nat}
    (sorted : CostSorted xs) (cover : Covered xs s) (ok : s.cost ≤ limit) :
    Covered (eligible xs limit) s := by
  rcases cover with mem | ⟨u, hu, v, hv, uv, vs, uc, vc⟩
  · exact Or.inl ((memEligible sorted).mpr ⟨mem, ok⟩)
  · exact Or.inr ⟨u, (memEligible sorted).mpr ⟨hu, by omega⟩,
      v, (memEligible sorted).mpr ⟨hv, by omega⟩, uv, vs, uc, vc⟩

def apart (n e : Nat) (best : State) : Option State → Bool
  | none => true
  | some rival => decide (best.key + (2*e) * 2^n < rival.key)

def release (n B : Nat) (e : Loss) (best : State) (rival : Option State) : Reply :=
  if best.cost + e.cost ≤ B ∧ apart n e.price best rival then
    .winner (best.key % 2^n) none
  else .abstain

theorem releaseAbstains (n B : Nat) (e : Loss) (best : State) (rival : Option State) :
    release n B e best rival = .abstain ↔ B < best.cost + e.cost ∨
      apart n e.price best rival = false := by
  simp [release]; grind

def judge (n B : Nat) (e : Loss) (xs : List State) : Reply :=
  match rank .empty (eligible xs (B + e.cost)) with
  | .empty => .infeasible
  | .one best => release n B e best none
  | .two best rival => release n B e best (some rival)

private theorem releaseCorrect {r : Cells} {t : Truth} {n B : Nat}
    {best : State} {rival : Option State} (valid : ValidCells r t n)
    (real : ∃ m < 2^n, best = stateOf (centers r) n n m)
    (others : ∀ k < 2^n, (total t n k).cost ≤ B →
      stateOf (centers r) n n k = best ∨
      ∃ v, rival = some v ∧ v.key ≤ (stateOf (centers r) n n k).key) :
    Correct false t n B (release n B (allowance r n) best rival) := by
  obtain ⟨m, hm, rfl⟩ := real
  simp only [release]
  split
  · rename_i pass
    have bound := uniformBound valid hm
    have maskEq : (stateOf (centers r) n n m).key % 2^n = m := unpack hm
    rw [maskEq]
    refine ⟨hm, Nat.le_trans bound.2.2.1 pass.1, rfl, ?_⟩
    intro k hk ok
    rcases others k hk ok with eq | ⟨v, rfl, below⟩
    · have masks := congrArg (fun s : State => s.key % 2^n) eq
      have same : k = m := by simpa [stateOf, unpack hk, unpack hm] using masks
      subst k
      exact Or.inr ⟨rfl, Nat.le_refl _⟩
    · have gap : (stateOf (centers r) n n m).key + (2*(allowance r n).price)*2^n < v.key :=
        of_decide_eq_true pass.2
      exact separatedKeys hm hk bound.1 (uniformBound valid hk).2.1 (Nat.lt_of_lt_of_le gap below)
  · trivial

theorem judgeCorrect {r : Cells} {t : Truth} {n B : Nat} {xs : List State}
    (valid : ValidCells r t n) (inv : Invariant (centers r) n n xs) :
    Correct false t n B (judge n B (allowance r n) xs) := by
  let choices := eligible xs (B + (allowance r n).cost)
  have different : Different choices := inv.different.sublist (List.takeWhile_sublist _)
  have real (s : State) (hs : s ∈ choices) := inv.represents s ((memEligible inv.sorted).mp hs).1
  have cover (m : Nat) (hm : m < 2^n) (ok : (total t n m).cost ≤ B) :
      Covered choices (stateOf (centers r) n n m) :=
    eligibleCover inv.sorted (inv.covers m hm)
      (Nat.le_trans (uniformBound valid hm).2.2.2 (Nat.add_le_add_right ok _))
  have ranked := rankSpec choices different
  unfold judge
  change Correct false t n B (match rank .empty choices with
    | .empty => .infeasible
    | .one u => release n B (allowance r n) u none
    | .two u v => release n B (allowance r n) u (some v))
  cases eq : rank .empty choices with
  | empty =>
    rw [eq] at ranked
    intro m hm
    apply Nat.lt_of_not_ge
    intro ok
    exact Leaders.classify ranked (cover m hm ok)
  | one u =>
    rw [eq] at ranked
    apply releaseCorrect valid (real _ ranked.1)
    intro k hk ok
    exact Or.inl (Leaders.classify ranked (cover k hk ok))
  | two u v =>
    rw [eq] at ranked
    apply releaseCorrect valid (real _ ranked.1)
    intro k hk ok
    rcases Leaders.classify ranked (cover k hk ok) with same | next
    · exact Or.inl same
    · exact Or.inr ⟨v, rfl, next⟩

def gate {n : Nat} (B : Nat) : Option (Plan n) → Reply
  | none => .abstain
  | some p => judge n B p.radius p.states

def run (r : Cells) (n B work memory : Nat) : Reply :=
  gate B (plan r n work memory n)

theorem runCorrect {r : Cells} {t : Truth} {n : Nat}
    (valid : ValidCells r t n) (B work memory : Nat) :
    Correct false t n B (run r n B work memory) := by
  unfold run
  cases h : plan r n work memory n with
  | none => trivial
  | some p =>
    obtain ⟨inv, radius⟩ := planInvariant (Nat.le_refl n) h
    rw [gate, radius]
    exact judgeCorrect valid inv

end LossGate.Global

namespace LossGate

/-- Price exactly the mask returned by a successful decision. -/
def withExactPrice (pay : Nat → Nat) : Reply → Reply
  | .winner m _ => .winner m (some (pay m))
  | other => other

/-- Only the winning mask's first loss needs to be supplied to upgrade the contract. -/
theorem exactPriceCorrect {t : Truth} {n B : Nat} {reply : Reply} {pay : Nat → Nat}
    (solved : Correct false t n B reply)
    (exact : ∀ m, reply = .winner m none → pay m = (total t n m).price) :
    Correct true t n B (withExactPrice pay reply) := by
  cases reply with
  | abstain => trivial
  | infeasible => exact solved
  | winner m price =>
    obtain ⟨hm, ok, paid, wins⟩ := solved
    change price = none at paid
    subst price
    exact ⟨hm, ok, congrArg some (exact m rfl), wins⟩

end LossGate
