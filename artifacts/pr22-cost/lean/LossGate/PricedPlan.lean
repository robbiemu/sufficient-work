module

public import LossGate.PricedReduction
public import LossGate.GlobalDecision

/-! Build the exact staircase, optionally up to a ceiling. The minimum
possible total cost is installed before expanding any trade. -/

@[expose] public section

namespace LossGate.Priced

open Global (State stateOf)

def fits (cap : Option Nat) (cost : Nat) : Bool := cap.all (cost ≤ ·)

theorem fitsMono {cap : Option Nat} {a b : Nat} (h : a ≤ b) (ok : fits cap b) : fits cap a := by
  cases cap <;> simp [fits] at *; omega

def clip : Option Nat → List State → List State
  | none, xs => xs
  | some bound, xs => Global.eligible xs bound

private theorem clipStair {xs : List State} (stairs : Staircase xs) (cap : Option Nat) :
    Staircase (clip cap xs) := by
  cases cap with
  | none => exact stairs
  | some bound => exact stairs.sublist (List.takeWhile_sublist _)

private theorem clipMem {xs : List State} (stairs : Staircase xs) (cap : Option Nat) (s : State) :
    s ∈ clip cap xs ↔ s ∈ xs ∧ fits cap s.cost := by
  cases cap with
  | none => simp [clip, fits]
  | some bound =>
    simpa [clip, fits] using Global.memEligible (s := s) (limit := bound)
      (stairs.imp (fun xy => Nat.le_of_lt xy.1))

private theorem clipBump (cap : Option Nat) (xs : List State) (n : Nat) :
    clip cap (xs.map (bump n)) = (clip cap xs).map (bump n) := by
  cases cap with
  | none => rfl
  | some bound => exact List.takeWhile_map

private theorem addAssoc (x y z : State) : (x.add y).add z = x.add (y.add z) := by
  simp [Global.State.add, Nat.add_assoc]

/-- Prefixes here omit the common reference premiums of the pending moves. -/
private structure Prefix (base : State) (cap : Option Nat) (done : List Move) (xs : List State) : Prop where
  stairs : Staircase xs
  real : ∀ s ∈ xs, ∃ y, Reach done y ∧ s = base.add y
  within : ∀ s ∈ xs, fits cap s.cost
  cover : ∀ y, Reach done y → fits cap (base.add y).cost → Covers xs (base.add y)

private def advance (base : State) (cap : Option Nat) (m : Move) (xs : List State) : List State :=
  if fits cap (base.cost + m.cost) then clip cap (transition m xs)
  else xs.map (·.add (m.choice false))

private theorem advanceMem {base : State} {cap : Option Nat} {m : Move} {xs : List State}
    (stairs : Staircase xs) {s : State} (mem : s ∈ advance base cap m xs) :
    ∃ x ∈ xs, ∃ b, s = x.add (m.choice b) := by
  unfold advance at mem
  split at mem
  · exact transitionMem ((clipMem (transitionStair stairs m) cap s).mp mem).1
  · obtain ⟨x, hx, eq⟩ := List.mem_map.mp mem
    exact ⟨x, hx, false, eq.symm⟩

private theorem Prefix.step {base : State} {cap : Option Nat} {done : List Move}
    {xs : List State} (prev : Prefix base cap done xs) (m : Move) :
    Prefix base cap (m :: done) (advance base cap m xs) := by
  constructor
  · unfold advance
    split
    · exact clipStair (transitionStair prev.stairs m) cap
    · apply List.pairwise_map.mpr
      exact prev.stairs.imp (by intro a b h; simp [Global.State.add, Move.choice]; exact h)
  · intro s hs
    obtain ⟨x, hx, b, rfl⟩ := advanceMem prev.stairs hs
    obtain ⟨y, hy, rfl⟩ := prev.real x hx
    exact ⟨y.add (m.choice b), ⟨b, y, hy, rfl⟩, addAssoc ..⟩
  · intro s hs
    unfold advance at hs
    split at hs
    · exact ((clipMem (transitionStair prev.stairs m) cap s).mp hs).2
    · obtain ⟨x, hx, rfl⟩ := List.mem_map.mp hs
      simpa [Global.State.add, Move.choice] using prev.within x hx
  · rintro _ ⟨b, y, hy, rfl⟩ ok
    have before : fits cap (base.add y).cost :=
      fitsMono (by simp [Global.State.add]) ok
    obtain ⟨x, hx, prevDom⟩ := prev.cover y hy before
    have dom : Dominates (x.add (m.choice b)) (base.add (y.add (m.choice b))) := by
      rw [← addAssoc]
      exact domAdd prevDom ⟨Nat.le_refl _, Nat.le_refl _⟩
    unfold advance
    split
    · obtain ⟨s, hs, better⟩ := transitionCover prev.stairs m hx b
      have final := domTrans better dom
      exact ⟨s, (clipMem (transitionStair prev.stairs m) cap s).mpr ⟨hs, fitsMono final.1 ok⟩, final⟩
    · rename_i outside
      have stay : b = false := by
        cases b with
        | false => rfl
        | true =>
          exact False.elim (outside (fitsMono (by simp [Global.State.add, Move.choice]) ok))
      subst b
      exact ⟨_, List.mem_map.mpr ⟨x, hx, rfl⟩, dom⟩

/-- Sort by nonincreasing gain/cost using exact integer comparisons. The
reduction prepends rows, so reverse first to restore input tie order. -/
def schedule (ms : List Move) : List Move :=
  ms.reverse.mergeSort (fun a b => decide (b.gain * a.cost ≤ a.gain * b.cost))

def reserve : List Move → Nat
  | [] => 0
  | m :: ms => m.gain + reserve ms

structure Plan where
  states : List State
  expanded : Nat
  deriving Repr, DecidableEq

/-- During an actual pass pending premiums are already in the keys. A move
that cannot fit is skipped before either capacity check. On expansion,
charge twice the old length and require three times that length to fit. -/
def walk (minCost : Nat) (cap : Option Nat) (work memory : Nat) (p : Plan) : List Move → Option Plan
  | [] => some p
  | m :: ms =>
    if fits cap (minCost + m.cost) then
      let used := p.expanded + 2*p.states.length
      if used ≤ work ∧ 3*p.states.length ≤ memory then
        walk minCost cap work memory ⟨clip cap (mergeShift m p.states), used⟩ ms
      else none
    else walk minCost cap work memory p ms

theorem capacityAbstains {minCost work memory : Nat} {cap : Option Nat} {p : Plan} {m : Move}
    (eligible : fits cap (minCost + m.cost))
    (over : work < p.expanded + 2*p.states.length ∨ memory < 3*p.states.length) (ms : List Move) :
    walk minCost cap work memory p (m :: ms) = none := by
  have h : ¬(p.expanded + 2*p.states.length ≤ work ∧ 3*p.states.length ≤ memory) := by omega
  simp [walk, eligible, h]

private theorem walkSpec {base : State} {cap : Option Nat} {done ms : List Move}
    {xs : List State} {work memory : Nat} {p result : Plan}
    (prev : Prefix base cap done xs) (encoded : p.states = xs.map (bump (reserve ms)))
    (built : walk base.cost cap work memory p ms = some result) :
    Prefix base cap (ms.reverse ++ done) result.states := by
  induction ms generalizing done xs p with
  | nil =>
    simp [walk] at built
    subst p
    have bumpZero : bump 0 = id := by funext s; cases s; rfl
    simpa [encoded, reserve, bumpZero] using prev
  | cons m ms ih =>
    have next := prev.step m
    rw [walk] at built
    by_cases eligible : fits cap (base.cost + m.cost)
    · simp only [eligible, ite_true] at built
      split at built
      · have eq : clip cap (mergeShift m p.states) = (advance base cap m xs).map (bump (reserve ms)) := by
          rw [encoded, reserve, mergeShiftSpec, clipBump, advance, ite_eq_left eligible]
        have final := ih next eq built
        simpa using final
      · contradiction
    · rw [ite_eq_right eligible] at built
      have eq : p.states = (advance base cap m xs).map (bump (reserve ms)) := by
        rw [encoded, advance, ite_eq_right eligible]
        simp [reserve, List.map_map, Function.comp_def, bumpStay]
      have final := ih next eq built
      simpa using final

/-- An empty successful curve means that even the base exceeds the ceiling.
An unavailable plan is kept separate. spent includes earlier expanded work. -/
def inOrder (base : State) (ms : List Move) (cap : Option Nat) (work memory spent : Nat) : Option Plan :=
  if fits cap base.cost then walk base.cost cap work memory ⟨[bump (reserve ms) base], spent⟩ ms
  else some ⟨[], spent⟩

def exactCurve (c : Truth) (n work memory : Nat) (cap : Option Nat := none) (spent : Nat := 0) :
    Option Plan :=
  let reduced := prepare c n n
  inOrder reduced.base (schedule reduced.moves) cap work memory spent

/-- Real, increasing-cost, decreasing-key states cover every original mask
that fits the construction ceiling, even if the optional cap binds. -/
structure Frontier (c : Truth) (n : Nat) (cap : Option Nat) (xs : List State) : Prop where
  stairs : Staircase xs
  real : ∀ s ∈ xs, ∃ m < 2^n, s = stateOf c n n m
  within : ∀ s ∈ xs, fits cap s.cost
  cover : ∀ m < 2^n, fits cap (stateOf c n n m).cost → Covers xs (stateOf c n n m)

/-- Any permutation of the reduced moves computes the same all-mask
frontier specification when its own capacity checks succeed. -/
theorem inOrderFrontier {c : Truth} {n : Nat} {r : Reduction} {ms : List Move}
    {cap : Option Nat} {work memory spent : Nat} {p : Plan} (red : ReductionSpec c n n r)
    (ordered : ms.Perm r.moves) (built : inOrder r.base ms cap work memory spent = some p) :
    Frontier c n cap p.states := by
  unfold inOrder at built
  split at built
  · rename_i ok
    have start : Prefix r.base cap [] [r.base] := by
      refine ⟨by simp [Staircase], ?_, by simpa using ok, ?_⟩
      · rintro s hs
        simp only [List.mem_singleton] at hs
        exact ⟨zero, rfl, by simpa using hs⟩
      · rintro y hy _
        change y = zero at hy
        subst y
        exact ⟨r.base, by simp, by simp [Dominates]⟩
    have finished := walkSpec start (by exact rfl) built
    have perm : (ms.reverse ++ []).Perm r.moves := by
      simpa using (List.reverse_perm (l := ms)).trans ordered
    refine ⟨finished.stairs, ?_, finished.within, ?_⟩
    · intro s hs
      obtain ⟨y, hy, rfl⟩ := finished.real s hs
      exact red.real y ((reachPerm perm y).mp hy)
    · intro m hm fit
      obtain ⟨y, hy, dom⟩ := red.cover m hm
      obtain ⟨s, hs, better⟩ := finished.cover y ((reachPerm perm y).mpr hy) (fitsMono dom.1 fit)
      exact ⟨s, hs, domTrans better dom⟩
  · rename_i outside
    cases built
    refine ⟨by simp [Staircase], by simp, by simp, ?_⟩
    intro m hm fit
    obtain ⟨y, _, dom⟩ := red.cover m hm
    apply False.elim
    apply outside
    exact fitsMono (Nat.le_trans (Nat.le_add_right _ _) dom.1) fit

theorem exactCurveFrontier {c : Truth} {n work memory spent : Nat} {cap : Option Nat} {p : Plan}
    (built : exactCurve c n work memory cap spent = some p) : Frontier c n cap p.states := by
  apply inOrderFrontier (prepareSpec c n n) _ built
  exact (List.mergeSort_perm _ _).trans (List.reverse_perm _)

end LossGate.Priced
