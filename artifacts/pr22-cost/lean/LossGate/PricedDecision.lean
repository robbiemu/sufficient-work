module

public import LossGate.PricedPlan

/-! Query a completed curve at an inclusive budget. A priced plan
attaches upper second losses once, before any request arrives. -/

@[expose] public section

namespace LossGate.Priced

open Global (State stateOf pack unpack)

/-- The retained staircase is exactly the set of undominated original states
inside the ceiling. Keys include the unsigned mask, so price ties are explicit. -/
theorem Frontier.memIff {c : Truth} {n : Nat} {cap : Option Nat} {xs : List State}
    (front : Frontier c n cap xs) (s : State) :
    s ∈ xs ↔ (∃ m < 2^n, s = stateOf c n n m) ∧ fits cap s.cost ∧
      ∀ m < 2^n, Dominates (stateOf c n n m) s → stateOf c n n m = s := by
  have only {ps : List State} (stairs : Staircase ps) {x y : State}
      (hx : x ∈ ps) (hy : y ∈ ps) (dom : Dominates x y) : x = y := by
    induction ps with
    | nil => simp at hx
    | cons z zs ih =>
      obtain ⟨head, tail⟩ := List.pairwise_cons.mp stairs
      rcases List.mem_cons.mp hx with eq | xmem
      · subst x
        rcases List.mem_cons.mp hy with same | ymem
        · exact same.symm
        · exact False.elim ((Nat.not_lt_of_ge dom.2) (head y ymem).2)
      · rcases List.mem_cons.mp hy with eq | ymem
        · subst y
          exact False.elim ((Nat.not_lt_of_ge dom.1) (head x xmem).1)
        · exact ih tail xmem ymem
  constructor
  · intro mem
    refine ⟨front.real s mem, front.within s mem, ?_⟩
    intro m hm dom
    obtain ⟨a, ha, better⟩ := front.cover m hm (fitsMono dom.1 (front.within s mem))
    obtain rfl := only front.stairs ha mem (domTrans better dom)
    have costEq := Nat.le_antisymm dom.1 better.1
    have keyEq := Nat.le_antisymm dom.2 better.2
    cases a
    simp only [stateOf] at costEq keyEq ⊢
    rw [costEq, keyEq]
  · rintro ⟨⟨m, hm, rfl⟩, fit, minimal⟩
    obtain ⟨a, mem, dom⟩ := front.cover m hm fit
    obtain ⟨k, hk, eq⟩ := front.real a mem
    rwa [eq, minimal k hk (eq ▸ dom)] at mem

/-- Last point of the inclusive cost prefix. This scan and integer bisection
on a strictly increasing cost list select the same boundary. -/
def point {α : Type} (cost : α → Nat) (budget : Nat) : List α → Option α
  | [] => none
  | x :: xs => if cost x ≤ budget then (point cost budget xs).or (some x) else none

theorem pointMap {α β : Type} (f : α → β) (cost : β → Nat) (B : Nat) (xs : List α) :
    point cost B (xs.map f) = (point (cost ∘ f) B xs).map f := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, point, Function.comp_apply, ih]
    split
    · cases point (cost ∘ f) B xs <;> rfl
    · rfl

def Best (xs : List State) (B : Nat) : Option State → Prop
  | none => ∀ s ∈ xs, B < s.cost
  | some best => best ∈ xs ∧ best.cost ≤ B ∧ ∀ s ∈ xs, s.cost ≤ B → best.key ≤ s.key

theorem pointSpec {xs : List State} (stairs : Staircase xs) (B : Nat) :
    Best xs B (point State.cost B xs) := by
  induction xs with
  | nil => simp [point, Best]
  | cons x xs ih =>
    obtain ⟨head, sorted⟩ := List.pairwise_cons.mp stairs
    have rest := ih sorted
    rw [point]
    split
    · rename_i ok
      cases eq : point State.cost B xs with
      | none =>
        rw [eq] at rest
        refine ⟨by simp, ok, ?_⟩
        intro s hs fit
        rcases List.mem_cons.mp hs with rfl | mem
        · exact Nat.le_refl _
        · exact False.elim (Nat.not_lt_of_ge fit (rest _ mem))
      | some y =>
        rw [eq] at rest
        refine ⟨List.mem_cons_of_mem _ rest.1, rest.2.1, ?_⟩
        intro s hs fit
        rcases List.mem_cons.mp hs with rfl | mem
        · exact Nat.le_of_lt (head y rest.1).2
        · exact rest.2.2 s mem fit
    · rename_i outside
      intro s hs
      rcases List.mem_cons.mp hs with rfl | mem
      · omega
      · have := (head s mem).1
        omega

theorem decodePrice {n price mask : Nat} (hm : mask < 2^n) : pack n price mask / 2^n = price := by
  rw [pack, Nat.add_comm, Nat.add_mul_div_right _ _ (Nat.two_pow_pos n), Nat.div_eq_of_lt hm]
  simp

def reply (n : Nat) : Option State → Reply
  | none => .infeasible
  | some s => .winner (s.key % 2^n) (some (s.key / 2^n))

def exactReply (n B : Nat) : Option Plan → Reply
  | none => .abstain
  | some p => reply n (point State.cost B p.states)

theorem exactReplyDefinitive (n B : Nat) (p : Plan) : exactReply n B (some p) ≠ .abstain := by
  cases h : point State.cost B p.states <;> simp [exactReply, h, reply]

/-- Every budget up to the construction ceiling is answered against all
original masks. An unavailable plan has a distinct abstention reply. -/
theorem exactReplyCorrect {c : Truth} {n B work memory spent : Nat} {cap : Option Nat}
    (query : fits cap B) : Correct true c n B (exactReply n B (exactCurve c n work memory cap spent)) := by
  cases built : exactCurve c n work memory cap spent with
  | none => trivial
  | some p =>
    have front := exactCurveFrontier built
    have best := pointSpec front.stairs B
    change Correct true c n B (reply n (point State.cost B p.states))
    cases result : point State.cost B p.states with
    | none =>
      rw [result] at best
      intro m hm
      apply Nat.lt_of_not_ge
      intro fit
      obtain ⟨x, mem, dom⟩ := front.cover m hm (fitsMono fit query)
      exact Nat.not_lt_of_ge (Nat.le_trans dom.1 fit) (best _ mem)
    | some s =>
      rw [result] at best
      obtain ⟨m, hm, rfl⟩ := front.real s best.1
      simp only [reply, stateOf, unpack hm, decodePrice hm]
      refine ⟨hm, best.2.1, rfl, ?_⟩
      intro k hk fit
      obtain ⟨x, mem, dom⟩ := front.cover k hk (fitsMono fit query)
      have le := Nat.le_trans (best.2.2 x mem (Nat.le_trans dom.1 fit)) dom.2
      apply (packedKey hm hk).mp
      simpa only [Nat.shiftLeft_eq, stateOf, pack] using le

structure Quote where
  cost : Nat
  price : Nat
  mask : Nat
  high : Nat
  deriving Repr, DecidableEq

structure PricePlan where
  quotes : List Quote
  expanded : Nat
  deriving Repr, DecidableEq

def quote (r : Rows) (n : Nat) (s : State) : Quote :=
  let mask := s.key % 2^n
  ⟨s.cost, s.key / 2^n, mask, (total (upper r) n mask).cost⟩

def annotate (r : Rows) (n : Nat) (p : Plan) : PricePlan := ⟨p.states.map (quote r n), p.expanded⟩

def pricePlan (r : Rows) (n work memory : Nat) (spent : Nat := 0) : Option PricePlan :=
  (exactCurve (lower r) n work memory none spent).map (annotate r n)

def priceGate (B : Nat) : Option PricePlan → Reply
  | none => .abstain
  | some p =>
    match point Quote.cost B p.quotes with
    | none => .infeasible
    | some q => if q.high ≤ B then .winner q.mask (some q.price) else .abstain

/-- Input to the priced protocol has exact first cells and nonnegative
second centers and radii. Subtraction on naturals clips at zero. -/
def priceRows (cells : Global.Cells) : Rows := fun i b =>
  let c := cells i b
  ⟨⟨c.center.price, c.center.cost - c.radius.cost⟩,
   ⟨c.center.price, c.center.cost + c.radius.cost⟩⟩

theorem priceRowsValid {cells : Global.Cells} {t : Truth} {n : Nat}
    (valid : Global.ValidCells cells t n) (exact : ∀ i < n, ∀ b, (cells i b).radius.price = 0) :
    Valid true (priceRows cells) t n := by
  intro i hi b
  have bounds := valid i hi b
  have fixed := exact i hi b
  simp only [Global.Within, fixed, Nat.add_zero] at bounds
  simp [priceRows, Contains]; omega


/-- After a completed priced plan declines the upper-cost check, rebuild
with the supplied exact losses and carry the planning work into the cap. -/
def fallbackAfter (t : Truth) (n B work memory : Nat) (p : PricePlan) : Reply :=
  match priceGate B (some p) with
  | .abstain => exactReply n B (exactCurve t n work memory none p.expanded)
  | answer => answer

def withFallback (r : Rows) (t : Truth) (n B work memory : Nat) (spent : Nat := 0) : Reply :=
  match pricePlan r n work memory spent with
  | none => .abstain
  | some p => fallbackAfter t n B work memory p

theorem fallbackDefinitive {t : Truth} {n B work memory : Nat} {p : PricePlan} {q : Plan}
    (wait : priceGate B (some p) = .abstain)
    (built : exactCurve t n work memory none p.expanded = some q) :
    fallbackAfter t n B work memory p ≠ .abstain := by
  simpa [fallbackAfter, wait, built] using exactReplyDefinitive n B q

end LossGate.Priced
