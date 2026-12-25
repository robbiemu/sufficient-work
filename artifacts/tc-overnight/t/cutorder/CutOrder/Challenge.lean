module

/-!
The offline map receives all affine rows. The online decision tree receives
only the cached order and direction bits. Each internal node inspects one ID.
-/

@[expose] public section

open Std Lean.Grind

namespace CutOrder

variable {R : Type} {n : Nat}

structure Row (R : Type) where
  a : R
  b : R

def Row.score [Field R] (r : Row R) (t : R) : R := r.a + t * r.b

structure Cache (n : Nat) where
  order : Vector (Fin n) n
  negative : Vector Bool n

def Cache.idAt (c : Cache n) (j : Fin n) : Fin n := c.order[j.val]

def Cache.Permutation (c : Cache n) : Prop := c.order.toList.Perm (List.finRange n)

def orient (negative bit : Bool) : Bool := if negative then !bit else bit

def Cache.test (c : Cache n) (q : Fin n → Bool) (j : Fin n) : Bool :=
  let i := c.idAt j
  orient c.negative[i.val] (q i)

/-- Every true test precedes every false test. -/
def Cache.Monotone (c : Cache n) (q : Fin n → Bool) : Prop :=
  ∀ i j : Fin n, i < j → c.test q j = true → c.test q i = true

def Cache.Prefix (c : Cache n) (q : Fin n → Bool) (k : Nat) : Prop :=
  k ≤ n ∧ ∀ j : Fin n, c.test q j = decide (j.val < k)

structure Answer (n : Nat) where
  cut : Nat
  bits : Vector Bool n

structure Run (n : Nat) where
  answer : Answer n
  probes : List (Fin n × Bool)

/-- Only a query node can request a bit. The continuation sees just its reply. -/
inductive Tree (n : Nat) where
  | done (a : Answer n)
  | ask (i : Fin n) (next : Bool → Tree n)

def Tree.run (q : Fin n → Bool) : Tree n → Run n
  | .done a => ⟨a, []⟩
  | .ask i next =>
    let bit := q i
    let rest := (next bit).run q
    ⟨rest.answer, (i, bit) :: rest.probes⟩

/-- Least d with n + 1 ≤ 2^d. -/
def budget (n : Nat) : Nat := if n = 0 then 0 else n.log2 + 1

def Exact [Field R] [LT R] (rows : Fin n → Row R) (t : R) (q : Fin n → Bool) : Prop :=
  ∀ i, q i = true ↔ 0 < (rows i).score t

/-- One reusable cache per input. The cost bound holds even for inconsistent
    bits. Recovery requires exact strict comparisons at one common parameter. -/
structure Challenge [Field R] [LT R] (prepare : (Fin n → Row R) → Cache n)
    (plan : Cache n → Tree n) : Prop where
  permutation : ∀ rows, (prepare rows).Permutation
  directions : ∀ rows i, (prepare rows).negative[i.val] = true ↔ (rows i).b < 0
  cost : ∀ rows q,
    let run := (plan (prepare rows)).run q
    run.probes.length ≤ budget n ∧ (run.probes.map Prod.fst).Nodup
  recover : ∀ rows t q, Exact rows t q →
    let a := ((plan (prepare rows)).run q).answer
    (prepare rows).Prefix q a.cut ∧ ∀ i : Fin n, a.bits[i.val] = q i

end CutOrder
