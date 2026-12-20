module

public import WalshSigns.Scan.Blocks.Pair
public import WalshSigns.Scan.Rough

/-! A run needs only weights, maps and a routine for block requests. It retains
the sign of each input column and its slot at the current depth. The request
trace includes the two last queries for the row totals and original energies. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Slots)

abbrev Maps (q : ℕ) := ∀ i, Rough.Maps q (Slots i)

structure Level (n i : ℕ) where
  rel : Slots i → ℝ
  calls : List (Request n)
  work : ℕ

structure Descent (n : ℕ) where
  root : Layout n 0
  calls : List (Request n)
  work : ℕ

structure Run (X : Type) (n : ℕ) where
  signs : Slots n → ℝ
  z : X → ℝ
  v : X → ℝ
  calls : List (Request n)
  work : ℕ

namespace Work

/- Charge 64 operations per row, padded column and setup, including indexing
and loop control. Each call gets this allowance to build its two index/sign
arrays, issue and record the query, store the vector and combine its entries.
For a cap pair the combination is a difference and a division per row. For a
square pair it is a weighted product and accumulation per row and one comparison.
Each merge gets a further pass to update the slot and sign of every column.
Three passes cover the initial layout and the two output queries. Map preparation
and the internal cost of each block response are charged by the caller. -/

def pass (m n : ℕ) := 64 * (m + 2 ^ n + 1)

def levelCalls (L q : ℕ) := 2 * (12 * L * q ^ 3 + 1)

def factor (L q n : ℕ) :=
  n * (Rough.Work.factor L q + (levelCalls L q + 1) * 64) + 3 * 64

end Work

variable {X : Type} {n i q : ℕ}

def both (pair : Request n × Request n) := [pair.1, pair.2]

def requests (b : Layout n (i + 1)) (r : Rough.Run q X (Slots i)) :=
  r.calls.flatMap (fun I => both (capPair b I)) ++ both (squarePair b r.state.y)

variable [Fintype X] (L : ℕ) (h : Maps q) (query : Query X n) (w : X → ℝ)

def level (b : Layout n (i + 1)) : Level n i :=
  let r := Rough.run L (h i) (coefficients query b)
  let calls := requests b r
  ⟨reversal query b w r.state.y, calls,
    r.work + (calls.length + 1) * Work.pass (Fintype.card X) n⟩

def descend : (i : ℕ) → Layout n i → Descent n
  | 0, b => ⟨b, [], 0⟩
  | i + 1, b =>
    let first := level L h query w b
    let rest := descend i (b.join first.rel)
    ⟨rest.root, first.calls ++ rest.calls, first.work + rest.work⟩

def run : Run X n :=
  let b := leaves n
  let tree := descend L h query w n b
  let root := tree.root.full .identity
  let singletons := b.full .square
  ⟨tree.root.signs, query root, query singletons, tree.calls ++ [root, singletons],
    tree.work + 3 * Work.pass (Fintype.card X) n⟩

end WalshSigns.Scan.Blocks
