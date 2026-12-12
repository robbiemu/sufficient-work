module

public import KVReads.Halfspace.Tree.Advice
public import KVReads.Halfspace.Geometry.Fanout

/-!
# Recursive geometric writer

The builder tests for a constant key before asking for any sample. For a
nonconstant block it uses a verified header, forms the signature partition
and prepares all child pages. The depth limit is derived from the length
of the block. At depth zero the block is necessarily a singleton.

`base` is the fixed allowance per row per level for the constant-key test,
small attempts, class construction and splitting. The accepted header
carries the additional cost of the sampling algorithm.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

variable {n d : ℕ} {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

/-- Convert a passing bounded sample into writer advice. The fanout
obligation follows from the arrangement bound for the actual signatures. -/
def verified (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) (hd : d ≤ 128)
    (m : Geometry.Mask d) (valid : m.Valid K rows)
    (sample : List (Geometry.Key m.width)) (cap : sample.length ≤ 2 ^ 27)
    (passed : Geometry.PairCheck (fun i => m.project (K i)) rows (Geometry.publish sample))
    (source : ∀ u ∈ sample, ∃ i ∈ rows, m.project (K i) = u) (price : ℕ) :
    Advice K rows :=
  let header := Geometry.publish sample
  ⟨m, valid, header, rfl, passed, cap, source,
    Geometry.fanout _ rows sample (valid.width_le.trans hd) cap, price,
    Grouping.partition rows (fun i => Geometry.signature header (m.project (K i))), rfl⟩

/-- A level of writer randomness provides separate draws for its nodes.
The next level will be independent of all decisions made here. -/
abbrev Supply (K : Fin n → Fin d → ℤ) (A : Type) :=
  A → (rows : Finset (Fin n)) → 0 < rows.card → Advice K rows

def representative (rows : Finset (Fin n)) (hm : 0 < rows.card) : Fin n :=
  rows.min' (Finset.card_pos.mp hm)

theorem rep_mem (rows : Finset (Fin n)) (hm : 0 < rows.card) :
    representative rows hm ∈ rows :=
  rows.min'_mem _

def same (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) (hm : 0 < rows.card) : Prop :=
  ∀ i ∈ rows, K i = K (representative rows hm)

/-- Force the choice of representative before scanning the local row set.
Use its finite-set traversal explicitly since enumeration over every
`Fin n` would inspect the ambient capacity at every node. -/
@[noinline] def equalOn (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) (r : Fin n) :
    Decidable (∀ i ∈ rows, K i = K r) :=
  Finset.decidableDforallFinset

instance (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) (hm : 0 < rows.card) :
    Decidable (same K rows hm) :=
  equalOn K rows (representative rows hm)

theorem same_of_singleton (K : Fin n → Fin d → ℤ) (hm : 0 < rows.card)
    (small : rows.card ≤ 1) : same K rows hm :=
  fun _ hi => congrArg K (Finset.card_le_one_iff.mp small hi (rep_mem _ hm))

theorem varying_large {hm : 0 < rows.card} (varying : ¬ same K rows hm) :
    2 ≤ rows.card := by
  by_contra! h
  exact varying (same_of_singleton K hm (by omega))

def terminal (base : ℕ) (hm : 0 < rows.card) (constant : same K rows hm) :
    Prepared K rows :=
  ⟨.leaf (representative rows hm), .leaf (rep_mem _ hm) constant, base * rows.card⟩

variable {A : Type}

/-- Each recursive call has one fewer possible branching level. The tape
for the current level is inspected only for a nonconstant page. -/
def prepare (base : ℕ) (supply : Supply K A) :
    (e : ℕ) → (Fin e → A) → (rows : Finset (Fin n)) →
      0 < rows.card → rows.card ≤ 2 ^ e → Prepared K rows
  | 0, _, _, hm, small => terminal base hm (same_of_singleton _ hm small)
  | e + 1, tapes, rows, hm, height =>
    if constant : same K rows hm then terminal base hm constant
    else
      let large := varying_large constant
      let a := supply (tapes 0) rows hm
      assemble base a large fun c =>
        prepare base supply e (Fin.tail tapes) (Grouping.groups a.entries c)
          (Finset.card_pos.mpr ((a.split large).occupied c))
          ((a.split large).child_bound height c)

end KVReads.Halfspace.Tree
