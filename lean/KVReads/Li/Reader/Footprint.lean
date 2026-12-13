module

public import KVReads.Li.Reader.Call

/-! # Which original rows can be needed?

An address can occur several times, even in different phases. These
sets count distinct addresses. The bit ledger separately pays for
repetitions, for the window, and for all integer directory visits. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (lookup lookup_ofFn)

variable {b B m H : ℕ}

/-- The original row re-scored at each decoded integer maximum. -/
def winners (r : Purchases B m H) : Finset (Address B m) :=
  univ.image fun t : Fin B × Fin H => (t.1, (lookup r t.1).row t.2)

/-- All proposed addresses, including any that lie in the window. -/
def proposals (r : Reports B m H) := addresses fun j => (lookup r j).proposals

def keyRows (p : Plan B m H) (R : Window B m) (r : Reports B m H) :=
  winners p.searches ∪ addresses R ∪ proposals r

def valueRows (R : Window B m) (r : Reports B m H) : Finset (Address B m) :=
  addresses R ∪ univ.biUnion (hits R r)

theorem winners_le (r : Purchases B m H) : (winners r).card ≤ B * H := by
  refine card_image_le.trans ?_
  simp

theorem proposals_card (r : Reports B m H) : (proposals r).card = proposed r :=
  address_count _

theorem keyRows_le (p : Plan B m H) (R : Window B m) (r : Reports B m H) :
    (keyRows p R r).card ≤ B * H + (addresses R).card + proposed r := by
  rw [← proposals_card]
  exact (card_union_le ..).trans (Nat.add_le_add_right
    ((card_union_le ..).trans (Nat.add_le_add_right (winners_le _) _)) _)

variable [NeZero B] [NeZero m] {s : Scores B m H} {v : Summary B H} {g : Grid H}
  {z : Seeds B m} {r : Reports B m H}

theorem Matched.subset (hr : Matched s v g z r) (R : Window B m) (h : Fin H) :
    hits R r h ⊆ proposals r := by
  intro a ha
  exact mem_addresses.mpr ((hr a.1).subset h (mem_filter.mp (mem_addresses.mp ha)).1)

theorem Matched.values (hr : Matched s v g z r) (R : Window B m) :
    valueRows R r ⊆ addresses R ∪ proposals r := by
  apply union_subset_union (Subset.refl _)
  exact biUnion_subset.mpr fun h _ => hr.subset R h

/-- With the integer search receipts fixed, decode the original addresses
and read their scores. This is the source stage of the actual purchase. -/
def rescore (b : ℕ) (r : Purchases B m H) (s : Scores B m H) : Purchases B m H :=
  Vector.ofFn fun j =>
    let batch := (lookup r j).batch
    let answers := Vector.ofFn fun h =>
      let i := Index.decode b (NeZero.pos m) (lookup batch h).search.peak
      (i, s h (j,i))
    ⟨batch, answers⟩

omit [NeZero B] in
theorem rescore_eq (db : Cache b B m) (Q : Queries H) :
    rescore b (purchase db Q) (scores (source db) Q) = purchase db Q := by
  simp only [rescore, purchase, lookup_ofFn, Index.read, Index.indexed_ofFn]
  rfl

omit [NeZero B] in
theorem rescore_local (db : Cache b B m) (Q : Queries H)
    (agree : ∀ h a, a ∈ winners (purchase db Q) → scores (source db) Q h a = s h a) :
    rescore b (purchase db Q) s = purchase db Q := by
  refine Eq.trans ?_ (rescore_eq db Q)
  unfold rescore
  apply congrArg Vector.ofFn
  funext j
  dsimp only
  congr 1
  apply congrArg Vector.ofFn
  funext h
  refine congrArg _ (agree h _ ?_).symm
  apply mem_image.mpr
  refine ⟨(j,h), mem_univ _, ?_⟩
  simp only [purchase, lookup_ofFn, Index.read_row, Index.Receipt.integerPeak]

end KVReads.Li
