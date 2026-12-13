module

public import KVReads.Li.Grid
public import KVReads.Li.Reader.Tape
public import KVReads.Li.Marks

/-! # Enumerating the original IDs

The observable is a finite prefix of a computation. A completed call
keeps the first decisive receipt of each block. The explicit lists use
only the proposed addresses and the supplied window, without a bitmap
of the cache. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (precision lookup lookup_ofFn)

abbrev Reports (B m H : ℕ) := Vector (Marks.Receipt m H) B

variable {B m H : ℕ}

/-- Commit the array only if every block has reported. An absent result
means insufficient observation fuel, never an empty list of hits. -/
def collect {α : Type} (f : Fin B → Option α) : Option (Vector α B) :=
  let a := Vector.ofFn f
  if h : ∀ j, (lookup a j).isSome then
    some (Vector.ofFn fun j => (lookup a j).get (h j))
  else none

theorem collect_of_some {α : Type} {f : Fin B → Option α} {r : Fin B → α}
    (h : ∀ j, f j = some (r j)) : collect f = some (Vector.ofFn r) := by
  have he : f = fun j => some (r j) := funext h
  rw [he]
  simp [collect, lookup_ofFn]

def caps (v : Summary B H) (g : Grid H) (m : ℕ) :=
  fun j => Grid.cap v g (precision (B*m)) j

def observe (s : Scores B m H) (v : Summary B H) (g : Grid H)
    (w : ℕ) (x : Streams B m) (fuel : ℕ) : Option (Reports B m H) :=
  let bounds := Vector.ofFn (caps v g m)
  collect fun j =>
    let c := lookup bounds j
    Marks.run c w degree (Grid.boxesAt s v g j c) (x j) fuel

theorem observe_eq (s : Scores B m H) (v : Summary B H) (g : Grid H)
    (w : ℕ) (x : Streams B m) (fuel : ℕ) :
    observe s v g w x fuel =
      collect fun j => Marks.run (caps v g m j) w degree (Grid.boxes s v g j) (x j) fuel := by
  simp only [observe, lookup_ofFn, caps, Grid.boxes]

/-- Each exclusion test consults only the local window. -/
def hits (R : Window B m) (r : Reports B m H) (h : Fin H) : Finset (Address B m) :=
  addresses fun j => (lookup r j).ids h |>.filter fun i => i ∉ R j

def samplingFee (r : Reports B m H) := ∑ j, (lookup r j).fee

def proposed (r : Reports B m H) := ∑ j, (lookup r j).proposals.card

variable [NeZero B] [NeZero m]

def Matched (s : Scores B m H) (v : Summary B H) (g : Grid H)
    (z : Seeds B m) (r : Reports B m H) : Prop :=
  ∀ j, Marks.Correct (caps v g m j) (Grid.cut s g j)
    (Marks.tape (caps v g m j) (z j)) (lookup r j)

/-- The full-tape statement is simultaneous over all tests. -/
def ExactLists (s : Scores B m H) (R : Window B m) (g : Grid H)
    (u : Address B m → ℝ) (lists : Fin H → Finset (Address B m)) : Prop :=
  ∀ h a, a ∈ lists h ↔
    a ∉ addresses R ∧ u a ≤ weights s h a / ((g h).threshold (precision (B*m)):ℝ)

variable {s : Scores B m H} {v : Summary B H} {g : Grid H}
  {z : Seeds B m} {r : Reports B m H}

theorem Matched.exact (hr : Matched s v g z r) (R : Window B m) :
    ExactLists s R g (complete (caps v g m) z) (hits R r) := by
  rintro h ⟨j,i⟩
  simp only [hits, mem_addresses, mem_filter, (hr j).ids, complete, Grid.cut, and_comm]

theorem Matched.hit_count (hr : Matched s v g z r) (R : Window B m) (h : Fin H) :
    (hits R r h).card ≤ proposed r := by
  rw [hits, address_count, proposed]
  exact sum_le_sum fun j _ => card_le_card ((filter_subset _ _).trans ((hr j).subset h))

theorem Matched.charged (hr : Matched s v g z r) :
    B + m * proposed r ≤ samplingFee r := by
  have h := sum_le_sum (s := univ) fun j _ => (hr j).charged
  simpa [sum_add_distrib, ← mul_sum, proposed, samplingFee] using h

theorem Matched.proposal_fee (hr : Matched s v g z r) : proposed r ≤ samplingFee r :=
  (Nat.le_mul_of_pos_left _ (NeZero.pos m)).trans ((Nat.le_add_left ..).trans hr.charged)

end KVReads.Li
