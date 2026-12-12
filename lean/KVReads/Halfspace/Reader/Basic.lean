module

public import KVReads.Halfspace.Tree.Visits
public import KVReads.Halfspace.Tree.Exact
public import KVReads.Halfspace.Coefficient

/-!
# Replies, charges and row specifications

The reduction consumes paid inclusive replies. Its proof uses the corresponding
row arrays. The single-tree and forest theorems discharge these specifications
by executing the published data structures.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {d n : ℕ}

/-- Counts before any discount for reusing a page. -/
structure Tally where
  calls : ℕ
  visits : ℕ
  inspections : ℕ
  cuts : List ℤ
  deriving Repr, DecidableEq

namespace Tally

def empty : Tally := ⟨0, 0, 0, []⟩
def one (t : ℤ) (r : Reply d) : Tally := ⟨1, r.visits, r.inspections, [t]⟩
def combine (x y : Tally) : Tally :=
  ⟨x.calls + y.calls, x.visits + y.visits, x.inspections + y.inspections, x.cuts ++ y.cuts⟩

/-- The bound scales with the number of probes actually issued. -/
structure Within (v : ℝ) (t : Tally) : Prop where
  nodes : (t.visits:ℝ) ≤ t.calls * v
  children : t.inspections ≤ fanout * t.visits

theorem empty_within (v : ℝ) : Within v empty := by constructor <;> simp [empty]

theorem Within.combine {v : ℝ} {x y : Tally} (hx : Within v x) (hy : Within v y) :
    Within v (x.combine y) := by
  constructor
  · simp only [Tally.combine, Nat.cast_add, add_mul]
    exact add_le_add hx.nodes hy.nodes
  · simp only [Tally.combine, Nat.mul_add]
    exact Nat.add_le_add hx.children hy.children

end Tally

/-- Correctness concerns the inclusive predicate on the original integer dots. -/
structure Answers (s : Fin n → ℤ) (V : Fin n → Fin d → ℤ) (ask : ℤ → Reply d) : Prop where
  count : ∀ T, (ask T).count = ∑ i, if T ≤ s i then 1 else 0
  sum : ∀ T j, (ask T).sum j = ∑ i, if T ≤ s i then V i j else 0

def Paid (v : ℝ) (ask : ℤ → Reply d) : Prop := ∀ T, Tally.Within v (Tally.one T (ask T))

theorem tree_answers {K V : Fin n → Fin d → ℤ} (idx : Index K V) (Q : Fin d → ℤ) :
    Answers (fun i => dot Q (K i)) V (run idx Q) :=
  ⟨run_count idx Q, run_sum idx Q⟩

theorem tree_paid {K V : Fin n → Fin d → ℤ} (idx : Index K V) (Q : Fin d → ℤ) :
    Paid (treeConstant * (n:ℝ)^alpha) (run idx Q) := by
  intro T
  exact ⟨by simpa only [Tally.one, Nat.cast_one, one_mul] using run_visits idx Q T,
    run_inspections idx Q T⟩

/-- A maximum is both an upper bound and the score of a paid row. -/
structure IsPeak (s : Fin n → ℤ) (a : ℤ) : Prop where
  upper : ∀ i, s i ≤ a
  attained : ∃ i, s i = a

/-- Neither an argmax nor an upper score is supplied to the reader. -/
def InRange (s : Fin n → ℤ) (b : ℕ) : Prop :=
  ∀ i, -(2:ℤ)^b ≤ s i ∧ s i < 2^b

theorem peak_exists (s : Fin n → ℤ) (hn : 0 < n) : ∃ a, IsPeak s a := by
  obtain ⟨i, _, h⟩ := Finset.exists_max_image Finset.univ s
    ⟨⟨0, hn⟩, Finset.mem_univ _⟩
  exact ⟨s i, fun j => h j (Finset.mem_univ _), i, rfl⟩

variable {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d}
  {a : ℤ}

theorem Answers.positive (ha : Answers s V ask) (hm : IsPeak s a) (T : ℤ) :
    0 < (ask T).count ↔ T ≤ a := by
  rw [ha.count]
  constructor
  · intro h
    by_contra! ht
    have hnone (i) : ¬ T ≤ s i := not_le_of_gt ((hm.upper i).trans_lt ht)
    simp [hnone] at h
  · intro ht
    obtain ⟨i, hi⟩ := hm.attained
    refine Finset.sum_pos' (fun _ _ => Nat.zero_le _) ⟨i, Finset.mem_univ _, ?_⟩
    simp [hi, ht]

end KVReads.Halfspace
