module

public import KVReads.Halfspace.Tree.Writer

/-!
# Exact count and signed sums

Proof by induction over the writer's local checks. A pure label either
returns the entire cached aggregate or contributes zero. Only the mixed
case needs the induction hypothesis. The partition then reindexes the
child sums, with no positivity condition on values.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d k : ℕ} {H L : Type}
  {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}
  {groups : Fin k → Finset (Fin n)} {Q : Fin d → ℤ} {T : ℤ}

/-- A specification on the original integer inputs. -/
structure Exact (K V : Fin n → Fin d → ℤ) (rows : Finset (Fin n))
    (Q : Fin d → ℤ) (T : ℤ) (reply : Reply d) : Prop where
  count : reply.count = ∑ i ∈ rows, if T ≤ dot Q (K i) then 1 else 0
  sum : ∀ j, reply.sum j = ∑ i ∈ rows, if T ≤ dot Q (K i) then V i j else 0

namespace Exact

theorem accept (all : ∀ i ∈ rows, T ≤ dot Q (K i)) :
    Exact K V rows Q T (aggregate V rows).take := by
  constructor
  · calc
      _ = ∑ _ ∈ rows, 1 := by simp [aggregate, Aggregate.take]
      _ = _ := Finset.sum_congr rfl fun i hi => (ite_eq_left (all i hi)).symm
  · intro j
    simp only [aggregate, Aggregate.take, packedSum_eq]
    exact Finset.sum_congr rfl fun i hi => (ite_eq_left (all i hi)).symm

theorem reject (none : ∀ i ∈ rows, dot Q (K i) < T) :
    Exact K V rows Q T Reply.empty := by
  constructor
  · symm
    exact Finset.sum_eq_zero fun i hi => ite_eq_right (not_le.mpr (none i hi))
  · intro j
    symm
    exact Finset.sum_eq_zero fun i hi => ite_eq_right (not_le.mpr (none i hi))

theorem leaf {r : Fin n} (constant : ∀ i ∈ rows, K i = K r) :
    Exact K V rows Q T
      (Tree.readLeaf Q T (Vector.ofFn (K r)) (aggregate V rows)) := by
  simp only [Tree.readLeaf, lookup_ofFn_eq]
  split
  · next yes =>
    have ok : Exact K V rows Q T (aggregate V rows).take :=
      accept fun i hi => by rw [constant i hi]; exact yes
    exact ⟨ok.count, ok.sum⟩
  · next no =>
    have ok : Exact K V rows Q T Reply.empty :=
      reject fun i hi => by rw [constant i hi]; exact lt_of_not_ge no
    exact ⟨ok.count, ok.sum⟩

theorem inspect {route : (Fin d → ℤ) → ℤ → Fin k → Decision}
    (ok : Routing K rows groups route) (c : Fin k)
    {r : Reply d} (mixed : Exact K V (groups c) Q T r) :
    Exact K V (groups c) Q T
      (Tree.inspect (route Q T c) (aggregate V (groups c)) (fun _ => r)) := by
  cases e : route Q T c with
  | accept => exact accept (ok.accept Q T c e)
  | reject => exact reject (ok.reject Q T c e)
  | recurse => exact mixed

theorem collect (split : Split rows groups) (parts : Fin k → Reply d)
    (each : ∀ c, Exact K V (groups c) Q T (parts c)) :
    Exact K V rows Q T (Reply.collect (Vector.ofFn parts)) := by
  constructor
  · rw [← split.cover, Finset.sum_biUnion split.disjoint]
    simp only [Reply.collect, lookup_ofFn_eq]
    exact Finset.sum_congr rfl fun c _ => (each c).count
  · intro j
    rw [← split.cover, Finset.sum_biUnion split.disjoint]
    simp only [Reply.collect, lookup_ofFn_eq]
    exact Finset.sum_congr rfl fun c _ => (each c).sum j

end Exact

theorem Plan.Checked.read_exact {choose : Choose d H L} {p : Plan n H L}
    (checked : p.Checked K (routingCheck K choose) rows)
    (V : Fin n → Fin d → ℤ) (Q : Fin d → ℤ) (T : ℤ) :
    Exact K V rows Q T ((p.write K V rows).root.read choose Q T) := by
  induction checked with
  | leaf _ constant => exact Exact.leaf constant
  | branch split ok _ ih =>
    simp only [Plan.write, Tree.read, lookup_ofFn_eq]
    refine Exact.collect split _ fun c => ?_
    exact Exact.inspect ok c (ih c)

theorem Block.exact (b : Block K V rows) (Q : Fin d → ℤ) (T : ℤ) :
    Exact K V rows Q T (b.run Q T) := by
  obtain ⟨_, checked, written⟩ := b.written
  unfold Block.run
  rw [written]
  exact checked.read_exact V Q T

theorem run_count (idx : Index K V) (Q : Fin d → ℤ) (T : ℤ) :
    (run idx Q T).count = ∑ i, if T ≤ dot Q (K i) then 1 else 0 :=
  (idx.exact Q T).count

theorem run_sum (idx : Index K V) (Q : Fin d → ℤ) (T : ℤ) (j : Fin d) :
    (run idx Q T).sum j = ∑ i, if T ≤ dot Q (K i) then V i j else 0 :=
  (idx.exact Q T).sum j

end KVReads.Halfspace
