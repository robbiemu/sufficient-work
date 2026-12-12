module

public import KVReads.Halfspace.Tree.Writer
public import Mathlib.Data.Nat.Log
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
# Writer accounting

A block of size `m` has fewer than `2m` pages and exactly one child entry
per nonroot page. At each level all the aggregate reads together cost
at most `m` row-vector reads. The halving condition allows at most
`clog 2 m` branching levels, even for odd-sized blocks.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d k : ℕ} {H L : Type}
  {K V : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}
  {groups : Fin k → Finset (Fin n)}

namespace Split

theorem card_sum (split : Split rows groups) :
    ∑ c, (groups c).card = rows.card := by
  rw [← Finset.card_biUnion split.disjoint, split.cover]

theorem child_count (split : Split rows groups) : k ≤ rows.card := by
  calc
    _ = ∑ _ : Fin k, 1 := by simp
    _ ≤ ∑ c, (groups c).card :=
      Finset.sum_le_sum fun c _ => Finset.card_pos.mpr (split.occupied c)
    _ = _ := split.card_sum

theorem size (split : Split rows groups) : 2 ≤ rows.card :=
  split.branching.trans split.child_count

theorem child_bound (split : Split rows groups) {e : ℕ}
    (height : rows.card ≤ 2 ^ (e + 1)) (c : Fin k) : (groups c).card ≤ 2 ^ e := by
  rw [pow_succ] at height
  have := split.halved c
  omega

end Split

namespace Plan.Checked

variable {check : LocalCheck n H L} {p : Plan n H L}

theorem nonempty (checked : p.Checked K check rows) : rows.Nonempty := by
  cases checked with
  | leaf mem _ => exact ⟨_, mem⟩
  | branch split _ _ => exact Finset.card_pos.mp (lt_of_lt_of_le (by decide) split.size)

/-- Every nonroot page has a single parent entry. -/
theorem entries (checked : p.Checked K check rows) (V : Fin n → Fin d → ℤ) :
    (p.write K V rows).entries + 1 = (p.write K V rows).pages := by
  induction checked with
  | leaf => rfl
  | @branch _ _ _ _ _ _ _ _ _ ih =>
    simp only [Plan.write, lookup_ofFn_eq, ← ih, Finset.sum_add_distrib]
    simp
    omega

/-- The sum of child bounds leaves room for the parent because there are
at least two nonempty children at every branch. -/
theorem pages (checked : p.Checked K check rows) (V : Fin n → Fin d → ℤ) :
    (p.write K V rows).pages + 1 ≤ 2 * rows.card := by
  induction checked with
  | leaf mem _ =>
    have := Finset.card_pos.mpr ⟨_, mem⟩
    simp only [Plan.write]
    omega
  | @branch rows _ k _ groups child split _ _ ih =>
    have together : (∑ c, ((child c).write K V (groups c)).pages) + k ≤ 2 * rows.card := by
      calc
        _ = ∑ c, (((child c).write K V (groups c)).pages + 1) := by
          simp [Finset.sum_add_distrib]
        _ ≤ ∑ c, 2 * (groups c).card := Finset.sum_le_sum fun c _ => ih c
        _ = _ := by rw [← Finset.mul_sum, split.card_sum]
    simp only [Plan.write, lookup_ofFn_eq]
    have := split.branching
    omega

/-- A fresh read for the parent summaries at each level and one additional
representative read at each leaf. -/
theorem source_reads (checked : p.Checked K check rows) (V : Fin n → Fin d → ℤ)
    (e : ℕ) (height : rows.card ≤ 2 ^ e) :
    (p.write K V rows).sourceReads ≤ (e + 2) * rows.card := by
  induction checked generalizing e with
  | leaf mem _ =>
    have := Finset.card_pos.mpr ⟨_, mem⟩
    simp only [Plan.write, Nat.add_mul]
    omega
  | @branch rows _ k _ groups child split _ _ ih =>
    cases e with
    | zero =>
      have := split.size
      simp at height
      omega
    | succ e =>
      simp only [Plan.write, lookup_ofFn_eq]
      have below : ∑ c, ((child c).write K V (groups c)).sourceReads ≤
          (e + 2) * rows.card := by
        calc
          _ ≤ ∑ c, (e + 2) * (groups c).card :=
            Finset.sum_le_sum fun c _ => ih c e (split.child_bound height c)
          _ = _ := by rw [← Finset.mul_sum, split.card_sum]
      rw [split.card_sum, show e.succ + 2 = (e + 2) + 1 by omega, Nat.add_mul, Nat.one_mul]
      omega

end Plan.Checked

theorem Block.occupied (b : Block K V rows) : rows.Nonempty := by
  obtain ⟨_, checked, _⟩ := b.written
  exact checked.nonempty

/-- A bound for the actual inventory returned by the writer. -/
theorem Block.construction (b : Block K V rows) :
    b.inventory.entries + 1 = b.inventory.pages ∧
    b.inventory.pages + 1 ≤ 2 * rows.card ∧
    b.inventory.sourceReads ≤ (Nat.clog 2 rows.card + 2) * rows.card := by
  obtain ⟨_, checked, written⟩ := b.written
  rw [written]
  exact ⟨checked.entries V, checked.pages V,
    checked.source_reads V _ (Nat.le_pow_clog (by decide) _)⟩

end KVReads.Halfspace
