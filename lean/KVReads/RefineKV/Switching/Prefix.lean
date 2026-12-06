module

public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.Finset.Union
import Mathlib.Tactic

/-! Reachable sets for a reader that can switch among initial rankings.
The position of a page in a ranking is indexed from zero. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

variable {Page ListId : Type*} [Fintype Page] {n : ℕ}

def openingPrefix (order : Page ≃ Fin n) (k : ℕ) : Finset Page :=
  Finset.univ.filter fun p => (order p).val < k

@[simp] theorem mem_prefix (order : Page ≃ Fin n) (k : ℕ) (p : Page) :
    p ∈ openingPrefix order k ↔ (order p).val < k := by
  simp [openingPrefix]

@[simp] theorem prefix_zero (order : Page ≃ Fin n) : openingPrefix order 0 = ∅ := by
  ext p
  simp

theorem prefix_mono (order : Page ≃ Fin n) : Monotone (openingPrefix order) := by
  intro i j hij p hp
  rw [mem_prefix] at hp ⊢
  exact hp.trans_le hij

theorem card_prefix (order : Page ≃ Fin n) (k : ℕ) :
    (openingPrefix order k).card = min k n := by
  rw [min_comm, ← Fin.card_filter_val_lt]
  exact Finset.card_equiv order (by simp)

variable [DecidableEq Page]

theorem prefix_succ (order : Page ≃ Fin n) {k : ℕ} (hk : k < n) :
    openingPrefix order (k + 1) = insert (order.symm ⟨k, hk⟩) (openingPrefix order k) := by
  ext p
  simp only [mem_prefix, Finset.mem_insert, Equiv.eq_symm_apply, Fin.ext_iff]
  omega

def LegalOpening (orders : ListId → Page ≃ Fin n) (S : Finset Page) (p : Page) : Prop :=
  p ∉ S ∧ ∃ i, openingPrefix (orders i) (orders i p).val ⊆ S

inductive Reachable (orders : ListId → Page ≃ Fin n) : Finset Page → Prop
  | empty : Reachable orders ∅
  | openPage {S p} : Reachable orders S → LegalOpening orders S p →
      Reachable orders (insert p S)

theorem Reachable.appendPrefix {orders : ListId → Page ≃ Fin n} {S : Finset Page}
    (hS : Reachable orders S) (i : ListId) (k : ℕ) :
    Reachable orders (S ∪ openingPrefix (orders i) k) := by
  induction k with
  | zero => simpa using hS
  | succ k ih =>
      by_cases hk : k < n
      · rw [prefix_succ _ hk, Finset.union_insert]
        by_cases hp : (orders i).symm ⟨k, hk⟩ ∈ S ∪ openingPrefix (orders i) k
        · rwa [Finset.insert_eq_of_mem hp]
        · apply Reachable.openPage ih
          exact ⟨hp, i, by simp⟩
      · have he : openingPrefix (orders i) (k + 1) = openingPrefix (orders i) k := by
          ext p
          simp only [mem_prefix]
          have hp := (orders i p).isLt
          omega
        rwa [he]

variable [Fintype ListId]

/-- The final set consists of some prefix from each supplied initial list. -/
def IsPrefixUnion (orders : ListId → Page ≃ Fin n) (S : Finset Page) : Prop :=
  ∃ k : ListId → ℕ, S = Finset.univ.biUnion fun i => openingPrefix (orders i) (k i)

theorem Reachable.isPrefixUnion {orders : ListId → Page ≃ Fin n} {S : Finset Page}
    (hS : Reachable orders S) : IsPrefixUnion orders S := by
  classical
  induction hS with
  | empty =>
      exact ⟨fun _ => 0, by ext p; simp⟩
  | @openPage U p _ hleg ih =>
      obtain ⟨i, hbefore⟩ := hleg.2
      obtain ⟨k, hk⟩ := ih
      let k' (j : ListId) := if j = i then max (k i) ((orders i p).val + 1) else k j
      refine ⟨k', ?_⟩
      ext x
      simp only [Finset.mem_insert, Finset.mem_biUnion, Finset.mem_univ, true_and, mem_prefix]
      constructor
      · rintro (rfl | hx)
        · exact ⟨i, by simp [k']⟩
        · have hx' : ∃ j, (orders j x).val < k j := by simpa [hk] using hx
          obtain ⟨j, hj⟩ := hx'
          refine ⟨j, ?_⟩
          by_cases he : j = i
          · subst j
            simp [k']
            omega
          · simpa [k', he] using hj
      · rintro ⟨j, hj⟩
        by_cases he : j = i
        · subst j
          have hj' : (orders i x).val < max (k i) ((orders i p).val + 1) := by
            simpa [k'] using hj
          rcases lt_max_iff.mp hj' with hprev | hpos
          · apply Or.inr
            rw [hk, Finset.mem_biUnion]
            exact ⟨i, Finset.mem_univ _, (mem_prefix ..).mpr hprev⟩
          · by_cases hsame : orders i x = orders i p
            · exact Or.inl ((orders i).injective hsame)
            · apply Or.inr
              apply hbefore
              rw [mem_prefix]
              have hne : (orders i x).val ≠ (orders i p).val :=
                fun e => hsame (Fin.ext e)
              omega
        · have hprev : (orders j x).val < k j := by simpa [k', he] using hj
          apply Or.inr
          rw [hk, Finset.mem_biUnion]
          exact ⟨j, Finset.mem_univ _, (mem_prefix ..).mpr hprev⟩

theorem IsPrefixUnion.reachable {orders : ListId → Page ≃ Fin n} {S : Finset Page}
    (hS : IsPrefixUnion orders S) : Reachable orders S := by
  classical
  obtain ⟨k, rfl⟩ := hS
  generalize (Finset.univ : Finset ListId) = I
  induction I using Finset.induction_on with
  | empty => simpa using (Reachable.empty : Reachable orders ∅)
  | @insert i I _ ih =>
      rw [Finset.biUnion_insert, Finset.union_comm]
      exact ih.appendPrefix i (k i)

theorem reachable_iff_prefixUnion {orders : ListId → Page ≃ Fin n} {S : Finset Page} :
    Reachable orders S ↔ IsPrefixUnion orders S :=
  ⟨Reachable.isPrefixUnion, IsPrefixUnion.reachable⟩

/-- Some supplied list places every predecessor of an opened page in the final set. -/
theorem Reachable.predecessors {orders : ListId → Page ≃ Fin n} {S : Finset Page}
    (hS : Reachable orders S) {p : Page} (hp : p ∈ S) :
    ∃ i, openingPrefix (orders i) (orders i p).val ⊆ S := by
  obtain ⟨k, hk⟩ := hS.isPrefixUnion
  rw [hk] at hp ⊢
  obtain ⟨i, _, hi⟩ := Finset.mem_biUnion.mp hp
  refine ⟨i, fun q hq => Finset.mem_biUnion.mpr ⟨i, Finset.mem_univ i, ?_⟩⟩
  exact prefix_mono _ (Nat.le_of_lt ((mem_prefix ..).mp hi)) hq

end KVReads.RefineKV.Switching
