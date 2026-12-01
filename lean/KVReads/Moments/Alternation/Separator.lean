module

public import Mathlib.Algebra.Group.Nat.Even
public import Mathlib.Algebra.Polynomial.Degree.Lemmas
public import Mathlib.Algebra.Polynomial.Eval.Defs
public import Mathlib.Order.Fin.Tuple
public import Mathlib.Topology.Instances.Real.Lemmas
public import Mathlib.Topology.Order.Compact

/-! Separating two compact subsets of the real line when their signs alternate at most
`r` times. Each gap between successive sign blocks contributes one linear factor. -/

@[expose] public section

namespace KVReads.Moments

open Set Polynomial

/-- The increasing points start in `P` and alternate between `P` and `N`. -/
def AlternatingFrom {n : ℕ} (P N : Set ℝ) (s : Fin n → ℝ) : Prop :=
  StrictMono s ∧ ∀ i, s i ∈ (if Even i.val then P else N)

private theorem AlternatingFrom.first_mem {n : ℕ} {P N : Set ℝ} {s : Fin (n + 1) → ℝ}
    (hs : AlternatingFrom P N s) : s 0 ∈ P := by
  simpa using hs.2 0

private theorem AlternatingFrom.mono {n : ℕ} {P N P' N' : Set ℝ} {s : Fin n → ℝ}
    (hs : AlternatingFrom P N s) (hp : P ⊆ P') (hn : N ⊆ N') : AlternatingFrom P' N' s := by
  refine ⟨hs.1, fun i ↦ ?_⟩
  have hi := hs.2 i
  by_cases he : Even i.val
  · simp [he] at hi ⊢
    exact hp hi
  · simp [he] at hi ⊢
    exact hn hi

private theorem AlternatingFrom.cons {n : ℕ} {P N : Set ℝ} {s : Fin (n + 1) → ℝ}
    (hs : AlternatingFrom N P s) {a : ℝ} (ha : a ∈ P) (hlt : a < s 0) :
    AlternatingFrom P N (Fin.cons a s) := by
  refine ⟨Fin.strictMono_cons.mpr ⟨fun j ↦ hlt.trans_le (hs.1.monotone (Fin.zero_le j)), hs.1⟩, ?_⟩
  intro i
  cases i using Fin.cases with
  | zero => simpa using ha
  | succ i =>
    simpa only [Fin.cons_succ, Fin.val_succ, Nat.even_add_one, ite_not] using hs.2 i

private theorem two_point_chain {P N : Set ℝ} {a b : ℝ} (ha : a ∈ P) (hb : b ∈ N)
    (hlt : a < b) : ∃ s : Fin 2 → ℝ, AlternatingFrom P N s := by
  let t : Fin 1 → ℝ := fun _ ↦ b
  have ht : AlternatingFrom N P t := by
    refine ⟨Subsingleton.strictMono t, fun i ↦ ?_⟩
    simpa [Subsingleton.elim i 0, t] using hb
  exact ⟨Fin.cons a t, ht.cons ha hlt⟩

/-- Compactness gives a gap between the first negative point `b` and the entire preceding
positive block. -/
private theorem first_gap {P : Set ℝ} (hP : IsCompact P) {a b : ℝ}
    (ha : a ∈ P) (hab : a < b) (hb : b ∉ P) :
    ∃ t, a < t ∧ t < b ∧ ∀ x ∈ P, x ≤ b → x < t := by
  have hleft : (P ∩ Iic b).Nonempty := ⟨a, ha, hab.le⟩
  obtain ⟨u, hu⟩ := (hP.inter_right isClosed_Iic).exists_isGreatest hleft
  have hub : u < b := lt_of_le_of_ne hu.1.2 (fun e ↦ hb (e ▸ hu.1.1))
  obtain ⟨t, hut, htb⟩ := exists_between hub
  exact ⟨t, (hu.2 ⟨ha, hab.le⟩).trans_lt hut, htb,
    fun _ hx hxb ↦ (hu.2 ⟨hx, hxb⟩).trans_lt hut⟩

/-- Positivity to the left of the starting point lets us extend a separator over the
preceding sign block in the induction. -/
private structure SeparatesFrom (r : ℕ) (P N : Set ℝ) (a : ℝ) (q : Polynomial ℝ) : Prop where
  degree : q.natDegree ≤ r
  positive : ∀ x ∈ P, 0 < q.eval x
  negative : ∀ x ∈ N, q.eval x < 0
  left : ∀ x ≤ a, 0 < q.eval x

private theorem extend_separator {r : ℕ} {P N : Set ℝ} {a b t : ℝ} {q : Polynomial ℝ}
    (hq : SeparatesFrom r N (P ∩ Ici b) b q) (hat : a < t) (htb : t < b)
    (hblock : ∀ x ∈ P, x ≤ b → x < t) (hN : ∀ x ∈ N, b ≤ x) :
    SeparatesFrom (r + 1) P N a (q * (C t - X)) where
  degree := calc
    _ ≤ q.natDegree + (C t - X).natDegree := natDegree_mul_le
    _ = q.natDegree + 1 := by rw [natDegree_sub, natDegree_X_sub_C]
    _ ≤ r + 1 := Nat.add_le_add_right hq.degree 1
  positive x hx := by
    simp only [eval_mul, eval_sub, eval_C, eval_X]
    by_cases hxb : x ≤ b
    · exact mul_pos (hq.left x hxb) (sub_pos.mpr (hblock x hx hxb))
    · have hbx := le_of_not_ge hxb
      exact mul_pos_of_neg_of_neg (hq.negative x ⟨hx, hbx⟩) (sub_neg.mpr (htb.trans_le hbx))
  negative x hx := by
    simp only [eval_mul, eval_sub, eval_C, eval_X]
    exact mul_neg_of_pos_of_neg (hq.positive x hx) (sub_neg.mpr (htb.trans_le (hN x hx)))
  left x hx := by
    simp only [eval_mul, eval_sub, eval_C, eval_X]
    exact mul_pos (hq.left x (hx.trans (hat.trans htb).le)) (sub_pos.mpr (hx.trans_lt hat))

/-- Starting with a positive point that precedes every negative point, peel off the first
block. A chain in the remaining tail could be extended by this starting point. -/
private theorem oriented_separator (r : ℕ) {P N : Set ℝ} (hP : IsCompact P) (hN : IsCompact N)
    (hd : Disjoint P N) {a : ℝ} (ha : a ∈ P) (hfirst : ∀ x ∈ N, a < x)
    (hchain : ¬ ∃ s : Fin (r + 2) → ℝ, AlternatingFrom P N s) :
    ∃ q, SeparatesFrom r P N a q := by
  induction r generalizing P N a with
  | zero =>
    refine ⟨1, ⟨by simp, by simp, ?_, by simp⟩⟩
    intro x hx
    exact (hchain (two_point_chain ha hx (hfirst x hx))).elim
  | succ r ih =>
    by_cases hn : N.Nonempty
    · obtain ⟨b, hb⟩ := hN.exists_isLeast hn
      have hab := hfirst b hb.1
      have hbP : b ∉ P := fun hb' ↦ disjoint_left.mp hd hb' hb.1
      obtain ⟨t, hat, htb, hblock⟩ := first_gap hP ha hab hbP
      let T := P ∩ Ici b
      have hafter (x : ℝ) (hx : x ∈ T) : b < x :=
        lt_of_le_of_ne hx.2 (fun e ↦ hbP (e.symm ▸ hx.1))
      have htail : ¬ ∃ s : Fin (r + 2) → ℝ, AlternatingFrom N T s := by
        rintro ⟨s, hs⟩
        have hs' : AlternatingFrom N P s := hs.mono Subset.rfl inter_subset_left
        exact hchain ⟨Fin.cons a s, hs'.cons ha (hfirst _ hs'.first_mem)⟩
      obtain ⟨q, hq⟩ := ih hN (hP.inter_right isClosed_Ici)
        (hd.symm.mono_right inter_subset_left) hb.1 hafter htail
      exact ⟨_, extend_separator hq hat htb hblock (fun _ hx ↦ hb.2 hx)⟩
    · exact ⟨1, ⟨by simp, by simp, fun x hx ↦ (hn ⟨x, hx⟩).elim, by simp⟩⟩

/-- If two disjoint compact real sets admit no alternating chain of length `r+2` in either
orientation, a polynomial of degree at most `r` has the prescribed strict signs on them. -/
theorem exists_separator_of_no_alternation {r : ℕ} {P N : Set ℝ} (hP : IsCompact P)
    (hN : IsCompact N) (hd : Disjoint P N)
    (hn : ¬ ∃ s : Fin (r + 2) → ℝ, AlternatingFrom P N s ∨ AlternatingFrom N P s) :
    ∃ p : Polynomial ℝ, p.natDegree ≤ r ∧ (∀ x ∈ P, 0 < p.eval x) ∧
      (∀ x ∈ N, p.eval x < 0) := by
  by_cases hne : P.Nonempty
  · obtain ⟨a, ha⟩ := (hP.union hN).exists_isLeast (hne.mono subset_union_left)
    rcases ha.1 with hpos | hneg
    · have hfirst (x : ℝ) (hx : x ∈ N) : a < x :=
        lt_of_le_of_ne (ha.2 (Or.inr hx)) (fun e ↦ disjoint_left.mp hd (e ▸ hpos) hx)
      obtain ⟨q, hq⟩ := oriented_separator r hP hN hd hpos hfirst
        (fun ⟨s, hs⟩ ↦ hn ⟨s, Or.inl hs⟩)
      exact ⟨q, hq.degree, hq.positive, hq.negative⟩
    · have hfirst (x : ℝ) (hx : x ∈ P) : a < x :=
        lt_of_le_of_ne (ha.2 (Or.inl hx)) (fun e ↦ disjoint_left.mp hd hx (e ▸ hneg))
      obtain ⟨q, hq⟩ := oriented_separator r hN hP hd.symm hneg hfirst
        (fun ⟨s, hs⟩ ↦ hn ⟨s, Or.inr hs⟩)
      exact ⟨-q, (natDegree_neg q).le.trans hq.degree,
        fun x hx ↦ by simpa using hq.negative x hx, fun x hx ↦ by simpa using hq.positive x hx⟩
  · exact ⟨-1, by simp, fun x hx ↦ (hne ⟨x, hx⟩).elim, by simp⟩

end KVReads.Moments
