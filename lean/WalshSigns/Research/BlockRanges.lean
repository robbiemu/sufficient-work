module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Set.Prod
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Choose
import Mathlib.Tactic.Linarith

/-!
A direct sum for adaptive Boolean probes. The input type `X` encodes the promise
on one table, `I` its probe addresses and `U` its allowed decisions. The response
`f x u` is a vector of raw row sums. Only the outer row that adds the blocks is
needed. Computation between probes is unrestricted.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.BlockRanges

open Finset Function

variable {X I U : Type*} {B t q Q : ℕ} {L : ℝ}

def branch (read : I → X → Bool) (S : Set X) (i : I) (a : Bool) : Set X :=
  {x ∈ S | read i x = a}

/-- A deterministic tree of depth at most `n`. Only possible replies require
subtrees. A leaf must succeed on the whole surviving set. -/
inductive Solves (read : I → X → Bool) (goal : Set X → Prop) : ℕ → Set X → Prop where
  | leaf {n S} (done : goal S) : Solves read goal n S
  | ask {n S} (i : I) (sub : ∀ a, (branch read S i a).Nonempty →
      Solves read goal n (branch read S i a)) : Solves read goal (n + 1) S

variable {read : I → X → Bool} {S : Set X} {f : X → U → Fin t → ℝ}

private theorem Solves.mono {goal : Set X → Prop} {n m : ℕ}
    (h : Solves read goal n S) (hle : n ≤ m) : Solves read goal m S := by
  induction h generalizing m with
  | leaf done => exact .leaf done
  | ask i _ ih =>
    cases m with
    | zero => omega
    | succ m => exact .ask i fun a ha => ih a ha (Nat.succ_le_succ_iff.mp hle)

/-- One block must return a decision and its exact response. -/
def ExactProduct (f : X → U → Fin t → ℝ) (S : Set X) : Prop :=
  ∃ u z, ∀ x ∈ S, f x u = z

/-- A probe on the product reads a single block. -/
def blockRead (read : I → X → Bool) (p : Fin B × I) (x : Fin B → X) : Bool :=
  read p.2 (x p.1)

/-- The selector only returns decisions. The sum of their responses must
meet the peak bound on every compatible input. -/
def Peak (f : X → U → Fin t → ℝ) (L : ℝ) (P : Set (Fin B → X)) : Prop :=
  ∃ u : Fin B → U, ∀ x ∈ P, ∀ y, |∑ b, f (x b) (u b) y| ≤ L

variable {C : Fin B → Set X}

/-- Even after an adaptive choice of address, a reply restricts just one factor. -/
theorem branch_pi (read : I → X → Bool) (C : Fin B → Set X) (b : Fin B) (i : I)
    (a : Bool) :
    branch (blockRead read) (Set.univ.pi C) (b, i) a =
      Set.univ.pi (update C b (branch read (C b) i a)) := by
  ext x
  simp only [branch, Set.mem_ofPred_eq, Set.mem_univ_pi, blockRead]
  constructor
  · rintro ⟨hx, ha⟩ j
    by_cases hj : j = b
    · subst j
      rw [update_self]
      exact ⟨hx b, ha⟩
    rw [update_of_ne hj]
    exact hx j
  · intro hx
    have hb := hx b
    rw [update_self] at hb
    refine ⟨fun j => ?_, hb.2⟩
    by_cases hj : j = b
    · subst j
      exact hb.1
    simpa only [update_of_ne hj] using hx j

/-- A lower bound on remaining one-block depth, capped at the initial charge `q`. -/
private structure Reserve (read : I → X → Bool) (f : X → U → Fin t → ℝ)
    (q : ℕ) (S : Set X) (r : ℕ) : Prop where
  live : S.Nonempty
  cap : r ≤ q
  need : ∀ n, Solves read (ExactProduct f) n S → r ≤ n

/-- Some possible reply loses at most one unit of remaining depth. -/
private theorem Reserve.answer {r : ℕ} (h : Reserve read f q S r) (i : I) :
    ∃ a, Reserve read f q (branch read S i a) (r - 1) := by
  have hcap := (Nat.sub_le r 1).trans h.cap
  by_cases hr : r ≤ 1
  · obtain ⟨x, hx⟩ := h.live
    exact ⟨read i x, ⟨x, hx, rfl⟩, hcap, fun _ _ => by omega⟩
  obtain ⟨k, rfl⟩ : ∃ k, r = k + 2 := ⟨r - 2, by omega⟩
  have impossible : ¬ ∀ a, (branch read S i a).Nonempty →
      Solves read (ExactProduct f) k (branch read S i a) :=
    fun sub => Nat.not_succ_le_self _ (h.need _ (.ask i sub))
  obtain ⟨a, ha⟩ := not_forall.mp impossible
  obtain ⟨live, hno⟩ := not_imp.mp ha
  refine ⟨a, live, hcap, fun n hn => ?_⟩
  exact le_of_not_gt fun hlt => hno (hn.mono (by omega))

/-- A varying coordinate of a fixed decision has raw spacing at least two. -/
def Separated (f : X → U → Fin t → ℝ) : Prop :=
  ∀ x z u y, f x u y ≠ f z u y → 2 ≤ |f x u y - f z u y|

/-- Choose the upper and lower witnesses independently in a fixed row.
Outside the marked blocks use identical inputs in both completions. -/
private theorem row_bound (hne : ∀ b, (C b).Nonempty) (u : Fin B → U)
    (hpeak : ∀ x ∈ Set.univ.pi C, ∀ y, |∑ b, f (x b) (u b) y| ≤ L)
    (y : Fin t) (D : Finset (Fin B))
    (hD : ∀ b ∈ D, ∃ x ∈ C b, ∃ z ∈ C b, 2 ≤ f x (u b) y - f z (u b) y) :
    (D.card : ℝ) ≤ L := by
  have pair (b : Fin B) : ∃ x z, x ∈ C b ∧ z ∈ C b ∧
      (if b ∈ D then 2 else 0) ≤ f x (u b) y - f z (u b) y := by
    by_cases hb : b ∈ D
    · obtain ⟨x, hx, z, hz, h⟩ := hD b hb
      exact ⟨x, z, hx, hz, by rwa [ite_eq_left hb]⟩
    obtain ⟨x, hx⟩ := hne b
    exact ⟨x, x, hx, hx, by simp [hb]⟩
  choose x z hx hz hgap using pair
  have h := sum_le_sum (s := univ) fun b _ => hgap b
  rw [← sum_filter, filter_mem_eq_inter, univ_inter, sum_const, nsmul_eq_mul,
    sum_sub_distrib] at h
  have hupper := (abs_le.mp (hpeak x (Set.mem_univ_pi.mpr hx) y)).2
  have hlower := (abs_le.mp (hpeak z (Set.mem_univ_pi.mpr hz) y)).1
  linarith only [h, hupper, hlower]

/-- On a successful product leaf, at most `t * L` blocks can still lack a
common exact output. The inputs need not be finite or admit extrema. -/
theorem leaf_bound (hsep : Separated f) (hne : ∀ b, (C b).Nonempty)
    (hpeak : Peak f L (Set.univ.pi C)) (D : Finset (Fin B))
    (hD : ∀ b ∈ D, ¬ ExactProduct f (C b)) :
    (D.card : ℝ) ≤ t * L := by
  classical
  obtain ⟨u, hu⟩ := hpeak
  let rows (y : Fin t) : Finset (Fin B) :=
    {b | ∃ x ∈ C b, ∃ z ∈ C b, 2 ≤ f x (u b) y - f z (u b) y}
  have hsub : D ⊆ univ.biUnion rows := by
    intro b hb
    obtain ⟨x, hx⟩ := hne b
    by_contra h
    apply hD b hb
    refine ⟨u b, f x (u b), fun z hz => funext fun y => ?_⟩
    by_contra hne'
    apply h
    refine mem_biUnion.mpr ⟨y, mem_univ _, mem_filter.mpr ⟨mem_univ _, ?_⟩⟩
    rcases le_abs.mp (hsep z x (u b) y hne') with hgap | hgap
    · exact ⟨z, hz, x, hx, hgap⟩
    rw [neg_sub] at hgap
    exact ⟨x, hx, z, hz, hgap⟩
  calc
    _ ≤ ((∑ y, (rows y).card : ℕ) : ℝ) :=
      Nat.cast_le.mpr ((card_le_card hsub).trans card_biUnion_le)
    _ ≤ ∑ _ : Fin t, L := by
      rw [Nat.cast_sum]
      exact sum_le_sum fun y _ => row_bound hne u hu y (rows y) fun _ hb => (mem_filter.mp hb).2
    _ = _ := by simp [nsmul_eq_mul]

/-- Follow the adversarial replies. The tree pays for all but the residual
depth of the blocks that may remain unsolved at its leaf. -/
private theorem charge (hsep : Separated f) (r : Fin B → ℕ)
    (hr : ∀ b, Reserve read f q (C b) (r b))
    (tree : Solves (blockRead read) (Peak f L) Q (Set.univ.pi C)) :
    ((∑ b, r b : ℕ) : ℝ) ≤ Q + t * L * q := by
  induction Q using Nat.strong_induction_on generalizing C r with
  | ind Q ih =>
    cases tree with
    | leaf done =>
      let D : Finset (Fin B) := {b | r b ≠ 0}
      have hcount : (D.card : ℝ) ≤ t * L := by
        refine leaf_bound hsep (fun b => (hr b).live) done D ?_
        intro b hb hex
        exact (mem_filter.mp hb).2 (Nat.eq_zero_of_le_zero ((hr b).need 0 (.leaf hex)))
      have hsum : (∑ b, r b) ≤ D.card * q := by
        rw [← sum_filter_ne_zero univ (f := r)]
        exact sum_le_card_nsmul D r q fun b _ => (hr b).cap
      refine (Nat.cast_le.mpr hsum).trans ?_
      rw [Nat.cast_mul]
      exact (mul_le_mul_of_nonneg_right hcount (Nat.cast_nonneg _)).trans
        (le_add_of_nonneg_left (Nat.cast_nonneg _))
    | ask p sub =>
      obtain ⟨b, i⟩ := p
      obtain ⟨a, ha⟩ := (hr b).answer i
      let C' := update C b (branch read (C b) i a)
      let r' := update r b (r b - 1)
      have hr' (j : Fin B) : Reserve read f q (C' j) (r' j) := by
        by_cases hj : j = b
        · simpa only [hj, C', r', update_self] using ha
        simpa only [C', r', update_of_ne hj] using hr j
      have child := sub a
      rw [branch_pi] at child
      have h := ih _ (Nat.lt_succ_self _) r' hr'
        (child (Set.univ_pi_nonempty_iff.mpr fun j => (hr' j).live))
      have hstep : (∑ j, r j) ≤ (∑ j, r' j) + 1 := by
        unfold r'
        rw [sum_eq_add_sum_sdiff_singleton_of_mem (mem_univ b) r,
          sum_update_of_mem (mem_univ b)]
        omega
      refine (Nat.cast_le.mpr hstep).trans ?_
      rw [Nat.cast_add, Nat.cast_one, Nat.cast_succ]
      linarith only [h]

/-- If the exact one-table task needs `q` probes, selecting decisions with
raw peak at most `L` on `B` independent tables needs at least `(B - t L) q`
probes. The subtraction is over the reals. -/
theorem direct_sum (hsep : Separated f) (hne : S.Nonempty)
    (hq : ∀ n, Solves read (ExactProduct f) n S → q ≤ n)
    (tree : Solves (blockRead read) (Peak f L) Q (Set.univ.pi fun _ : Fin B => S)) :
    ((B : ℝ) - t * L) * q ≤ (Q : ℝ) := by
  have h := charge hsep (fun _ => q) (fun _ => ⟨hne, le_rfl, hq⟩) tree
  rw [sum_const, card_univ, Fintype.card_fin, smul_eq_mul, Nat.cast_mul] at h
  rw [sub_mul]
  exact sub_le_iff_le_add.mpr h

end WalshSigns.BlockRanges

#print axioms WalshSigns.BlockRanges.branch_pi
#print axioms WalshSigns.BlockRanges.leaf_bound
#print axioms WalshSigns.BlockRanges.direct_sum
