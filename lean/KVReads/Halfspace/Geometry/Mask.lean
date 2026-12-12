module

public import KVReads.Halfspace.Geometry.Dual
public import KVReads.Halfspace.Geometry.Pack
public import Mathlib.Data.List.FinRange

/-!
# Removing constant coordinates before taking a sample

The writer computes the maximum in each column and tests whether any key
differs. Retained positions occur in their original order. A dense array
records the common entries and zeros at retained positions. A recursive
child must receive the original full query and threshold before applying
its own mask.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

structure Mask (d : ℕ) where
  active : List (Fin d)
  common : Key d

namespace Mask

variable {d t : ℕ} {R : Type}

def width (m : Mask d) := m.active.length

def project (m : Mask d) (k : Key d) : Key m.width :=
  fun j => k (m.active.get j)

def adjust (m : Mask d) (Q : Key d) (T : ℤ) : ℤ :=
  T - dot Q m.common

def build (K : R → Key d) (rows : Finset R) (hn : rows.Nonempty) : Mask d :=
  let values := Vector.ofFn fun j => rows.sup' hn fun i => K i j
  let top := fromVector values
  let active := (List.finRange d).filter fun j =>
    let a := top j
    decide (∃ i ∈ rows, K i j ≠ a)
  let common := Vector.ofFn fun j => if j ∈ active then 0 else top j
  ⟨active, fromVector common⟩

structure Valid (m : Mask d) (K : R → Key d) (rows : Finset R) : Prop where
  nodup : m.active.Nodup
  kept : ∀ j ∈ m.active, m.common j = 0
  omitted : ∀ i ∈ rows, ∀ j ∉ m.active, K i j = m.common j

theorem build_valid (K : R → Key d) (rows : Finset R) (hn : rows.Nonempty) :
    (build K rows hn).Valid K rows := by
  simp only [build, fromVector_ofFn]
  refine ⟨List.Nodup.filter _ (List.nodup_finRange _), ?_, ?_⟩
  · intro j hj
    exact ite_eq_left hj
  · intro i hi j hj
    simp only [List.mem_filter, List.mem_finRange, true_and, decide_eq_true_eq,
      not_exists, not_and, ne_eq, not_not] at hj
    simp only [List.mem_filter, List.mem_finRange, true_and, decide_eq_true_eq]
    rw [ite_eq_right (by rintro ⟨r, hr, he⟩; exact he (hj r hr))]
    exact hj i hi

/-- The constructed mask keeps every varying column and only those columns. -/
theorem mem_active_iff (K : R → Key d) (rows : Finset R) (hn : rows.Nonempty) (j : Fin d) :
    j ∈ (build K rows hn).active ↔ ∃ i ∈ rows, ∃ l ∈ rows, K i j ≠ K l j := by
  constructor
  · intro hj
    simp only [build, fromVector_ofFn, List.mem_filter, List.mem_finRange, true_and, decide_eq_true_eq] at hj
    obtain ⟨i, hi, he⟩ := hj
    obtain ⟨l, hl, hm⟩ := exists_mem_eq_sup' hn (fun r => K r j)
    exact ⟨i, hi, l, hl, hm ▸ he⟩
  · rintro ⟨i, hi, l, hl, hnkl⟩
    by_contra h
    have ok := build_valid K rows hn
    exact hnkl ((ok.omitted i hi j h).trans (ok.omitted l hl j h).symm)

theorem project_le (m : Mask d) (k : Key d) (hk : ∀ j, (k j).natAbs ≤ 2^t) :
    ∀ j, (m.project k j).natAbs ≤ 2^t := fun j => hk (m.active.get j)

namespace Valid

variable {m : Mask d} {K : R → Key d} {rows : Finset R} (ok : m.Valid K rows)

include ok

theorem width_le : m.width ≤ d := by
  simpa [width] using ok.nodup.length_le_card

theorem dot_eq (Q : Key d) (i : R) (hi : i ∈ rows) :
    dot Q (K i) = dot (m.project Q) (m.project (K i)) + dot Q m.common := by
  let A : Finset (Fin d) := univ.image m.active.get
  have memA (j : Fin d) : j ∈ A ↔ j ∈ m.active := by
    simp [A, List.mem_iff_get]
  have hsum : ∑ j ∈ A, Q j * K i j = dot (m.project Q) (m.project (K i)) := by
    unfold A
    rw [sum_image (fun _ _ _ _ h => ok.nodup.get_inj_iff.mp h)]
    rfl
  rw [← hsum]
  unfold dot
  rw [← sum_add_sum_compl A (fun j => Q j * K i j),
    ← sum_add_sum_compl A (fun j => Q j * m.common j)]
  have hzero : ∑ j ∈ A, Q j * m.common j = 0 := by
    apply sum_eq_zero
    intro j hj
    rw [ok.kept j ((memA j).mp hj), mul_zero]
  rw [hzero, zero_add]
  congr 1
  apply sum_congr rfl
  intro j hj
  rw [ok.omitted i hi j (mt (memA j).mpr (mem_compl.mp hj))]

theorem iff (Q : Key d) (T : ℤ) (i : R) (hi : i ∈ rows) :
    m.adjust Q T ≤ dot (m.project Q) (m.project (K i)) ↔ T ≤ dot Q (K i) := by
  rw [adjust, sub_le_iff_le_add, ok.dot_eq Q i hi]

theorem common_le (hn : rows.Nonempty) (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^t) :
    ∀ j, (m.common j).natAbs ≤ 2^t := by
  obtain ⟨i, hi⟩ := hn
  intro j
  by_cases h : j ∈ m.active
  · simp [ok.kept j h]
  · rw [← ok.omitted i hi j h]
    exact hk i hi j

theorem adjust_le (Q : Key d) (T : ℤ) (hd : d ≤ 128) (hn : rows.Nonempty)
    (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^t)
    (hq : ∀ j, (Q j).natAbs ≤ 2^t) (ht : T.natAbs ≤ 2^t) :
    (m.adjust Q T).natAbs ≤ 2^(2*t+8) := by
  have hc := ok.common_le hn hk
  have hdot : (dot Q m.common).natAbs ≤ d * 2^(2*t) := by
    calc
      _ ≤ ∑ j, (Q j * m.common j).natAbs := Int.natAbs_sum_le _ _
      _ ≤ ∑ _ : Fin d, 2^(2*t) := by
        refine sum_le_sum fun j _ => ?_
        rw [Int.natAbs_mul, two_mul, pow_add]
        exact Nat.mul_le_mul (hq j) (hc j)
      _ = _ := by simp
  have hT := ht.trans (Nat.pow_le_pow_right (by decide) (by omega : t ≤ 2*t))
  apply (Int.natAbs_sub_le _ _).trans
  have hD := hdot.trans (Nat.mul_le_mul_right _ hd)
  rw [pow_add]
  omega

end Valid

end Mask

end KVReads.Halfspace.Geometry
