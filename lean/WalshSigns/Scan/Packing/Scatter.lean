module

public import WalshSigns.Scan.Packing.Moduli
public import Mathlib.Algebra.BigOperators.Fin

/-!
# One scan of disjoint blocks

Each column updates exactly one accumulator, using an ordinary row index from
the destination table. The scan never processes a Cartesian product of
blocks and columns. Powers are formed only once all columns have been read.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {d n U : ℕ} {s : Blocks (Fin d) (Fin n)} {v : Fin d → ℤ}

/-- Four operations per initialized slot. Each column allows the loop and
index generation, three table reads, signed product, read, sum and write. -/
def scatter (s : Blocks (Fin d) (Fin n)) (v : Fin d → ℤ) :
    List (Fin d) → Run (Vector ℤ n)
  | [] => ⟨Vector.ofFn (fun _ => 0), 4 + 4*n, 0⟩
  | j :: js =>
    let prev := scatter s v js
    let h := s.dest j
    let x := s.sign j * v j
    let y := x + read prev.out h
    ⟨prev.out.set h.val y h.isLt, prev.work + 18, max prev.peak (max x.natAbs y.natAbs)⟩

private theorem read_set (a : Vector ℤ n) (i j : Fin n) (x : ℤ) :
    read (a.set i.val x i.isLt) j = if i = j then x else read a j := by
  simp only [read, Vector.getElem_set, Fin.ext_iff]

theorem scatter_eq (s : Blocks (Fin d) (Fin n)) (v : Fin d → ℤ)
    (js : List (Fin d)) (h : Fin n) :
    read (scatter s v js).out h = (js.map (s.term v h)).sum := by
  induction js with
  | nil => simp [scatter]
  | cons j js ih =>
    simp only [scatter, read_set, List.map_cons, List.sum_cons, Blocks.term]
    by_cases e : s.dest j = h
    · rw [ite_eq_left e, e, ite_eq_left rfl, ih]
    · rw [ite_eq_right e, ite_eq_right e, zero_add, ih]

theorem scatter_full (s : Blocks (Fin d) (Fin n)) (v : Fin d → ℤ) :
    read (scatter s v (List.finRange d)).out = s.sum v := by
  funext h
  rw [scatter_eq, ← List.ofFn_eq_map, Fin.sum_ofFn]
  rfl

theorem scatter_peak (s : Blocks (Fin d) (Fin n)) (v : Fin d → ℤ)
    (js : List (Fin d)) (h : Fin n) :
    (read (scatter s v js).out h).natAbs ≤ (scatter s v js).peak := by
  induction js with
  | nil => simp [scatter]
  | cons j js ih =>
    simp only [scatter, read_set]
    split
    · exact (le_max_right ..).trans (le_max_right ..)
    · exact ih.trans (le_max_left ..)

theorem scatter_within (hs : s.Valid) (hv : ∀ j, (v j).natAbs ≤ U) (js : List (Fin d)) :
    (scatter s v js).Within (4+4*n+18*js.length) (js.length * U) := by
  induction js with
  | nil => constructor <;> simp [scatter]
  | cons j js ih =>
    have hx : (s.sign j * v j).natAbs ≤ U := by
      rw [Int.natAbs_mul]
      exact (Nat.mul_le_mul (hs j) (hv j)).trans_eq (one_mul _)
    have hy := (Int.natAbs_add_le _ _).trans
      (Nat.add_le_add hx ((scatter_peak s v js (s.dest j)).trans ih.peak))
    rw [scatter, List.length_cons, Nat.succ_mul js.length U]
    refine ⟨?_, max_le (ih.peak.trans (Nat.le_add_right ..))
      (max_le (hx.trans (Nat.le_add_left ..)) (hy.trans_eq (Nat.add_comm ..)))⟩
    have := ih.work
    dsimp only
    omega

/-- Absolute summation bounds every partial sum, including singletons.
The peak field is a certificate attached to the run. -/
def accumulate (x : Vector ℤ n) : Run ℤ :=
  ⟨∑ i, read x i, 4 + 6*n, ∑ i, (read x i).natAbs⟩

theorem accumulate_prefix (x : Vector ℤ n) (t : Finset (Fin n)) :
    (∑ i ∈ t, read x i).natAbs ≤ (accumulate x).peak :=
  (Int.natAbs_sum_le ..).trans
    (Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) (fun _ _ _ => Nat.zero_le _))

theorem accumulate_within {x : Fin n → ℤ} (hx : ∀ i, (x i).natAbs ≤ U) :
    (accumulate (Vector.ofFn x)).Within (4+6*n) (n*U) := by
  refine ⟨le_rfl, ?_⟩
  simp only [accumulate, read_ofFn]
  exact (Finset.sum_le_sum (s := Finset.univ) (fun i _ => hx i)).trans_eq (by simp)

/-- Repeated multiplication, including the zeroth power. -/
def multiplyPower {α : Type} [Monoid α] (x : α) : ℕ → α
  | 0 => 1
  | k+1 => multiplyPower x k * x

@[simp] theorem multiplyPower_eq {α : Type} [Monoid α] (x : α) (k : ℕ) : multiplyPower x k = x^k := by
  induction k <;> simp [multiplyPower, pow_succ, *]

theorem multiplyPower_prefix (x : ℤ) {p k : ℕ} (hp : p ≤ k) :
    (multiplyPower x p).natAbs ≤ max 1 (multiplyPower x k).natAbs := by
  rw [multiplyPower_eq, multiplyPower_eq, Int.natAbs_pow, Int.natAbs_pow]
  by_cases h : x.natAbs = 0
  · apply le_trans _ (le_max_left ..)
    exact (Nat.pow_le_pow_left (show x.natAbs ≤ 1 by omega) p).trans_eq (one_pow _)
  · exact (Nat.pow_le_pow_right (Nat.pos_of_ne_zero h) hp).trans (le_max_right ..)

def tally (k : ℕ) (x : Vector ℤ n) : Run ℤ :=
  let u := Vector.ofFn fun h => multiplyPower (read x h) k
  let r := accumulate u
  ⟨r.out, r.work + n*(4*k+8) + 4, max 1 r.peak⟩

theorem tally_eq (k : ℕ) (x : Vector ℤ n) : (tally k x).out = ∑ i, (read x i)^k := by
  simp only [tally, accumulate, read_ofFn, multiplyPower_eq]

theorem tally_within {x : Vector ℤ n} (hx : ∀ i, (read x i).natAbs ≤ U) (k : ℕ) :
    (tally k x).Within (4+6*n + n*(4*k+8) + 4) (max 1 (n * U^k)) := by
  have hu (i : Fin n) : (multiplyPower (read x i) k).natAbs ≤ U^k := by
    rw [multiplyPower_eq, Int.natAbs_pow]
    exact Nat.pow_le_pow_left (hx i) _
  exact ⟨le_rfl, max_le_max le_rfl (accumulate_within hu).peak⟩

end WalshSigns.Scan.Packing
