module

public import WalshSigns.Prefix.Frontier
import Mathlib.Tactic.Linarith

/-! The cached prefix selector, the local conditional-expectation bound, and the
number of pairs read while scoring the two candidate bits. -/

@[expose] public section

namespace WalshSigns

namespace Prefix

structure Run (k : ℕ) where
  shift : Bits k
  /-- Both candidates' cells are scored at every comparison. -/
  pairsScored : ℕ
  /-- Scalar operations after the trees are built. For each candidate, `split`
  halves one weight per source cell and `score` performs two products and one
  addition per output cell. The two candidate scores require one comparison. -/
  realOps : ℕ

variable {K : Type*}

section Algorithm

variable [Field K] [LinearOrder K]

/-- Compare the two next-prefix scores, choose zero on equality, then recurse
on that frontier. The two candidates share the already-built subtrees. -/
def run : (k : ℕ) → List (Cell K k) → Run k
  | 0, _ => ⟨0, 0, 0⟩
  | k + 1, cells =>
    let straight := expand 0 cells
    let crossed := expand 1 cells
    let next : ZMod 2 × List (Cell K k) :=
      if score straight ≤ score crossed then (0, straight) else (1, crossed)
    let rest := run k next.2
    let pairs := straight.length + crossed.length
    ⟨bitsCons next.1 rest.shift, pairs + rest.pairsScored,
      2 * cells.length + 3 * pairs + 1 + rest.realOps⟩

/-- Enumerating the rows in a different order leaves every bit choice unchanged. -/
theorem run_perm (k : ℕ) {xs ys : List (Cell K k)} (hp : xs.Perm ys) :
    run k xs = run k ys := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have hp' (b : ZMod 2) : (expand b xs).Perm (expand b ys) := hp.flatMap_right _
    have hs (b : ZMod 2) : score (expand b xs) = score (expand b ys) :=
      ((hp' b).map Cell.score).sum_eq
    by_cases h : score (expand 0 ys) ≤ score (expand 1 ys)
    · simp only [run, hs, h, ite_true, (hp' 0).length_eq, (hp' 1).length_eq, hp.length_eq,
        ih (hp' 0)]
    · simp only [run, hs, h, ite_false, (hp' 0).length_eq, (hp' 1).length_eq, hp.length_eq,
        ih (hp' 1)]

/-- The completed shift has score at most the current prefix score. -/
theorem run_score_le (k : ℕ) (cells : List (Cell ℝ k)) (hv : Valid cells) :
    scoreAt (run k cells).shift cells ≤ score cells := by
  induction k with
  | zero => exact (scoreAt_zero _ _).le
  | succ k ih =>
    have hav := score_average hv
    by_cases h : score (expand 0 cells) ≤ score (expand 1 cells)
    · simp only [run, h, ite_true, scoreAt_cons]
      exact (ih _ (valid_expand hv 0)).trans (by linarith)
    · simp only [run, h, ite_false, scoreAt_cons]
      exact (ih _ (valid_expand hv 1)).trans (by linarith)

/-- If the initial frontier has `n` cells, the two candidate scores read
`4n(2^k - 1)` pairs in total. -/
theorem pairsScored_add (k : ℕ) (cells : List (Cell K k)) :
    (run k cells).pairsScored + 4 * cells.length = 4 * cells.length * 2 ^ k := by
  induction k with
  | zero => simp [run]
  | succ k ih =>
    by_cases h : score (expand 0 cells) ≤ score (expand 1 cells)
    · simp only [run, h, ite_true, expand_length, pow_succ]
      have hr := ih (expand 0 cells)
      rw [expand_length] at hr
      nlinarith only [hr]
    · simp only [run, h, ite_false, expand_length, pow_succ]
      have hr := ih (expand 1 cells)
      rw [expand_length] at hr
      nlinarith only [hr]

theorem pairsScored_eq (k : ℕ) (cells : List (Cell K k)) :
    (run k cells).pairsScored = 4 * cells.length * (2 ^ k - 1) := by
  have h := pairsScored_add k cells
  rw [Nat.mul_sub, Nat.mul_one]
  omega

theorem twice_realOps (k : ℕ) (cells : List (Cell K k)) :
    2 * (run k cells).realOps = 7 * (run k cells).pairsScored + 2 * k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    by_cases h : score (expand 0 cells) ≤ score (expand 1 cells)
    · simp only [run, h, ite_true, expand_length]
      have hr := ih (expand 0 cells)
      omega
    · simp only [run, h, ite_false, expand_length]
      have hr := ih (expand 1 cells)
      omega

theorem realOps_eq (k : ℕ) (cells : List (Cell K k)) :
    (run k cells).realOps = 14 * cells.length * (2 ^ k - 1) + k := by
  have h := twice_realOps k cells
  rw [pairsScored_eq] at h
  nlinarith only [h]

/-- Materialize the root pair of each row once. -/
def roots {ι : Type*} (k : ℕ) (rows : List ι) (ω : ι → K) (A B : ι → Bits k → K) :
    List (Cell K k) :=
  rows.map (fun i => ⟨ω i, MeanTree.tabulate k (A i), MeanTree.tabulate k (B i)⟩)

end Algorithm

/-- Building the two root trees for each row uses one addition and one division
per internal node. Input leaf evaluations are charged to the supplied functions. -/
def treeBuildOps {k : ℕ} (cells : List (Cell K k)) : ℕ :=
  (cells.map (fun c => 2 * (c.left.internalNodes + c.right.internalNodes))).sum

theorem treeBuildOps_eq (k : ℕ) (cells : List (Cell K k)) :
    treeBuildOps cells = 4 * cells.length * (2 ^ k - 1) := by
  induction cells with
  | nil => simp [treeBuildOps]
  | cons c cs ih =>
    change 2 * (c.left.internalNodes + c.right.internalNodes) + treeBuildOps cs = _
    have hl := c.left.internalNodes_add_one
    have hr := c.right.internalNodes_add_one
    have hleft : c.left.internalNodes = 2 ^ k - 1 := by omega
    have hright : c.right.internalNodes = 2 ^ k - 1 := by omega
    rw [hleft, hright, ih, List.length_cons]
    ring

end Prefix

/-- The shared shift from the paper's bit-by-bit conditional-expectation procedure. -/
noncomputable def chooseShift {ι : Type*} [Fintype ι] (k : ℕ) (ω : ι → ℝ)
    (A B : ι → Bits k → ℝ) : Bits k :=
  (Prefix.run k (Prefix.roots k Finset.univ.toList ω A B)).shift

/-- On a numbered bank the ordinary enumeration `0, …, m−1` produces exactly
the abstract finite-type selector's shift. -/
theorem chooseShift_finRange {m : ℕ} (k : ℕ) (ω : Fin m → ℝ)
    (A B : Fin m → Bits k → ℝ) :
    chooseShift k ω A B = (Prefix.run k (Prefix.roots k (List.finRange m) ω A B)).shift := by
  have hp : (Finset.univ : Finset (Fin m)).toList.Perm (List.finRange m) :=
    (List.perm_ext_iff_of_nodup (Finset.nodup_toList _) (List.nodup_finRange _)).2
      (fun i => by simp [List.mem_finRange])
  exact congrArg Prefix.Run.shift (Prefix.run_perm k (hp.map _))

/-- For arbitrary fixed weights, the chosen correlation is at most the
independent-pairing score. -/
theorem chooseShift_score_le {ι : Type*} [Fintype ι] (k : ℕ) (ω : ι → ℝ)
    (A B : ι → Bits k → ℝ) :
    (∑ i, ω i * avg (fun t : Bits k => A i t * B i (t + chooseShift k ω A B))) ≤
      ∑ i, ω i * (avg (A i) * avg (B i)) := by
  classical
  let cells := Prefix.roots k Finset.univ.toList ω A B
  have hv : Prefix.Valid cells := by
    intro c hc
    obtain ⟨i, _, rfl⟩ := List.mem_map.mp hc
    exact ⟨Prefix.MeanTree.valid_tabulate k _, Prefix.MeanTree.valid_tabulate k _⟩
  have h := Prefix.run_score_le k cells hv
  change Prefix.scoreAt (chooseShift k ω A B) cells ≤ Prefix.score cells at h
  simpa [cells, Prefix.roots, Prefix.scoreAt, Prefix.score, List.map_map,
    Function.comp_def, Prefix.Cell.atShift, Prefix.Cell.score, Prefix.MeanTree.value_tabulate,
    Prefix.MeanTree.root_tabulate, Finset.sum_map_toList] using h

theorem chooseShift_pairsScored {ι : Type*} [Fintype ι] (k : ℕ) (ω : ι → ℝ)
    (A B : ι → Bits k → ℝ) :
    (Prefix.run k (Prefix.roots k Finset.univ.toList ω A B)).pairsScored =
      4 * Fintype.card ι * (2 ^ k - 1) := by
  rw [Prefix.pairsScored_eq]
  simp [Prefix.roots]

theorem chooseShift_realOps {ι : Type*} [Fintype ι] (k : ℕ) (ω : ι → ℝ)
    (A B : ι → Bits k → ℝ) :
    (Prefix.run k (Prefix.roots k Finset.univ.toList ω A B)).realOps =
      14 * Fintype.card ι * (2 ^ k - 1) + k := by
  rw [Prefix.realOps_eq]
  simp [Prefix.roots]

/-- Complete shift-selection cost given the leaf values of `A` and `B`. -/
theorem chooseShift_treeAndRunOps {ι : Type*} [Fintype ι] (k : ℕ) (ω : ι → ℝ)
    (A B : ι → Bits k → ℝ) :
    let cells := Prefix.roots k Finset.univ.toList ω A B
    Prefix.treeBuildOps cells + (Prefix.run k cells).realOps =
      18 * Fintype.card ι * (2 ^ k - 1) + k := by
  dsimp only
  rw [Prefix.treeBuildOps_eq, chooseShift_realOps]
  simp only [Prefix.roots, List.length_map, Finset.length_toList, Finset.card_univ]
  ring

end WalshSigns
