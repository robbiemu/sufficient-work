module

public import WalshSigns.Prefix.Tree
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Paired trees represent a conditioned shift prefix. Splitting a pair selects the
two children of its left tree and pairs them with the straight or crossed children
of its right tree. The weight includes the probability of the current cell. -/

@[expose] public section

namespace WalshSigns.Prefix

structure Cell (K : Type*) (k : ℕ) where
  weight : K
  left : MeanTree K k
  right : MeanTree K k

namespace Cell

variable {K : Type*} [Field K] {k : ℕ}

def score (c : Cell K k) : K := c.weight * (c.left.root * c.right.root)

def split (b : ZMod 2) (c : Cell K (k + 1)) : List (Cell K k) :=
  let w := c.weight / 2
  [⟨w, c.left.child 0, c.right.child b⟩, ⟨w, c.left.child 1, c.right.child (1 + b)⟩]

def Valid (c : Cell K k) : Prop := c.left.Valid ∧ c.right.Valid

theorem valid_split {c : Cell K (k + 1)} (hc : c.Valid) (b : ZMod 2)
    {x : Cell K k} (hx : x ∈ split b c) : x.Valid := by
  simp only [split, List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl <;> exact ⟨hc.1.child _, hc.2.child _⟩

/-- On fixing the entire remaining shift, read the leaf correlation. This definition
specifies the output; the bit-selection routine only evaluates `score`. -/
noncomputable def atShift {k : ℕ} (s : Bits k) (c : Cell ℝ k) : ℝ :=
  c.weight * avg (fun t => c.left.value t * c.right.value (t + s))

theorem atShift_zero (s : Bits 0) (c : Cell ℝ 0) : atShift s c = c.score := by
  obtain ⟨w, l, r⟩ := c
  cases l
  cases r
  simp [atShift, score, avgBitsZero, MeanTree.value, MeanTree.root]

theorem atShift_cons (b : ZMod 2) (s : Bits k) (c : Cell ℝ (k + 1)) :
    atShift (bitsCons b s) c = ((split b c).map (atShift s)).sum := by
  rw [atShift, avgBitsSucc]
  simp only [bitsCons_add, MeanTree.value_cons, zero_add, split, List.map_cons,
    List.map_nil, List.sum_cons, List.sum_nil, add_zero, atShift]
  ring

theorem score_split {c : Cell ℝ (k + 1)} (hc : c.Valid) :
    ((split 0 c).map score).sum + ((split 1 c).map score).sum = 2 * c.score := by
  rcases c with ⟨w, l, r⟩
  cases l with
  | branch μ l₀ l₁ =>
    cases r with
    | branch ν r₀ r₁ =>
      have hμ : μ = (l₀.root + l₁.root) / 2 := hc.1.1
      have hν : ν = (r₀.root + r₁.root) / 2 := hc.2.1
      have hbit : (1 : ZMod 2) + 1 = 0 := by decide
      simp [split, score, MeanTree.child, MeanTree.root, hbit, hμ, hν]
      ring

end Cell

variable {K : Type*} [Field K] {k : ℕ}

def score (cells : List (Cell K k)) : K := (cells.map Cell.score).sum

def expand (b : ZMod 2) (cells : List (Cell K (k + 1))) : List (Cell K k) :=
  cells.flatMap (Cell.split b)

theorem expand_length (b : ZMod 2) (cells : List (Cell K (k + 1))) :
    (expand b cells).length = 2 * cells.length := by
  induction cells with
  | nil => rfl
  | cons c cs ih =>
    change ((Cell.split b c) ++ expand b cs).length = 2 * (cs.length + 1)
    rw [List.length_append, ih]
    change 2 + 2 * cs.length = _
    omega

def Valid (cells : List (Cell K k)) : Prop := ∀ c ∈ cells, c.Valid

theorem valid_expand {cells : List (Cell K (k + 1))} (hv : Valid cells) (b : ZMod 2) :
    Valid (expand b cells) := by
  intro x hx
  obtain ⟨c, hc, hxc⟩ := List.mem_flatMap.mp hx
  exact Cell.valid_split (hv c hc) b hxc

noncomputable def scoreAt (s : Bits k) (cells : List (Cell ℝ k)) : ℝ :=
  (cells.map (Cell.atShift s)).sum

theorem scoreAt_zero (s : Bits 0) (cells : List (Cell ℝ 0)) :
    scoreAt s cells = score cells := by
  have h : Cell.atShift s = Cell.score := funext (Cell.atShift_zero s)
  simp only [scoreAt, score, h]

theorem scoreAt_cons (b : ZMod 2) (s : Bits k) (cells : List (Cell ℝ (k + 1))) :
    scoreAt (bitsCons b s) cells = scoreAt s (expand b cells) := by
  induction cells with
  | nil => rfl
  | cons c cs ih =>
    change Cell.atShift (bitsCons b s) c + scoreAt (bitsCons b s) cs =
      (((Cell.split b c ++ expand b cs).map (Cell.atShift s)).sum)
    rw [Cell.atShift_cons, ih, List.map_append, List.sum_append]
    rfl

theorem score_average {cells : List (Cell ℝ (k + 1))} (hv : Valid cells) :
    score (expand 0 cells) + score (expand 1 cells) = 2 * score cells := by
  induction cells with
  | nil => simp [score, expand]
  | cons c cs ih =>
    have hc := Cell.score_split (hv c (by simp))
    have hcs := ih (fun x hx => hv x (by simp [hx]))
    change (((Cell.split 0 c ++ expand 0 cs).map Cell.score).sum) +
      (((Cell.split 1 c ++ expand 1 cs).map Cell.score).sum) =
      2 * (c.score + score cs)
    simp only [List.map_append, List.sum_append]
    unfold score at hcs
    unfold score
    linarith

/-- The cached score is exactly the uniform conditional mean over all suffix
shifts. Evaluating this specification by enumerating suffixes is unnecessary. -/
theorem avg_scoreAt (k : ℕ) (cells : List (Cell ℝ k)) (hv : Valid cells) :
    avg (fun s => scoreAt s cells) = score cells := by
  induction k with
  | zero => rw [avgBitsZero, scoreAt_zero]
  | succ k ih =>
    rw [avgBitsSucc]
    simp only [scoreAt_cons]
    rw [ih _ (valid_expand hv 0), ih _ (valid_expand hv 1), score_average hv]
    ring

end WalshSigns.Prefix
