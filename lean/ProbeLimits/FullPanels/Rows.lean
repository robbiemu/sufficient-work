module

public import ProbeLimits.Neighbors.Scores
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Euclidean coordinates of the fixed binary classifier in the set converse. The
trainable matrix contributes a full matrix block to the metric on parameter space. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors
open scoped InnerProductSpace

abbrev Hidden := Fin 3 ⊕ (Fin 2 ⊕ (Id ⊕ Unit))
abbrev Coord := Fin 3 ⊕ (Hidden ⊕ (Id × Hidden))
abbrev Space := EuclideanSpace ℝ Coord
abbrev Head := EuclideanSpace ℝ (Fin 3)

def delta : ℝ := 1 / 128
def ell : ℝ := 1 / 64
def radius : ℝ := 1 / 4194304

def number : Id → ℕ := Sum.elim (fun i ↦ i.val + 1) (fun o ↦ 17 + o.val)

def visible (i : Id) : ℝ := (if i.isLeft then delta else 0) + (number i : ℝ) / 2097152

theorem visible_range (i : Id) : 0 < visible i ∧ visible i < 1/125 := by
  cases i with
  | inl i =>
    have h : (i.val : ℝ) < 16 := by exact_mod_cast i.isLt
    have h0 : 0 ≤ (i.val : ℝ) := Nat.cast_nonneg _
    simp only [visible, Sum.isLeft_inl, ite_true, number, Sum.elim_inl, Nat.cast_add, Nat.cast_one, delta]
    constructor <;> linarith
  | inr o =>
    have h : (o.val : ℝ) < 48 := by exact_mod_cast o.isLt
    have h0 : 0 ≤ (o.val : ℝ) := Nat.cast_nonneg _
    simp only [visible, Sum.isLeft_inr, Bool.false_eq_true, ite_false, number, Sum.elim_inr,
      Nat.cast_add, Nat.cast_ofNat]
    constructor <;> linarith

def signI (i : Fin 16) : ℤ := if i.val < 8 then 1 else -1
def signO (o : Fin 48) : ℤ := if o.val < 24 then 1 else -1
def sign (i : Id) : ℝ := (Sum.elim signI signO i : ℤ)

theorem sign_abs (i : Id) : |sign i| = 1 := by
  cases i <;> simp [sign, signI, signO, apply_ite]

def axis : Id → Fin 2 := Sum.elim (fun _ ↦ 0) (fun _ ↦ 1)

def remainder (i : Id) : ℝ := 5 * visible i ^ 2 / 4 + 2 * delta^2 + 2 * ell^2 + radius^2

def height (i : Id) : ℝ := Real.sqrt (1 - remainder i)

theorem remainder_range (i : Id) : 0 ≤ remainder i ∧ remainder i < 8/10000 := by
  obtain ⟨hpos, hlt⟩ := visible_range i
  have hs := sq_lt_sq' (by linarith : -(1/125 : ℝ) < visible i) hlt
  unfold remainder delta ell radius
  constructor
  · positivity
  · linarith

theorem height_sq (i : Id) : height i ^ 2 = 1 - remainder i :=
  Real.sq_sqrt (by linarith [(remainder_range i).2])

theorem height_range (i : Id) : 1 - 1/2000 < height i ∧ height i ≤ 1 := by
  obtain ⟨lo, hi⟩ := remainder_range i
  have hn : 0 ≤ height i := Real.sqrt_nonneg _
  constructor
  · by_contra! h
    nlinarith only [height_sq i, hi, mul_nonneg (by linarith : 0 ≤ (1 - 1/2000) - height i)
      (by linarith : 0 ≤ (1 - 1/2000) + height i)]
  · nlinarith only [height_sq i, lo, hn, sq_nonneg (height i - 1)]

def headRow (i : Id) : Fin 3 → ℝ := ![0, visible i, delta]
def headQuery : Fin 3 → ℝ := ![0, 1/2, 0]
def lastHidden : Hidden := .inr (.inr (.inr ()))
def axisHidden (j : Fin 2) : Hidden := .inr (.inl j)
def axisCoord (j : Fin 2) : Coord := .inr (.inl (axisHidden j))

def tailCoord (tau : ℝ) : ℝ := Real.sqrt (radius^2 - (3*tau/2)^2)

def hiddenRow (i : Id) (tau : ℝ) : Hidden → ℝ :=
  Sum.elim ![-visible i/2, 3*tau/2, tailCoord tau]
    (Sum.elim (fun j ↦ if j = axis i then height i * sign i else 0)
      (Sum.elim (fun k ↦ if k = i then ell else 0) (fun _ ↦ delta)))

def hiddenQuery : Hidden → ℝ := Sum.elim ![1, 1, 0] (fun _ ↦ 0)
def theta (j : Hidden) : ℝ := if j = lastHidden then ell else 0
def matrixRow (i k : Id) (j : Hidden) : ℝ := if k = i then theta j else 0

def pack (u : Fin 3 → ℝ) (v : Hidden → ℝ) (M : Id → Hidden → ℝ) : Space :=
  WithLp.toLp 2 (Sum.elim u (Sum.elim v (Function.uncurry M)))

def row (i : Id) (tau : ℝ) : Space := pack (headRow i) (hiddenRow i tau) (matrixRow i)
def query : Space := pack headQuery hiddenQuery (fun _ _ ↦ 0)
def projectHead (g : Space) : Head := WithLp.toLp 2 (fun j ↦ g (.inl j))

def cosine {ι : Type*} [Fintype ι] (v w : EuclideanSpace ℝ ι) : ℝ :=
  ⟪v, w⟫_ℝ / (‖v‖ * ‖w‖)

theorem inner_pack (u u' : Fin 3 → ℝ) (v v' : Hidden → ℝ) (M M' : Id → Hidden → ℝ) :
    ⟪pack u v M, pack u' v' M'⟫_ℝ =
      (∑ k, u k * u' k) + (∑ j, v j * v' j) + ∑ i, ∑ j, M i j * M' i j := by
  simp [pack, EuclideanSpace.inner_toLp_toLp, dotProduct, Fintype.sum_sum_type,
    Fintype.sum_prod_type, mul_comm, add_assoc]

theorem norm_sq_pack (u : Fin 3 → ℝ) (v : Hidden → ℝ) (M : Id → Hidden → ℝ) :
    ‖pack u v M‖^2 = (∑ k, u k ^ 2) + (∑ j, v j ^ 2) + ∑ i, ∑ j, M i j ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, inner_pack]
  simp only [sq]

theorem tail_sq {tau : ℝ} (ht : 0 < tau ∧ tau < 2 * radius / 3) :
    tailCoord tau ^ 2 = radius ^ 2 - (3*tau/2)^2 := by
  apply Real.sq_sqrt
  nlinarith only [mul_nonneg (by linarith [ht.2] : 0 ≤ radius - 3*tau/2)
    (by linarith [ht.1, ht.2] : 0 ≤ radius + 3*tau/2)]

private theorem norm_sq_hidden (i : Id) (tau : ℝ) :
    (∑ j, hiddenRow i tau j ^ 2) =
      (-visible i/2)^2 + (3*tau/2)^2 + tailCoord tau^2 + height i^2 + ell^2 + delta^2 := by
  have hs : sign i ^ 2 = 1 := by rw [← sq_abs, sign_abs]; norm_num
  simp [hiddenRow, Fintype.sum_sum_type, Fin.sum_univ_three, mul_pow, hs]
  ring

private theorem norm_sq_matrix (i : Id) : (∑ k, ∑ j, matrixRow i k j ^ 2) = ell^2 := by
  simp [matrixRow, theta, sum_ite_irrel]

theorem row_unit (i : Id) {tau : ℝ} (ht : 0 < tau ∧ tau < 2 * radius / 3) :
    ‖row i tau‖ = 1 := by
  have hs : ‖row i tau‖^2 = 1 := by
    rw [row, norm_sq_pack, norm_sq_hidden, norm_sq_matrix, tail_sq ht, height_sq]
    simp [headRow, Fin.sum_univ_three, remainder]
    ring
  nlinarith only [hs, norm_nonneg (row i tau)]

theorem query_norm : ‖query‖ = 3/2 := by
  have hs : ‖query‖^2 = 9/4 := by
    rw [query, norm_sq_pack]
    norm_num [headQuery, hiddenQuery, Fin.sum_univ_three, Fintype.sum_sum_type]
  nlinarith only [hs, norm_nonneg query]

theorem full_cosine (i : Id) {tau : ℝ} (ht : 0 < tau ∧ tau < 2 * radius / 3) :
    cosine query (row i tau) = tau := by
  rw [cosine, row_unit i ht, query_norm, query, row, inner_pack]
  simp [headQuery, headRow, hiddenQuery, hiddenRow, Fintype.sum_sum_type, Fin.sum_univ_three]
  ring

theorem fixed_heads (i : Id) (tau : ℝ) : projectHead (row i tau) = WithLp.toLp 2 (headRow i) := rfl

theorem head_cosine (i : Id) (tau : ℝ) :
    cosine (projectHead query) (projectHead (row i tau)) =
      visible i / Real.sqrt (visible i ^ 2 + delta^2) := by
  let x : Head := WithLp.toLp 2 (headRow i)
  let q : Head := WithLp.toLp 2 headQuery
  have hx : ‖x‖^2 = visible i ^ 2 + delta^2 := by
    rw [← real_inner_self_eq_norm_sq]
    dsimp only [x]
    rw [EuclideanSpace.inner_toLp_toLp]
    simp [headRow, dotProduct, Fin.sum_univ_three, sq]
  have hq : ‖q‖ = 1/2 := by
    have hq2 : ‖q‖^2 = 1/4 := by
      rw [← real_inner_self_eq_norm_sq]
      dsimp only [q]
      rw [EuclideanSpace.inner_toLp_toLp]
      norm_num [headQuery, dotProduct, Fin.sum_univ_three]
    nlinarith only [hq2, norm_nonneg q]
  have hd : ⟪q,x⟫_ℝ = visible i/2 := by
    simp [q, x, headQuery, headRow, EuclideanSpace.inner_toLp_toLp, dotProduct, Fin.sum_univ_three]
    ring
  change ⟪q,x⟫_ℝ / (‖q‖ * ‖x‖) = _
  rw [hq, hd, ← hx, Real.sqrt_sq (norm_nonneg _)]
  ring

end ProbeLimits.FullPanels
