module

public import FixedGridQuantization.Scalar.Attainment
public import FixedGridQuantization.Ternary
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Outer products of signed copies, including row- and column-scaled codebooks. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

variable {k m n : ℕ} {A B : Codebook}

/-- The squared Frobenius loss of the gauged and rounded matrix factors.
The functions may vary by external row and column, respectively. -/
noncomputable def copyLoss (qL : Fin m → ℝ → ℝ) (qR : Fin n → ℝ → ℝ)
    (u : Vec m) (a b : Vec k) (v : Vec n) (G : Gauge k) : ℝ :=
  let L := vecMulVec u a
  let R := vecMulVec b v
  matrixLoss (L * R)
    (Matrix.of (fun i l => qL i ((L * G.val) i l)) *
     Matrix.of (fun l j => qR j ((G⁻¹.val * R) l j)))

/-- A row or column attains its prescribed coefficient range. -/
def HasAbsmax (v : Vec k) (L : ℝ) : Prop :=
  (∀ i, |v i| ≤ L) ∧ ∃ i, |v i| = L

/-- Per-row signed multisets and the right column Gram of the two opposite columns. -/
def MatchedColumnGeometry (b c : Vec k) : Prop :=
  (∀ i, ({b i, -b i} : Multiset ℝ) = {c i, -c i}) ∧
    (vecMulVec b (![1,-1] : Vec 2))ᵀ * vecMulVec b ![1,-1] =
      (vecMulVec c (![1,-1] : Vec 2))ᵀ * vecMulVec c ![1,-1]

theorem matchedColumnGeometry_of_magnitudes (b c : Vec k) (h : ∀ i, |b i| = |c i|) :
    MatchedColumnGeometry b c := by
  constructor
  · intro i
    rcases abs_eq_abs.mp (h i) with he | he
    · rw [he]
    · rw [he, neg_neg, Multiset.pair_comm]
  · have tr (v : Vec k) :
        (vecMulVec v (![1,-1] : Vec 2))ᵀ = vecMulVec (![1,-1] : Vec 2) v := by
      ext i j
      exact mul_comm _ _
    have hdot : dotProduct b b = dotProduct c c := by
      refine Finset.sum_congr rfl fun i _ ↦ ?_
      calc
        b i * b i = |b i|^2 := by rw [sq_abs, pow_two]
        _ = |c i|^2 := congrArg (fun x : ℝ ↦ x^2) (h i)
        _ = c i * c i := by rw [sq_abs, pow_two]
    rw [tr, tr, vecMulVec_mul_vecMulVec, vecMulVec_mul_vecMulVec, hdot]

/-- Actual Frobenius loss for the row a and two opposite columns b, −b. -/
noncomputable def pairedLoss (qA qB : ℝ → ℝ) (a b : Vec k) (G : Gauge k) : ℝ :=
  copyLoss (fun _ ↦ qA) (fun _ ↦ qB) (1 : Vec 1) a b ![1, -1] G

/-- Only the rounded values at the transformed right coefficients need to
respect the opposite column. This includes strict inputs for arbitrary tie rules. -/
theorem pairedLoss_eq (qA qB : ℝ → ℝ) (a b : Vec k) (G : Gauge k)
    (hneg : ∀ i, qB (-((G⁻¹.val *ᵥ b) i)) = -qB ((G⁻¹.val *ᵥ b) i)) :
    pairedLoss qA qB a b G = 2 * (dotProduct a b -
      dotProduct (qA ∘ (a ᵥ* G.val)) (qB ∘ (G⁻¹.val *ᵥ b))) ^ 2 := by
  let x := qA ∘ (a ᵥ* G.val)
  let y := qB ∘ (G⁻¹.val *ᵥ b)
  have hleft : Matrix.of (fun i l ↦ qA ((vecMulVec (1 : Vec 1) a * G.val) i l)) =
      vecMulVec (1 : Vec 1) x := by
    ext i l
    rw [vecMulVec_mul]
    change qA (1 * _) = 1 * qA _
    rw [one_mul, one_mul]
  have hright : Matrix.of (fun l j ↦ qB ((G⁻¹.val * vecMulVec b (![1, -1] : Vec 2)) l j)) =
      vecMulVec y (![1, -1] : Vec 2) := by
    ext l j
    rw [mul_vecMulVec]
    change qB ((G⁻¹.val *ᵥ b) l * (![1,-1] : Vec 2) j) = y l * (![1,-1] : Vec 2) j
    fin_cases j
    · change qB (_ * 1) = qB _ * 1
      simp only [mul_one]
    · change qB (_ * (-1)) = qB _ * (-1)
      simpa only [mul_neg_one] using hneg l
  simp only [pairedLoss, copyLoss, hleft, hright, vecMulVec_mul_vecMulVec, matrixLoss, vecMulVec_apply,
    Pi.smul_apply, smul_eq_mul]
  simp [Fin.sum_univ_two, x, y]
  ring

private theorem copyLoss_eq (QA : Nearest A) (QB : Nearest B)
    (qL : Fin m → ℝ → ℝ) (qR : Fin n → ℝ → ℝ)
    (u : Vec m) (a b : Vec k) (v : Vec n) (G : Gauge k)
    (hL : ∀ i x, qL i (u i * x) = u i * QA.round x)
    (hR : ∀ j x, qR j (x * v j) = QB.round x * v j) :
    copyLoss qL qR u a b v G =
      (∑ i, u i ^ 2) * (∑ j, v j ^ 2) * |decoded QA QB a b G - dotProduct a b| ^ 2 := by
  have hleft :
      Matrix.of (fun i l => qL i ((vecMulVec u a * G.val) i l)) =
        vecMulVec u (QA.round ∘ (a ᵥ* G.val)) := by
    ext i l
    rw [vecMulVec_mul]
    exact hL i _
  have hright :
      Matrix.of (fun l j => qR j ((G⁻¹.val * vecMulVec b v) l j)) =
        vecMulVec (QB.round ∘ (G⁻¹.val *ᵥ b)) v := by
    ext l j
    rw [mul_vecMulVec]
    exact hR j _
  simp only [copyLoss, hleft, hright, vecMulVec_mul_vecMulVec, matrixLoss,
    vecMulVec_apply, Pi.smul_apply, smul_eq_mul, sq_abs, decoded]
  simp only [Finset.sum_mul, Finset.mul_sum]
  conv_rhs => rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- Row- and column-dependent quantizers compatible with the respective scales
give the manuscript's extension to arbitrary real outer vectors. -/
theorem scaled_copies {k m n : ℕ} (hk : 0 < k) (QA : Nearest A) (QB : Nearest B)
    (qL : Fin m → ℝ → ℝ) (qR : Fin n → ℝ → ℝ)
    (u : Vec m) (a b : Vec k) (v : Vec n)
    (hL : ∀ i x, qL i (u i * x) = u i * QA.round x)
    (hR : ∀ j x, qR j (x * v j) = QB.round x * v j) :
    IsLeast (Set.range (copyLoss qL qR u a b v))
      ((∑ i, u i ^ 2) * (∑ j, v j ^ 2) * Metric.infDist (dotProduct a b) (sumset k A B) ^ 2) := by
  have h := scalar_sumset_attainment hk QA QB a b
  obtain ⟨G, hG⟩ := h.1
  refine ⟨⟨G, ?_⟩, ?_⟩
  · rw [copyLoss_eq QA QB qL qR u a b v G hL hR]
    exact congrArg (_ * ·) hG
  · rintro _ ⟨H, rfl⟩
    rw [copyLoss_eq QA QB qL qR u a b v H hL hR]
    exact mul_le_mul_of_nonneg_left (h.2 ⟨H, rfl⟩) (by positivity)

/-- With signed copy coefficients, odd rounding itself gives scale compatibility. -/
private theorem signed_round (Q : Nearest A) (hodd : ∀ x, Q.round (-x) = -Q.round x)
    {s : ℝ} (hs : s = -1 ∨ s = 0 ∨ s = 1) (x : ℝ) :
    Q.round (s * x) = s * Q.round x := by
  rcases hs with rfl | rfl | rfl <;> simp [hodd, Q.fixed A.zero_mem]

/-- Odd nearest-point quantization entails symmetry of the codebook. -/
theorem Nearest.neg_mem_of_odd (Q : Nearest A) (hodd : ∀ x, Q.round (-x) = -Q.round x)
    {s : ℝ} (hs : s ∈ A.codes) : -s ∈ A.codes := by
  simpa only [hodd, Q.fixed hs] using Q.mem (-s)

/-- The signed-copies corollary, with explicit Frobenius loss over the same inner gauges. -/
theorem signed_copies (hk : 0 < k) (QA : Nearest A) (QB : Nearest B)
    (hQA : ∀ x, QA.round (-x) = -QA.round x) (hQB : ∀ x, QB.round (-x) = -QB.round x)
    (u : Vec m) (a b : Vec k) (v : Vec n)
    (hu : ∀ i, u i = -1 ∨ u i = 0 ∨ u i = 1) (hv : ∀ j, v j = -1 ∨ v j = 0 ∨ v j = 1) :
    IsLeast (Set.range (copyLoss (fun _ => QA.round) (fun _ => QB.round) u a b v))
      ((∑ i, u i ^ 2) * (∑ j, v j ^ 2) * Metric.infDist (dotProduct a b) (sumset k A B) ^ 2) := by
  apply scaled_copies hk QA QB
  · exact fun i x => signed_round QA hQA (hu i) x
  · intro j x
    simpa only [mul_comm (v j)] using signed_round QB hQB (hv j) x

end FixedGridQuantization.Scalar
