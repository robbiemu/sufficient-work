module

public import FixedGridQuantization.Scalar.Attainment
public import FixedGridQuantization.Ternary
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
