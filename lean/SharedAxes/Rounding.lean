module

public import GaugeFloors.Unclipped

/-! Finite product-unbiased joint laws and an attaining shared rectangular partial identity. -/

@[expose] public section

namespace SharedAxes

open Matrix FixedGridQuantization GaugeFloors.Stochastic
open scoped BigOperators

variable {m k n a b Ω : Type*} [Fintype m] [Fintype k] [Fintype n] [Fintype Ω]

/-- The extra product-mean condition is imposed on the actual joint factor draws. -/
def ProductMean {μ : Law Ω} {X : Matrix m k ℝ} {Y : Matrix k n ℝ}
    (T : Matrix m n ℝ) (U : Rounding μ X) (V : Rounding μ Y) : Prop :=
  ∀ i j, μ.expect (fun ω ↦ ((U.code ω * V.code ω) i j : ℝ)) = T i j

/-- Operand or within-operand independence is unnecessary for the integer lower bound. -/
theorem entryFloor_le_coupledRisk {μ : Law Ω} {X : Matrix m k ℝ} {Y : Matrix k n ℝ}
    (T : Matrix m n ℝ) (U : Rounding μ X) (V : Rounding μ Y) (hm : ProductMean T U V) :
    entrywiseVarianceFloor T ≤ coupledRisk T U V := by
  simp only [entrywiseVarianceFloor, coupledRisk, cost, matrixLoss, Matrix.map_apply, Law.expect_sum]
  exact Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦
    μ.integerCenteredMoment_lower (fun ω ↦ (U.code ω * V.code ω) i j) (T i j) (hm i j)

private theorem adjacent_variance (μ : Law Ω) (x : ℝ) (z : Ω → ℤ)
    (hm : μ.expect (fun ω ↦ (z ω : ℝ)) = x) (ha : ∀ ω, Adjacent x (z ω)) :
    μ.expect (fun ω ↦ (x - (z ω : ℝ))^2) = |x| - x^2 := by
  rw [μ.integerCenteredMoment z x hm]
  congr 1
  by_cases hx : 0 ≤ x
  · have he (ω : Ω) : (z ω : ℝ)^2 = (z ω : ℝ) := by
      rcases ha ω with hz | ⟨hz, _⟩ | ⟨_, hn⟩
      · simp [hz]
      · simp [hz]
      · exact (not_lt_of_ge hx hn).elim
    simp only [he, hm, abs_of_nonneg hx]
  · have he (ω : Ω) : (z ω : ℝ)^2 = (-1 : ℝ) * (z ω : ℝ) := by
      rcases ha ω with hz | ⟨_, hp⟩ | ⟨hz, _⟩
      · simp [hz]
      · exact (hx hp.le).elim
      · norm_num [hz]
    simp only [he]
    rw [μ.expect_smul, hm, neg_one_mul, abs_of_neg (lt_of_not_ge hx)]

theorem coupledRisk_eq_entryFloor_of_adjacent {μ : Law Ω} {X : Matrix m k ℝ} {Y : Matrix k n ℝ}
    (T : Matrix m n ℝ) (U : Rounding μ X) (V : Rounding μ Y) (hm : ProductMean T U V)
    (ha : ∀ ω i j, Adjacent (T i j) ((U.code ω * V.code ω) i j)) :
    coupledRisk T U V = entrywiseVarianceFloor T := by
  simp only [entrywiseVarianceFloor, coupledRisk, cost, matrixLoss, Matrix.map_apply, Law.expect_sum]
  exact Finset.sum_congr rfl fun i _ ↦ Finset.sum_congr rfl fun j _ ↦
    adjacent_variance μ (T i j) _ (hm i j) (fun ω ↦ ha ω i j)

/-- Each active output row selects a distinct inner coordinate. Inactive rows decode to zero. -/
structure RowSelector (m k : Type*) where
  index : m → Option k
  unique : ∀ {i i' t}, index i = some t → index i' = some t → i = i'

namespace RowSelector

variable (p : RowSelector m k) [DecidableEq k]

def matrix (R : Type*) [Zero R] [One R] : Matrix m k R :=
  Matrix.of fun i t ↦ if p.index i = some t then 1 else 0

omit [Fintype m] [Fintype k] in
theorem inRange : UnitEntries (p.matrix ℝ) := by
  intro i t
  change |if p.index i = some t then (1 : ℝ) else 0| ≤ 1
  split_ifs <;> norm_num

omit [Fintype m] [Fintype n] in
theorem matrix_mul {R : Type*} [Semiring R] (Y : Matrix k n R) (i : m) (j : n) :
    (p.matrix R * Y) i j = (p.index i).elim 0 (fun t ↦ Y t j) := by
  cases he : p.index i with
  | none => simp [Matrix.mul_apply, matrix, he]
  | some t => simp [Matrix.mul_apply, matrix, he, ite_mul]

def rounding (μ : Law Ω) : Rounding μ (p.matrix ℝ) where
  code _ := p.matrix ℤ
  adjacent := by
    intro _ i t
    by_cases he : p.index i = some t <;> simp [matrix, he, Adjacent]
  marginal := by
    intro i t
    rw [μ.expect_const]
    by_cases he : p.index i = some t <;> norm_num [matrix, he, clip]

theorem attains {μ : Law Ω} {Y : Matrix k n ℝ} (hY : UnitEntries Y) (V : Rounding μ Y) :
    ProductMean (p.matrix ℝ * Y) (p.rounding μ) V ∧
      coupledRisk (p.matrix ℝ * Y) (p.rounding μ) V = entrywiseVarianceFloor (p.matrix ℝ * Y) := by
  have hm : ProductMean (p.matrix ℝ * Y) (p.rounding μ) V := by
    intro i j
    change μ.expect (fun ω ↦ ((p.matrix ℤ * V.code ω) i j : ℝ)) = _
    cases he : p.index i with
    | none => simp [matrix_mul, he, μ.expect_const]
    | some t => simp [matrix_mul, he, V.marginal, clip_eq_of_unit (hY t j)]
  refine ⟨hm, coupledRisk_eq_entryFloor_of_adjacent _ _ _ hm ?_⟩
  intro ω i j
  change Adjacent ((p.matrix ℝ * Y) i j) ((p.matrix ℤ * V.code ω) i j)
  cases he : p.index i with
  | none => simp [matrix_mul, he, Adjacent]
  | some t => simpa only [matrix_mul, he, Option.elim_some] using V.adjacent ω t j

end RowSelector

/-- A single joint law holds both input codes. Its one deterministically rounded weight
is used in both products. All input fields, including unused inner coordinates, are sampled. -/
theorem shared_selector_attains [Fintype a] [Fintype b] [DecidableEq k] [DecidableEq a]
    [DecidableEq b] (p : RowSelector m k) (Y : Matrix k a ℝ) (Z : Matrix k b ℝ)
    (hy : UnitEntries Y) (hz : UnitEntries Z) :
    ∃ (μ : Law (k × (a ⊕ b) → Bool)) (V : Rounding μ Y) (W : Rounding μ Z),
      (ProductMean (p.matrix ℝ * Y) (p.rounding μ) V ∧
        coupledRisk (p.matrix ℝ * Y) (p.rounding μ) V = entrywiseVarianceFloor (p.matrix ℝ * Y)) ∧
      (ProductMean (p.matrix ℝ * Z) (p.rounding μ) W ∧
        coupledRisk (p.matrix ℝ * Z) (p.rounding μ) W = entrywiseVarianceFloor (p.matrix ℝ * Z)) := by
  let J : Matrix k (a ⊕ b) ℝ := Matrix.of fun t j ↦ j.elim (Y t) (Z t)
  have hJ : UnitEntries J := by
    intro t j
    cases j with
    | inl i => exact hy t i
    | inr i => exact hz t i
  obtain ⟨_, μ, _, H, _, _, _⟩ := independent_noClip_risk_attained J hJ
  let V : Rounding μ Y := ⟨fun ω ↦ (H.code ω).submatrix id Sum.inl,
    fun ω t j ↦ H.adjacent ω t (.inl j), fun t j ↦ H.marginal t (.inl j)⟩
  let W : Rounding μ Z := ⟨fun ω ↦ (H.code ω).submatrix id Sum.inr,
    fun ω t j ↦ H.adjacent ω t (.inr j), fun t j ↦ H.marginal t (.inr j)⟩
  exact ⟨μ, V, W, p.attains hy V, p.attains hz W⟩

end SharedAxes
