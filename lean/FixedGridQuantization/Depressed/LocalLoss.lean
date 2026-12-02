module

public import FixedGridQuantization.Depressed.LocalCells
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

omit [Nonempty n] in
theorem loss_expansion (K Z : Matrix n n ℝ) {δ ε : ℝ}
    (hK : K = twoLevel (-δ) ((Fintype.card n : ℝ)-ε)) :
    let k : ℝ := Fintype.card n
    let D (i j : n) := k-Z i j
    matrixLoss K Z - matrixLoss K (allMaximum n) =
      matrixLoss (allMaximum n) Z - 2*δ*(∑ i, D i i) - 2*ε*(∑ i, ∑ j, D i j) := by
  let k : ℝ := Fintype.card n
  let D (i j : n) := k-Z i j
  let I (i j : n) : ℝ := if i=j then 1 else 0
  have he (i j : n) : (K i j-Z i j)^2-(K i j-k)^2 =
      (D i j)^2-2*δ*(I i j*D i j)-2*ε*D i j := by
    rw [hK]
    change ((-δ)*(1 : Matrix n n ℝ) i j + (k-ε)*1-Z i j)^2 -
      ((-δ)*(1 : Matrix n n ℝ) i j + (k-ε)*1-k)^2 = _
    dsimp only [D,I,Matrix.one_apply]
    ring
  have hId (i : n) : ∑ j, I i j*D i j = D i i := by simp [I,ite_mul]
  simp only [matrixLoss, allMaximum, Matrix.of_apply]
  rw [← Finset.sum_sub_distrib]
  calc
    _ = ∑ i, ∑ j, (D i j^2 -2*δ*(I i j*D i j)-2*ε*D i j) := by
      refine Finset.sum_congr rfl fun i _ ↦ ?_
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ ↦ he i j
    _ = _ := by
      change _ = (∑ i, ∑ j, D i j^2)-2*δ*(∑ i,D i i)-2*ε*(∑ i, ∑ j, D i j)
      simp_rw [Finset.sum_sub_distrib,← Finset.mul_sum,hId]

omit [Nonempty n] in
theorem localTarget_maximum_loss :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    matrixLoss (localTarget (n := n)) (allMaximum n) = k*δ^2+2*k*δ*ε+k^2*ε^2 := by
  let k : ℝ := Fintype.card n
  let δ := k/4+1/6
  let ε := 1/(100*k^2)
  have he (i j : n) : (localTarget i j-allMaximum n i j)^2 =
      ε^2 + (if i=j then δ^2+2*δ*ε else 0) := by
    change ((-δ)*(1 : Matrix n n ℝ) i j+(k-ε)*1-k)^2=_
    by_cases h : i=j <;> simp [Matrix.one_apply,h]
    ring
  simp only [matrixLoss,he,Finset.sum_add_distrib, Finset.sum_const,Finset.card_univ,nsmul_eq_mul]
  simp only [Finset.sum_ite_eq,Finset.mem_univ,ite_true,Finset.sum_const,Finset.card_univ,nsmul_eq_mul]
  change k*(k*ε^2)+k*(δ^2+2*δ*ε) = _
  ring

omit [Nonempty n] in
theorem localTarget_columnDrop_loss (p : n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    matrixLoss localTarget (columnDrop p) =
      matrixLoss (localTarget (n := n)) (allMaximum n) + k - 2*δ-2*k*ε := by
  let k : ℝ := Fintype.card n
  let δ := k/4+1/6
  let ε := 1/(100*k^2)
  have hb := loss_expansion (localTarget (n := n)) (columnDrop p) (δ := δ) (ε := ε) rfl
  have he (i j : n) : k-columnDrop p i j = if j=p then 1 else 0 := by
    change k-(k-_) = _
    ring
  have hE : matrixLoss (allMaximum n) (columnDrop p) = k := by
    change (∑ i, ∑ j, (k-columnDrop p i j)^2) = k
    simp [he,ite_pow,k]
  change _ = matrixLoss (allMaximum n) (columnDrop p) - 2*δ*(∑ i, (k-columnDrop p i i))
    - 2*ε*(∑ i, ∑ j, (k-columnDrop p i j)) at hb
  rw [hE] at hb
  simp only [he,Finset.sum_ite_eq',Finset.mem_univ,ite_true,Finset.sum_const,
    Finset.card_univ,nsmul_eq_mul,mul_one] at hb
  change _ = matrixLoss localTarget (allMaximum n)+k-2*δ-2*k*ε
  linarith only [hb]

/-- The all-maximum symbol is the unique alphabet minimizer at Kε. -/
theorem localTarget_unique_nearest (hsize : 3 ≤ Fintype.card n) (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) (hne : Z ≠ allMaximum n) :
    matrixLoss localTarget (allMaximum n) < matrixLoss localTarget Z := by
  let k : ℝ := Fintype.card n
  let δ := k/4+1/6
  let ε := 1/(100*k^2)
  let E := matrixLoss (allMaximum n) Z
  let S := ∑ i, ∑ j, (k-Z i j)
  let T := ∑ i, (k-Z i i)
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have htr : 3/4*k*T ≤ E := ternary_product_alphabet_inequality Z hZ
  obtain ⟨U,V,hU,hV,hUV⟩ := hZ
  have hE : k ≤ E := by
    dsimp [E]; rw [← hUV]
    exact productDeficit_count U V hU hV (fun h ↦ hne (hUV.symm.trans h))
  have hmass : S ≤ E := by
    dsimp [S,E]; rw [← hUV]
    exact Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ productDeficit_le_sq U V hU hV i j
  have hT : 0 ≤ T := by
    apply Finset.sum_nonneg
    intro i _
    dsimp [k]
    rw [← hUV,productDeficit_eq_sum]
    exact Finset.sum_nonneg fun j _ ↦ ternaryDeficit_nonneg _ _ (fun l ↦ hU l j) (hV j) i i
  have hδ : 2*δ ≤ 5/8*k := by dsimp [δ]; linarith
  have hε : 2*ε ≤ 1/100 := by
    dsimp [ε]
    rw [← mul_div_assoc]
    apply (div_le_iff₀ (by positivity)).mpr
    nlinarith [mul_self_le_mul_self (by norm_num : (0:ℝ) ≤ 3) hk]
  have hεpos : 0 ≤ 2*ε := by dsimp [ε]; positivity
  have hD : 2*δ*T ≤ 5/6*E := by
    linarith only [mul_le_mul_of_nonneg_right hδ hT, htr]
  have hS : 2*ε*S ≤ (1/100)*E :=
    (mul_le_mul_of_nonneg_left hmass hεpos).trans (mul_le_mul_of_nonneg_right hε (by linarith))
  have hb := loss_expansion localTarget Z (δ := δ) (ε := ε) rfl
  change _ = E-2*δ*T-2*ε*S at hb
  linarith only [hb,hE,hk,hD,hS]

theorem localTarget_alphabet_isLeast (hsize : 3 ≤ Fintype.card n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    IsLeast {x : ℝ | ∃ Z : Matrix n n ℝ, ProductAlphabet (k := n) Z ∧ matrixLoss localTarget Z=x}
      (k*δ^2+2*k*δ*ε+k^2*ε^2) := by
  dsimp only
  rw [← localTarget_maximum_loss (n := n)]
  refine ⟨⟨_,allMaximum_inAlphabet,rfl⟩,?_⟩
  rintro _ ⟨Z,hZ,rfl⟩
  by_cases h : Z=allMaximum n
  · rw [h]
  · exact (localTarget_unique_nearest hsize Z hZ h).le

end FixedGridQuantization.Depressed
