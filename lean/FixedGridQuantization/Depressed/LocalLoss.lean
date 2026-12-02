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

end FixedGridQuantization.Depressed
