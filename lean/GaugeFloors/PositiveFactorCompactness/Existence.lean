module

public import GaugeFloors.PositiveFactorCompactness
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Every strictly positive target has a positive factorization near the identity. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors

open FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

theorem exists_positive_factors (K : Matrix n n ℝ) (hK : Above K 0) :
    ∃ X Y : Matrix n n ℝ, X * Y = K ∧ Above X 0 ∧ Above Y 0 := by
  let k : ℝ := Fintype.card n
  let J : Matrix n n ℝ := Matrix.of fun _ _ ↦ 1
  let col (j : n) := ∑ i, K i j
  have hcol (j : n) : 0 < col j :=
    Finset.sum_pos (fun i _ ↦ hK i j) Finset.univ_nonempty
  let ratio (p : n × n) := K p.1 p.2 / col p.2
  obtain ⟨p, hp⟩ := Finite.exists_min ratio
  let ε := ratio p / 2
  have hp_pos : 0 < ratio p := div_pos (hK p.1 p.2) (hcol p.2)
  have hε : 0 < ε := by dsimp [ε]; positivity
  have hsmall (i j : n) : ε * col j < K i j := by
    apply (lt_div_iff₀ (hcol j)).mp
    have hlt : ε < ratio p := by dsimp [ε]; linarith
    exact hlt.trans_le (hp (i,j))
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  let c := ε / (1 + k * ε)
  have hden : 0 < 1 + k * ε := by positivity
  have hc : c ≤ ε := by
    apply (div_le_iff₀ hden).2
    nlinarith [mul_nonneg hk.le (sq_nonneg ε)]
  have hJ : J * J = k • J := by
    ext i j
    simp [J, k, Matrix.mul_apply]
  let X : Matrix n n ℝ := 1 + ε • J
  let B : Matrix n n ℝ := 1 - c • J
  have hInv : X * B = 1 := by
    have hscalar : c + ε * (c * k) = ε := by
      dsimp [c]
      field_simp [hden.ne']
    change (1 + ε • J) * (1 - c • J) = _
    simp only [Matrix.add_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one,
      Matrix.smul_mul, Matrix.mul_smul, hJ, smul_smul]
    ext i j
    simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    nlinarith [congrArg (fun x : ℝ ↦ x * J i j) hscalar]
  refine ⟨X, B * K, by rw [← Matrix.mul_assoc, hInv, Matrix.one_mul], ?_, ?_⟩
  · intro i j
    change 0 < (1 + ε • J : Matrix n n ℝ) i j
    by_cases h : i = j <;> simp [J, Matrix.add_apply, h] <;> linarith
  · intro i j
    change 0 < ((1 - c • J) * K) i j
    simp only [Matrix.sub_mul, Matrix.one_mul, Matrix.smul_mul, Matrix.sub_apply, Matrix.smul_apply,
      smul_eq_mul]
    have hentry : (J * K) i j = col j := by simp [J, col, Matrix.mul_apply]
    rw [hentry]
    exact sub_pos.mpr ((mul_le_mul_of_nonneg_right hc (hcol j).le).trans_lt (hsmall i j))

/-- The maximum positive channel floor exists for every strictly positive square target. -/
theorem greatest_floor_of_positive (K : Matrix n n ℝ) (hK : Above K 0) :
    ∃ floor : ℝ, 0 < floor ∧ IsGreatest {t | FeasiblePositiveFloor K t} floor := by
  obtain ⟨X, Y, hex, hX, hY⟩ := exists_positive_factors K hK
  let u (p : n × n × n) := X p.1 p.2.1 * Y p.2.1 p.2.2
  obtain ⟨r, hr⟩ := Finite.exists_min u
  have hp : 0 < u r := mul_pos (hX _ _) (hY _ _)
  exact greatest_positive_floor K r.1 hp ⟨X, Y, hex, hX, hY, fun i j l ↦ hr (i,j,l)⟩

end GaugeFloors
