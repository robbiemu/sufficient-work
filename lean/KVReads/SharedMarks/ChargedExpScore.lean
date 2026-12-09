module

public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Data.Nat.Size
public import Mathlib.Tactic

/-! Directed dyadic approximations of a shifted score c/√d. The integer index
stores the lower end of a dyadic bisection interval for 1/√d. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedExp

structure Dyadic where
  numerator : ℤ
  fractionalBits : ℕ
  deriving DecidableEq, Repr

def Dyadic.value (x : Dyadic) : ℚ := (x.numerator : ℚ) / 2^x.fractionalBits

noncomputable def score (c : Dyadic) (d : ℕ) : ℝ := (c.value : ℝ) / Real.sqrt d

/-- One exact quadratic comparison at each refinement. All candidate endpoints
are represented by numerators on the current power-of-two grid. -/
def inverseIndex (d : ℕ) : ℕ → ℕ
  | 0 => 0
  | p+1 =>
    let a := inverseIndex d p
    let m := 2*a+1
    if d*m^2 ≤ (2^(p+1))^2 then m else 2*a

theorem inverseIndex_brackets (d : ℕ) (hd : 0 < d) (p : ℕ) :
    d*(inverseIndex d p)^2 ≤ (2^p)^2 ∧ (2^p)^2 ≤ d*(inverseIndex d p+1)^2 := by
  induction p with
  | zero => simpa [inverseIndex] using Nat.one_le_iff_ne_zero.mpr hd.ne'
  | succ p ih =>
    let a := inverseIndex d p
    change d*a^2 ≤ (2^p)^2 ∧ (2^p)^2 ≤ d*(a+1)^2 at ih
    change d*(if d*(2*a+1)^2 ≤ (2^(p+1))^2 then 2*a+1 else 2*a)^2 ≤ _ ∧
      _ ≤ d*((if d*(2*a+1)^2 ≤ (2^(p+1))^2 then 2*a+1 else 2*a)+1)^2
    split
    · rename_i h
      refine ⟨h, ?_⟩
      rw [pow_succ (2:ℕ) p]
      nlinarith only [ih.2]
    · rename_i h
      refine ⟨?_, Nat.le_of_lt (Nat.lt_of_not_ge h)⟩
      rw [pow_succ (2:ℕ) p]
      nlinarith only [ih.1]

theorem inverseIndex_size (d p : ℕ) : inverseIndex d p < 2^p := by
  induction p with
  | zero => simp [inverseIndex]
  | succ p ih =>
    simp only [inverseIndex, pow_succ]
    split <;> omega

theorem inverseIndex_real (d p : ℕ) (hd : 0 < d) :
    (inverseIndex d p : ℝ)/2^p ≤ 1/Real.sqrt d ∧
      1/Real.sqrt d ≤ ((inverseIndex d p : ℝ)+1)/2^p := by
  have h := inverseIndex_brackets d hd p
  have hs : 0 < Real.sqrt (d:ℝ) := Real.sqrt_pos.mpr (by exact_mod_cast hd)
  have hs2 : Real.sqrt (d:ℝ)^2 = d := Real.sq_sqrt (by positivity)
  have hh1 : ((inverseIndex d p : ℝ) * Real.sqrt d)^2 ≤ ((2:ℝ)^p)^2 := by
    rw [mul_pow, hs2, mul_comm]
    exact_mod_cast h.1
  have hh2 : ((2:ℝ)^p)^2 ≤ (((inverseIndex d p : ℝ)+1)*Real.sqrt d)^2 := by
    rw [mul_pow, hs2, mul_comm]
    exact_mod_cast h.2
  have hl := (sq_le_sq₀ (by positivity) (by positivity)).mp hh1
  have hu := (sq_le_sq₀ (by positivity) (by positivity)).mp hh2
  rw [div_le_div_iff₀ (by positivity) hs, div_le_div_iff₀ hs (by positivity)]
  simpa only [one_mul] using And.intro hl hu

def midpoint (c : Dyadic) (d p : ℕ) : Dyadic :=
  ⟨c.numerator * (2*(inverseIndex d p:ℤ)+1), c.fractionalBits+p+1⟩

theorem midpoint_real (c : Dyadic) (d p : ℕ) :
    ((midpoint c d p).value : ℝ) =
    (c.value : ℝ) * ((2*(inverseIndex d p : ℝ)+1) / (2^(p+1))) := by
  simp [midpoint, Dyadic.value, pow_add]
  ring

theorem midpoint_error (c : Dyadic) (d p : ℕ) (hd : 0 < d) :
    |((midpoint c d p).value : ℝ) - score c d| ≤ |(c.value : ℝ)| / 2^(p+1) := by
  have hb := inverseIndex_real d p hd
  let a : ℝ := inverseIndex d p
  let B : ℝ := 2^p
  have hB : 0 < B := by dsimp [B]; positivity
  have hlo : a ≤ (1/Real.sqrt d)*B := (div_le_iff₀ hB).mp hb.1
  have hhi : (1/Real.sqrt d)*B ≤ a+1 := (le_div_iff₀ hB).mp hb.2
  have hm : |(2*a+1)/(B*2) - 1/Real.sqrt d| ≤ 1/(B*2) := by
    have hp : 0 < B*2 := by positivity
    have he : (2*a+1)/(B*2) - 1/Real.sqrt d =
        ((2*a+1) - (1/Real.sqrt d)*(B*2))/(B*2) := by
      rw [sub_div, mul_div_cancel_right₀ _ hp.ne']
    rw [he, abs_div, abs_of_pos hp]
    apply div_le_div_of_nonneg_right _ hp.le
    apply abs_le.mpr
    constructor <;> nlinarith only [hlo, hhi]
  rw [midpoint_real, score, div_eq_mul_one_div (c.value : ℝ), ← mul_sub, abs_mul, pow_succ]
  exact (mul_le_mul_of_nonneg_left hm (abs_nonneg _)).trans_eq (by dsimp [B]; ring)

def inputWidth (c : Dyadic) : ℕ := c.numerator.natAbs.size

theorem abs_value_le_inputWidth (c : Dyadic) : |(c.value : ℝ)| ≤ 2^inputWidth c := by
  have hn : c.numerator.natAbs < 2^inputWidth c := Nat.lt_size_self _
  have hi : |c.numerator| ≤ (2:ℤ)^inputWidth c := by
    rw [← Int.natCast_natAbs]; exact_mod_cast hn.le
  have h : |(c.numerator : ℝ)| ≤ 2^inputWidth c := by exact_mod_cast hi
  have hd : (1:ℝ) ≤ 2^c.fractionalBits := one_le_pow₀ (by norm_num)
  simp only [Dyadic.value, Rat.cast_div, Rat.cast_intCast, Rat.cast_pow, Rat.cast_ofNat, abs_div,
    abs_of_nonneg (by positivity : (0:ℝ) ≤ 2^c.fractionalBits)]
  exact (div_le_self (abs_nonneg _) hd).trans h

def precision (c : Dyadic) (C r : ℕ) := r+2*C+3+inputWidth c

theorem midpoint_precision (c : Dyadic) (d C r : ℕ) (hd : 0 < d) :
    |((midpoint c d (precision c C r)).value : ℝ) - score c d| ≤ 1/2^(r+2*C+3) := by
  refine (midpoint_error c d _ hd).trans ?_
  have h := abs_value_le_inputWidth c
  rw [precision, pow_add, pow_one, pow_add _ _ (inputWidth c)]
  apply (div_le_iff₀ (by positivity)).mpr
  have he : (1:ℝ)/2^(r+2*C+3) * (2^(r+2*C+3)*2^inputWidth c*2) = 2^inputWidth c * 2 := by
    field_simp
  rw [he]
  linarith [abs_nonneg (c.value : ℝ)]

end KVReads.SharedMarks.ChargedExp
