module

public import KVReads.Halfspace.Coefficient

/-!
# Register costs of one occupied bin

The Taylor evaluator already returns a schoolbook charge. Here the same
integer pair supplies the final division. Squaring charges each intermediate
product and shift at the operand widths reached by the actual loop.
-/

@[expose] public section

namespace KVReads.Halfspace.Coefficient

open SharedMarks.ChargedExp

def downCost (s : Accumulator) (b : ℕ) : ℕ :=
  s.bitWork + schoolbook s.numerator.natAbs (2^b) +
    schoolbook (s.numerator.natAbs * 2^b) s.denominator

/-- At most w Taylor factors of width at most 2w each. -/
def taylorCap (w : ℕ) : ℕ :=
  (5*w+2) * ((2*w+1)*w+2*w+2)^2

private theorem taylor_inputs {j b w : ℕ} (h : b+1 ≤ w) (hj : j ≤ 2^b) :
    (-(j:ℤ)).natAbs ≤ 2^(2*w) ∧ 2^b * oddDegree b ≤ 2^(2*w) := by
  have hn : oddDegree b ≤ w := (oddDegree_bounds b).2.trans h
  constructor
  · simp only [Int.natAbs_neg, Int.natAbs_natCast]
    exact hj.trans (Nat.pow_le_pow_right (by decide) (by omega))
  · rw [two_mul, pow_add]
    exact Nat.mul_le_mul (Nat.pow_le_pow_right (by decide) (by omega))
      (hn.trans Nat.lt_two_pow_self.le)

theorem downCost_le {j b w : ℕ} (h : b+1 ≤ w) (hj : j ≤ 2^b) :
    downCost (polynomial j b) b ≤ taylorCap w := by
  obtain ⟨ha, hf⟩ := taylor_inputs h hj
  let n := oddDegree b
  let W := (2*w+1)*w+2*w
  have hn : n ≤ w := (oddDegree_bounds b).2.trans h
  have he : (2*w+1)*n ≤ (2*w+1)*w := Nat.mul_le_mul_left _ hn
  have hw := evaluate_work _ _ _ _ (by positivity) ha hf
  have hw' : (polynomial j b).bitWork ≤ 5*w*(W+2)^2 :=
    hw.trans (Nat.mul_le_mul (Nat.mul_le_mul_left _ hn)
      (Nat.pow_le_pow_left (Nat.add_le_add (Nat.add_le_add he le_rfl) le_rfl) _))
  have hreg : RegistersFit (polynomial j b) ((2*w+1)*n) :=
    evaluate_registers _ _ _ _ ha hf _ le_rfl
  obtain ⟨_, hd, hz⟩ := hreg
  have h₁ : 2^((2*w+1)*n) ≤ 2^W := Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
  have h₂ : 2^b ≤ 2^W := Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
  have h₃ : (polynomial j b).numerator.natAbs * 2^b ≤ 2^W := by
    refine (Nat.mul_le_mul_right _ hz).trans ?_
    rw [← pow_add]
    exact Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
  have hm := schoolbook_le (hz.trans h₁) h₂
  have hdiv := schoolbook_le h₃ (hd.trans h₁)
  unfold downCost taylorCap
  change _ ≤ (5*w+2)*(W+2)^2
  rw [add_mul]
  omega

def squareRun (x b : ℕ) : ℕ → ℕ × ℕ
  | 0 => (x, 0)
  | k+1 =>
    let r := squareRun x b k
    (r.1^2 / 2^b, r.2 + schoolbook r.1 r.1 + schoolbook (r.1^2) (2^b))

theorem squareRun_result (x b k : ℕ) : (squareRun x b k).1 = squares x b k := by
  induction k with
  | zero => rfl
  | succ k ih => simp only [squareRun, squares, ih]

theorem squareRun_work {x b : ℕ} (hx : x ≤ 2^b) (k : ℕ) :
    (squareRun x b k).1 ≤ 2^b ∧
    (squareRun x b k).2 ≤ k * (2*(2*b+2)^2) := by
  induction k with
  | zero => exact ⟨hx, Nat.zero_le _⟩
  | succ k ih =>
    have h : 2^b ≤ 2^(2*b) := Nat.pow_le_pow_right (by decide) (by omega)
    have hz : (squareRun x b k).1^2 ≤ 2^(2*b) := by
      rw [sq, two_mul, pow_add]; exact Nat.mul_le_mul ih.1 ih.1
    have hm := schoolbook_le (ih.1.trans h) (ih.1.trans h)
    have hd := schoolbook_le hz h
    rw [Nat.succ_mul k, squareRun]
    refine ⟨?_, by omega⟩
    change (squareRun x b k).1^2 / 2^b ≤ 2^b
    rw [two_mul, pow_add] at hz
    exact (Nat.div_le_div_right hz).trans (by rw [Nat.mul_div_cancel _ (by positivity)])

theorem initial_le {a p : ℕ} (ha : a < 12*p*dotUnit) :
    initial a p ≤ 2^bits p := by
  have h := (initial_bounds ha).1.trans
    (Real.exp_le_one_iff.mpr (neg_nonpos.mpr (by have := scale_pos; positivity)))
  rw [div_le_one (by positivity)] at h
  exact_mod_cast h

end KVReads.Halfspace.Coefficient
