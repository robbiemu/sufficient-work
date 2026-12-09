module

public import KVReads.SharedMarks.ChargedExp

/-! Bit bounds for the actual common-denominator integer registers and their
schoolbook charges. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedExp

def RegistersFit (s : Accumulator) (b : ℕ) : Prop :=
  s.power.natAbs ≤ 2^b ∧ s.denominator ≤ 2^b ∧ s.numerator.natAbs ≤ 2^b

theorem schoolbook_le {x y b : ℕ} (hx : x ≤ 2^b) (hy : y ≤ 2^b) :
    schoolbook x y ≤ (b+2)^2 := by
  have h : 2^b < 2^(b+1) := by
    rw [pow_succ]
    have hb : 0 < 2^b := by positivity
    omega
  have h1 := Nat.size_le.mpr (hx.trans_lt h)
  have h2 := Nat.size_le.mpr (hy.trans_lt h)
  change (max x.size y.size + 1)^2 ≤ _
  exact Nat.pow_le_pow_left (by omega) 2

private theorem factor_le {b k n B : ℕ} (hk : k ≤ n) (hf : b*n ≤ 2^B) : b*k ≤ 2^B :=
  (Nat.mul_le_mul_left b hk).trans hf

theorem evaluate_registers (a : ℤ) (b n B : ℕ) (ha : a.natAbs ≤ 2^B)
    (hf : b*n ≤ 2^B) (k : ℕ) (hk : k ≤ n) :
    RegistersFit (evaluate a b k) ((B+1)*k) := by
  induction k with
  | zero => simp [evaluate, RegistersFit]
  | succ k ih =>
    obtain ⟨hp, hd, hs⟩ := ih (by omega)
    have hfactor := factor_le hk hf
    let T := 2^((B+1)*k)
    let U := 2^B
    have hp' : ((evaluate a b k).power*a).natAbs ≤ T*U := by
      rw [Int.natAbs_mul]; exact Nat.mul_le_mul hp ha
    have hd' := Nat.mul_le_mul hd hfactor
    have hs' : ((evaluate a b k).numerator*(b*(k+1):ℕ)).natAbs ≤ T*U := by
      rw [Int.natAbs_mul, Int.natAbs_natCast]; exact Nat.mul_le_mul hs hfactor
    have hsum := (Int.natAbs_add_le _ _).trans (Nat.add_le_add hs' hp')
    have he : 2^((B+1)*(k+1)) = T*U*2 := by
      dsimp [T,U]
      rw [Nat.mul_succ, pow_add, pow_succ 2 B]
      ring
    change ((evaluate a b k).power*a).natAbs ≤ _ ∧
      (evaluate a b k).denominator*(b*(k+1)) ≤ _ ∧
      ((evaluate a b k).numerator*(b*(k+1):ℕ)+(evaluate a b k).power*a).natAbs ≤ _
    change (evaluate a b k).denominator*(b*(k+1)) ≤ T*U at hd'
    rw [he]
    omega

theorem evaluate_work (a : ℤ) (b n B : ℕ) (hb : 0 < b) (ha : a.natAbs ≤ 2^B)
    (hf : b*n ≤ 2^B) :
    (evaluate a b n).bitWork ≤ 5*n*((B+1)*n+B+2)^2 := by
  let W := (B+1)*n+B
  suffices ∀ k ≤ n, (evaluate a b k).bitWork ≤ 5*k*(W+2)^2 by exact this n le_rfl
  intro k
  induction k with
  | zero => simp [evaluate]
  | succ k ih =>
    intro hk
    have hk0 : k ≤ n := by omega
    have hprev := ih hk0
    obtain ⟨hp, hd, hs⟩ := evaluate_registers a b n B ha hf k hk0
    have hU : 2^B ≤ 2^W := Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
    have hT : 2^((B+1)*k) ≤ 2^W := Nat.pow_le_pow_right (by decide) (by
      dsimp [W]; have := Nat.mul_le_mul_left (B+1) hk0; omega)
    have hTU : 2^((B+1)*k) * 2^B ≤ 2^W := by
      rw [← pow_add]
      exact Nat.pow_le_pow_right (by decide) (Nat.add_le_add_right (Nat.mul_le_mul_left _ hk0) _)
    have hf' := factor_le hk hf
    have hP : ((evaluate a b k).power*a).natAbs ≤ 2^W := by
      rw [Int.natAbs_mul]; exact (Nat.mul_le_mul hp ha).trans hTU
    have hS : ((evaluate a b k).numerator*(b*(k+1):ℕ)).natAbs ≤ 2^W := by
      rw [Int.natAbs_mul, Int.natAbs_natCast]; exact (Nat.mul_le_mul hs hf').trans hTU
    have hbw : b ≤ 2^W := (Nat.le_mul_of_pos_right b (by omega : 0 < k+1)).trans (hf'.trans hU)
    have hkw : k+1 ≤ 2^W := (Nat.le_mul_of_pos_left (k+1) hb).trans (hf'.trans hU)
    have h1 := schoolbook_le hbw hkw
    have h2 := schoolbook_le (hp.trans hT) (ha.trans hU)
    have h3 := schoolbook_le (hd.trans hT) (hf'.trans hU)
    have h4 := schoolbook_le (hs.trans hT) (hf'.trans hU)
    have h5 := schoolbook_le hS hP
    change (evaluate a b k).bitWork + _ + _ + _ + _ + _ ≤ _
    nlinarith only [hprev, h1, h2, h3, h4, h5]

/-- Width of each Taylor factor, including the index in the factorial. -/
def factorBits (x : Dyadic) (n : ℕ) : ℕ := max x.numerator.natAbs.size (x.fractionalBits+n.size)

theorem dyadic_evaluate_work (x : Dyadic) (n : ℕ) :
    (evaluate x.numerator (2^x.fractionalBits) n).bitWork ≤
      5*n*((factorBits x n+1)*n+factorBits x n+2)^2 := by
  apply evaluate_work _ _ _ _ (by positivity)
  · exact (Nat.lt_size_self _).le.trans (Nat.pow_le_pow_right (by decide) (le_max_left ..))
  · calc
      _ ≤ 2^x.fractionalBits * 2^n.size := Nat.mul_le_mul_left _ (Nat.lt_size_self _).le
      _ = 2^(x.fractionalBits+n.size) := (pow_add ..).symm
      _ ≤ _ := Nat.pow_le_pow_right (by decide) (le_max_right ..)

private theorem midpoint_numerator_size (c : Dyadic) (d p : ℕ) :
    (midpoint c d p).numerator.natAbs.size ≤ inputWidth c+p+1 := by
  apply Nat.size_le.mpr
  have hh := inverseIndex_size d p
  have ha : (2*(inverseIndex d p : ℤ)+1).natAbs < 2^(p+1) := by
    rw [show 2*(inverseIndex d p : ℤ)+1 = ((2*inverseIndex d p+1:ℕ):ℤ) by norm_cast,
      Int.natAbs_natCast, pow_succ]
    omega
  have hmul := Nat.mul_lt_mul_of_lt_of_le (Nat.lt_size_self c.numerator.natAbs) ha.le
    (show 0 < 2^(p+1) by positivity)
  change (c.numerator*(2*(inverseIndex d p : ℤ)+1)).natAbs < _
  rw [Int.natAbs_mul, Nat.add_assoc, pow_add]
  exact hmul

/-- Every operand of the Taylor pass has O(m(p+log(m+1))) bits for a fixed
input format. The displayed factor-width bound uses the actual exponent precision. -/
theorem midpoint_factorBits (c : Dyadic) (d p n : ℕ) :
    factorBits (midpoint c d p) n ≤ inputWidth c + c.fractionalBits + p + n.size + 1 := by
  apply max_le
  · exact (midpoint_numerator_size c d p).trans (by omega)
  · dsimp [midpoint]; omega

theorem polynomial_work (c : Dyadic) (d C r : ℕ) :
    let n := degree C r
    let B := inputWidth c+c.fractionalBits+precision c C r+n.size+1
    (polynomial c d C r).bitWork ≤ 5*n*((B+1)*n+B+2)^2 := by
  dsimp only
  apply (dyadic_evaluate_work (midpoint c d (precision c C r)) (degree C r)).trans
  gcongr <;> apply midpoint_factorBits


/-- Integer operations in one square-root refinement. The power-of-two grid
point is constructed by placing a bit at position j, charged j+1 bits. -/
def inverseStepCost (d j a : ℕ) : ℕ :=
  let z := 2^j
  let m := 2*a+1
  j+1 + schoolbook 2 a + schoolbook (2*a) 1 + schoolbook m m +
    schoolbook d (m*m) + schoolbook z z + schoolbook (d*(m*m)) (z*z)

def inverseRun (d : ℕ) : ℕ → ℕ × ℕ
  | 0 => (0,0)
  | k+1 =>
    let (a, cost) := inverseRun d k
    let m := 2*a+1
    let z := 2^(k+1)
    (if d*(m*m) ≤ z*z then m else 2*a, cost+inverseStepCost d (k+1) a)

theorem inverseRun_value (d p : ℕ) : (inverseRun d p).1 = inverseIndex d p := by
  induction p with
  | zero => rfl
  | succ p ih => simp only [inverseRun, inverseIndex, ih, pow_two]

theorem inverseRun_work (d p : ℕ) : (inverseRun d p).2 ≤ 7*p*(d.size+2*p+4)^2 := by
  let W := d.size+2*p+2
  suffices ∀ k ≤ p, (inverseRun d k).2 ≤ 7*k*(W+2)^2 by exact this p le_rfl
  intro k
  induction k with
  | zero => simp [inverseRun]
  | succ k ih =>
    intro hk
    let a := (inverseRun d k).1
    have ha0 : a < 2^k := by dsimp [a]; rw [inverseRun_value]; exact inverseIndex_size d k
    have hpa : 2*a+1 ≤ 2^(k+1) := by rw [pow_succ]; omega
    have hz : 2^(k+1) ≤ 2^p := Nat.pow_le_pow_right (by decide) hk
    have h1 : p ≤ W := by dsimp [W]; omega
    have h2 : 2*p ≤ W := by dsimp [W]; omega
    have hw := Nat.pow_le_pow_right (n:=2) (by decide) h1
    have hw2 := Nat.pow_le_pow_right (n:=2) (by decide) h2
    have hd : d ≤ 2^d.size := (Nat.lt_size_self _).le
    have hdw : d ≤ 2^W := hd.trans (Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega))
    have hm := hpa.trans hz
    have hsq : (2*a+1)*(2*a+1) ≤ 2^(2*p) := by
      rw [two_mul p, pow_add 2 p p]; exact Nat.mul_le_mul hm hm
    have hzsq : 2^(k+1)*2^(k+1) ≤ 2^(2*p) := by
      rw [two_mul p, pow_add 2 p p]; exact Nat.mul_le_mul hz hz
    have hprod : d*((2*a+1)*(2*a+1)) ≤ 2^W := by
      apply (Nat.mul_le_mul hd hsq).trans
      rw [← pow_add]
      exact Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
    have htwo : 2 ≤ 2^W := by
      calc 2 = 2^1 := by decide
           _ ≤ _ := Nat.pow_le_pow_right (by decide) (by dsimp [W]; omega)
    have hmw := hm.trans hw
    have hzW := hz.trans hw
    have hA := schoolbook_le htwo (show a ≤ 2^W by omega)
    have hB := schoolbook_le (show 2*a ≤ 2^W by omega) ((by omega : 1 ≤ 2^W))
    have hC := schoolbook_le hmw hmw
    have hD := schoolbook_le hdw (hsq.trans hw2)
    have hE := schoolbook_le hzW hzW
    have hF := schoolbook_le hprod (hzsq.trans hw2)
    have hG : k+1+1 ≤ (W+2)^2 := (by omega : k+1+1 ≤ W+2).trans (Nat.le_self_pow (by decide) _)
    have hprev := ih (by omega)
    change (inverseRun d k).2 + (k+1+1+schoolbook 2 a + schoolbook (2*a) 1+
      schoolbook (2*a+1) (2*a+1)+schoolbook d ((2*a+1)*(2*a+1))+
      schoolbook (2^(k+1)) (2^(k+1))+schoolbook (d*((2*a+1)*(2*a+1))) (2^(k+1)*2^(k+1))) ≤ _
    nlinarith only [hprev,hA,hB,hC,hD,hE,hF,hG]

/-- Charge of the final signed numerator scaling, both divisions, and both
endpoint offsets. Negation costs at most the bit length of its operand. -/
def outputWork (s : Accumulator) (r : ℕ) : ℕ :=
  let z := (2:ℤ)^(r+3)
  let t := s.numerator*z
  let den := (s.denominator : ℤ)
  r+4 + schoolbook s.numerator.natAbs z.natAbs + 2*schoolbook t.natAbs s.denominator +
    schoolbook (t/den).natAbs 2 + schoolbook ((-t)/den).natAbs 2 + 2*(t.natAbs.size+1)

private theorem abs_div_le (x y : ℤ) : (x/y).natAbs ≤ x.natAbs := by
  have h := Int.abs_ediv_le_abs x y
  rwa [← Int.natCast_natAbs, ← Int.natCast_natAbs, Int.ofNat_le] at h

theorem outputWork_bound (s : Accumulator) (r W : ℕ) (hs : RegistersFit s W) :
    outputWork s r ≤ 8*(W+r+5)^2 := by
  let b := W+r+3
  let z := (2:ℤ)^(r+3)
  let t := s.numerator*z
  let den := (s.denominator:ℤ)
  have hz : z.natAbs = 2^(r+3) := by simp [z, Int.natAbs_pow]
  have ht : t.natAbs ≤ 2^b := by
    rw [show t.natAbs = s.numerator.natAbs*z.natAbs by exact Int.natAbs_mul .., hz]
    dsimp [b]
    rw [Nat.add_assoc, pow_add 2 W (r+3)]; exact Nat.mul_le_mul_right _ hs.2.2
  have hn : 2^W ≤ 2^b := Nat.pow_le_pow_right (by decide) (by dsimp [b]; omega)
  have hzw : z.natAbs ≤ 2^b := by rw [hz]; apply Nat.pow_le_pow_right (by decide); dsimp [b]; omega
  have h2 : 2 ≤ 2^b := by
    calc 2 = 2^1 := by decide
         _ ≤ _ := Nat.pow_le_pow_right (by decide) (by dsimp [b]; omega)
  have ht' : t.natAbs.size ≤ b+1 := Nat.size_le.mpr (ht.trans_lt (by
    rw [pow_succ 2 b]; have h : 0 < 2^b := pow_pos (by decide) _; omega))
  have h1 := schoolbook_le (hs.2.2.trans hn) hzw
  have hD := schoolbook_le ht (hs.2.1.trans hn)
  have h3 := schoolbook_le ((abs_div_le t den).trans ht) h2
  have h4 := schoolbook_le ((abs_div_le (-t) den).trans (by simpa using ht)) h2
  have h5 : r+4 ≤ (b+2)^2 := (by dsimp [b]; omega : r+4 ≤ b+2).trans (Nat.le_self_pow (by decide) _)
  have h6 : t.natAbs.size+1 ≤ (b+2)^2 := (by omega : t.natAbs.size+1 ≤ b+2).trans (Nat.le_self_pow (by decide) _)
  change r+4+schoolbook s.numerator.natAbs z.natAbs+2*schoolbook t.natAbs s.denominator+
    schoolbook (t/den).natAbs 2+schoolbook ((-t)/den).natAbs 2+2*(t.natAbs.size+1) ≤ 8*(b+2)^2
  omega


theorem dyadic_evaluate_registers (x : Dyadic) (n : ℕ) :
    RegistersFit (evaluate x.numerator (2^x.fractionalBits) n) ((factorBits x n+1)*n) := by
  apply evaluate_registers x.numerator (2^x.fractionalBits) n (factorBits x n) _ _ n le_rfl
  · exact (Nat.lt_size_self _).le.trans (Nat.pow_le_pow_right (by decide) (le_max_left ..))
  · calc
      _ ≤ 2^x.fractionalBits * 2^n.size := Nat.mul_le_mul_left _ (Nat.lt_size_self _).le
      _ = 2^(x.fractionalBits+n.size) := (pow_add ..).symm
      _ ≤ _ := Nat.pow_le_pow_right (by decide) (le_max_right ..)

def setupWidth (c : Dyadic) (d C : ℕ) : ℕ := inputWidth c+c.fractionalBits+d.size+6*C+20

def midpointWork (c : Dyadic) (a : ℕ) : ℕ :=
  schoolbook 2 a + schoolbook (2*a) 1 + schoolbook c.numerator.natAbs (2*a+1)

/-- The first component executes the directed primitive. In addition to the
operand-dependent charges, pay a quadratic fixed-width allowance for index and
loop control at each bisection and Taylor iteration, and twenty such allowances
for precision, degree, numerator-width, dyadic scales and loop setup. -/
def enclosureRun (c : Dyadic) (d C r : ℕ) : Interval × ℕ :=
  let p := precision c C r
  let n := degree C r
  let (a, inverseCost) := inverseRun d p
  let x : Dyadic := ⟨c.numerator*(2*(a:ℤ)+1), c.fractionalBits+p+1⟩
  let state := evaluate x.numerator (2^x.fractionalBits) n
  (roundOut state r, inverseCost+midpointWork c a+state.bitWork+outputWork state r+
    (p+n+20)*(setupWidth c d C+r+2)^2)

theorem enclosureRun_value (c : Dyadic) (d C r : ℕ) :
    (enclosureRun c d C r).1 = enclosure c d C r := by
  simp only [enclosureRun, inverseRun_value, enclosure, polynomial, midpoint]

/-- Fifth-degree bound on the full traced primitive, with an explicit fixed-input
constant. The sharper register-width estimate retaining log(degree) is above. -/
theorem enclosureRun_work (c : Dyadic) (d C r : ℕ) :
    (enclosureRun c d C r).2 ≤ 640*(setupWidth c d C+r)^5 := by
  let p := precision c C r
  let n := degree C r
  let S := setupWidth c d C+r
  let x := midpoint c d p
  let B := factorBits x n
  have hs : 20 ≤ S := by dsimp [S, setupWidth]; omega
  have h1 : 1 ≤ S := by omega
  have hp : p+1 ≤ S := by dsimp [p, precision, S, setupWidth]; omega
  have hn : n ≤ S := by dsimp [n, degree, S, setupWidth]; omega
  have hr : r+5 ≤ S := by dsimp [S, setupWidth]; omega
  have hd : d.size ≤ S := by dsimp [S, setupWidth]; omega
  have hfmt : inputWidth c + c.fractionalBits ≤ S := by dsimp [S, setupWidth]; omega
  have hnsize : n.size ≤ n := Nat.size_le.mpr Nat.lt_two_pow_self
  have hb : B+1 ≤ 4*S := by
    have h := midpoint_factorBits c d p n
    change B ≤ _ at h
    omega
  have hregs : (B+1)*n ≤ 4*S^2 := by
    simpa only [pow_two, Nat.mul_assoc] using Nat.mul_le_mul hb hn
  let q := inverseIndex d p
  have ha0 : q < 2^p := inverseIndex_size d p
  have ha : 2*q+1 ≤ 2^S := (by rw [pow_succ]; omega : 2*q+1 ≤ 2^(p+1)).trans
    (Nat.pow_le_pow_right (by decide) hp)
  have ht : 2 ≤ 2^S := (show 2=2^1 by decide).le.trans (Nat.pow_le_pow_right (by decide) h1)
  have hnum : c.numerator.natAbs ≤ 2^S :=
    (Nat.lt_size_self _).le.trans (Nat.pow_le_pow_right (by decide) (show inputWidth c ≤ S by omega))
  have hm : midpointWork c q ≤ 3*(S+2)^2 := by
    have hA := schoolbook_le ht (show q ≤ 2^S by omega)
    have hB := schoolbook_le (show 2*q ≤ 2^S by omega) (show 1 ≤ 2^S by omega)
    have hC := schoolbook_le hnum ha
    dsimp [midpointWork]
    omega
  have hI := inverseRun_work d p
  have hT := dyadic_evaluate_work x n
  have hO := outputWork_bound (evaluate x.numerator (2^x.fractionalBits) n) r _ (dyadic_evaluate_registers x n)
  have hTwidth : (B+1)*n+B+2 ≤ 6*S^2 := by nlinarith only [hregs, hb, hs]
  have hOwidth : (B+1)*n+r+5 ≤ 6*S^2 := by nlinarith only [hregs, hr, hs]
  have h2 : S+2 ≤ 2*S := by omega
  have h4 : d.size+2*p+4 ≤ 4*S := by omega
  have h3 : p+n+20 ≤ 3*S := by omega
  simp only [enclosureRun, inverseRun_value]
  change (inverseRun d p).2 + midpointWork c q + (evaluate x.numerator (2^x.fractionalBits) n).bitWork +
    outputWork (evaluate x.numerator (2^x.fractionalBits) n) r + (p+n+20)*(S+2)^2 ≤ _
  calc
    _ ≤ 7*p*(d.size+2*p+4)^2 + 3*(S+2)^2 + 5*n*((B+1)*n+B+2)^2 +
          8*((B+1)*n+r+5)^2 + (p+n+20)*(S+2)^2 :=
      Nat.add_le_add_right (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add hI hm) hT) hO) _
    _ ≤ 7*S*(4*S)^2 + 3*(2*S)^2 + 5*S*(6*S^2)^2 + 8*(6*S^2)^2 + 3*S*(2*S)^2 := by
      gcongr; omega
    _ ≤ 640*S^5 := by
      have hsq := Nat.pow_le_pow_right (n:=S) (by omega) (by decide : 2 ≤ 5)
      have hcube := Nat.pow_le_pow_right (n:=S) (by omega) (by decide : 3 ≤ 5)
      have hfour := Nat.pow_le_pow_right (n:=S) (by omega) (by decide : 4 ≤ 5)
      nlinarith only [hsq,hcube,hfour]

theorem enclosureRun_sound (c : Dyadic) (d C r : ℕ) (hd : 0 < d) (hC : |score c d|+1 ≤ C) :
    let result := enclosureRun c d C r
    (result.1.lower:ℝ) ≤ Real.exp (score c d) ∧ Real.exp (score c d) ≤ (result.1.upper:ℝ) ∧
    result.1.upper-result.1.lower ≤ (1:ℚ)/2^r ∧ result.2 ≤ 640*(setupWidth c d C+r)^5 := by
  dsimp only
  rw [enclosureRun_value]
  obtain ⟨hl,hh,hw⟩ := enclosure_sound c d C r hd hC
  exact ⟨hl,hh,hw,enclosureRun_work c d C r⟩

end KVReads.SharedMarks.ChargedExp
