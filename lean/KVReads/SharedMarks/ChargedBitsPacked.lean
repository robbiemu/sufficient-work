module

public import KVReads.SharedMarks.ChargedBitsWork
public import KVReads.SharedMarks.ChargedExpCost

/-! # Integer execution of the directed gap powers

Both endpoints have the one implicit denominator `2^b`. Products, directed
Euclidean divisions and clipping use integer registers. Charges use the same
schoolbook primitive as the exponential and exact accumulator.
-/

@[expose] public section

namespace KVReads.SharedMarks.ChargedBits

open ChargedExp (schoolbook schoolbook_le)

structure Packed where
  low : ℤ
  high : ℤ
  deriving DecidableEq, Repr

def Packed.box (b : ℕ) (z : Packed) : Box :=
  ⟨(z.low:ℚ)/scale b, (z.high:ℚ)/scale b⟩

/-- Scaled lower and upper numerators divided outward by `den`. -/
def divideClip (b den : ℕ) (lo hi : ℤ) : Packed :=
  ⟨max 0 (lo / (den:ℤ)), min ((2:ℤ)^b) (-((-hi) / (den:ℤ)))⟩

private theorem divideClip_box (b den : ℕ) (lo hi : ℤ) (x y : ℚ)
    (hx : x * scale b = (lo:ℚ)/(den:ℚ)) (hy : y * scale b = (hi:ℚ)/(den:ℚ)) :
    Packed.box b (divideClip b den lo hi) = roundBox b x y := by
  simp only [Packed.box, divideClip, roundBox, floorGrid, ceilGrid, hx, hy,
    Rat.floor_intCast_div_natCast, Rat.ceil_intCast_div_natCast, Int.cast_max, Int.cast_min,
    Int.cast_zero, Int.cast_pow, Int.cast_ofNat, ← max_div_div_right (scale_pos b).le,
    ← min_div_div_right (scale_pos b).le, zero_div]
  simp [scale]

def packedPoint (b : ℕ) (q : ℚ) : Packed :=
  let t := q.num * 2^b
  divideClip b q.den t t

theorem packedPoint_box (b : ℕ) (q : ℚ) : Packed.box b (packedPoint b q) = roundBox b q q := by
  have he : q * scale b = ((q.num * 2^b : ℤ):ℚ)/(q.den:ℚ) := by
    calc
      _ = ((q.num:ℚ)/q.den) * 2^b := by rw [Rat.num_div_den]; rfl
      _ = _ := by push_cast; ring
  exact divideClip_box b q.den _ _ _ _ he he

def packedMul (b : ℕ) (x y : Packed) : Packed :=
  divideClip b (2^b) (x.low*y.low) (x.high*y.high)

theorem packedMul_box (b : ℕ) (x y : Packed) :
    Packed.box b (packedMul b x y) = boxMul b (x.box b) (y.box b) := by
  apply divideClip_box <;>
    simp only [Packed.box, scale, Int.cast_mul, Nat.cast_pow, Nat.cast_ofNat] <;>
    field_simp

def Packed.Fits (z : Packed) (b : ℕ) : Prop := z.low.natAbs ≤ 2^b ∧ z.high.natAbs ≤ 2^b

private theorem fits_of_covers {b : ℕ} {z : Packed} {x : ℚ} (h : (z.box b).Covers x) : z.Fits b := by
  obtain ⟨hl0, hl, hu, hu1⟩ := h
  have h0u := ((hl0.trans hl).trans hu)
  have hl1 := (hl.trans hu).trans hu1
  have aux (a : ℤ) (hz : 0 ≤ (a:ℚ)/scale b) (h1 : (a:ℚ)/scale b ≤ 1) : a.natAbs ≤ 2^b := by
    have hn : (0:ℚ) ≤ a := by
      simpa only [div_mul_cancel₀ _ (scale_pos b).ne'] using mul_nonneg hz (scale_pos b).le
    have hr := (div_le_one (scale_pos b)).mp h1
    have hi : a ≤ (2:ℤ)^b := by unfold scale at hr; exact_mod_cast hr
    have ha : 0 ≤ a := by exact_mod_cast hn
    have hx := Int.natAbs_of_nonneg ha
    exact_mod_cast (hx.trans_le hi)
  exact ⟨aux _ hl0 hl1, aux _ h0u hu1⟩

private theorem abs_ediv_le (x y : ℤ) : (x/y).natAbs ≤ x.natAbs := by
  have h := Int.abs_ediv_le_abs x y
  rwa [← Int.natCast_natAbs, ← Int.natCast_natAbs, Int.ofNat_le] at h

/-- Two divisions, two clipping tests, and both signs of the ceiling. -/
def divideCharge (b den : ℕ) (lo hi : ℤ) : ℕ :=
  schoolbook lo.natAbs den + schoolbook hi.natAbs den +
    schoolbook 0 (lo/(den:ℤ)).natAbs + schoolbook (2^b) ((-hi)/(den:ℤ)).natAbs +
    2 * schoolbook hi.natAbs 0

private theorem divideCharge_le (b den W : ℕ) (lo hi : ℤ) (hb : b ≤ W)
    (hd : den ≤ 2^W) (hl : lo.natAbs ≤ 2^W) (hh : hi.natAbs ≤ 2^W) :
    divideCharge b den lo hi ≤ 6*(W+2)^2 := by
  have h1 := schoolbook_le hl hd
  have h2 := schoolbook_le hh hd
  have h3 := schoolbook_le (Nat.zero_le _) ((abs_ediv_le lo den).trans hl)
  have h4 := schoolbook_le (Nat.pow_le_pow_right (by decide : 0 < 2) hb)
    ((abs_ediv_le (-hi) den).trans (by simpa using hh))
  have h5 := schoolbook_le hh (Nat.zero_le _)
  dsimp only [divideCharge]
  omega

def packedMulCharge (b : ℕ) (x y : Packed) : ℕ :=
  schoolbook x.low.natAbs y.low.natAbs + schoolbook x.high.natAbs y.high.natAbs +
    divideCharge b (2^b) (x.low*y.low) (x.high*y.high)

theorem packedMulCharge_le {b : ℕ} {x y : Packed} (hx : x.Fits b) (hy : y.Fits b) :
    packedMulCharge b x y ≤ 8*(2*b+2)^2 := by
  have hpow := Nat.pow_le_pow_right (by decide : 0 < 2) (show b ≤ 2*b by omega)
  have hp (a c : ℤ) (ha : a.natAbs ≤ 2^b) (hc : c.natAbs ≤ 2^b) :
      (a*c).natAbs ≤ 2^(2*b) := by
    rw [Int.natAbs_mul, two_mul, pow_add]
    exact Nat.mul_le_mul ha hc
  have hd := divideCharge_le b (2^b) (2*b) _ _ (by omega) hpow
    (hp _ _ hx.1 hy.1) (hp _ _ hx.2 hy.2)
  have hlo := schoolbook_le (hx.1.trans hpow) (hy.1.trans hpow)
  have hhi := schoolbook_le (hx.2.trans hpow) (hy.2.trans hpow)
  unfold packedMulCharge
  omega

def packedOne (b : ℕ) : Packed := ⟨2^b, 2^b⟩

private theorem packedOne_box (b : ℕ) : Packed.box b (packedOne b) = ⟨1,1⟩ := by
  simp [Packed.box, packedOne, scale]

/-- Executed square-and-multiply with its integer schoolbook bit charge. -/
def packedPower (b : ℕ) (point : Packed) : ℕ → ℕ → Packed × ℕ
  | 0, _ => (packedOne b, 0)
  | d+1, r =>
    if r=0 then (packedOne b, 0) else if r=1 then (point, 0) else
    let (half, prev) := packedPower b point d (r/2)
    let sq := packedMul b half half
    let used := prev + packedMulCharge b half half
    if r%2=0 then (sq,used) else (packedMul b sq point,used+packedMulCharge b sq point)

theorem packedPower_box (b : ℕ) (point : Packed) (d r : ℕ) :
    Packed.box b (packedPower b point d r).1 = (powerBox b (point.box b) d r).1 := by
  induction d generalizing r with
  | zero => exact packedOne_box b
  | succ d ih =>
    by_cases hz : r=0 <;> by_cases ho : r=1 <;> by_cases he : r%2=0 <;>
      simp [packedPower, powerBox, hz, ho, he, packedOne_box, packedMul_box, ih]

theorem packedPower_work {b : ℕ} {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (d r : ℕ) (hr : r < 2^d) :
    (packedPower b (packedPoint b q) d r).2 ≤ d * (16*(2*b+2)^2) := by
  induction d generalizing r with
  | zero => simp [packedPower]
  | succ d ih =>
    by_cases hz : r=0
    · simp [packedPower, hz]
    by_cases ho : r=1
    · simp [packedPower, ho]
    have hk : r / 2 < 2^d := by rw [pow_succ] at hr; omega
    let pt := packedPoint b q
    let half := (packedPower b pt d (r/2)).1
    have hpt : (pt.box b).Covers q := by
      rw [show pt = packedPoint b q from rfl, packedPoint_box]
      exact ⟨le_max_left _ _, max_le h₀ ((div_le_iff₀ (scale_pos _)).mpr (Int.floor_le _)),
        le_min h₁ ((le_div_iff₀ (scale_pos _)).mpr (Int.le_ceil _)), min_le_left _ _⟩
    have hptwidth : (pt.box b).width ≤ ulp b := by rw [show pt = packedPoint b q from rfl, packedPoint_box]; exact point_width _ _
    have hhalf : (half.box b).Covers (q^(r/2)) := by
      dsimp only [half]
      rw [packedPower_box]
      exact (powerBox_spec hpt hptwidth d _ hk).1
    have hsq : ((packedMul b half half).box b).Covers (q^(r/2)*q^(r/2)) := by
      rw [packedMul_box]
      exact mul_covers b hhalf hhalf
    have hc1 := packedMulCharge_le (fits_of_covers hhalf) (fits_of_covers hhalf)
    have hc2 := packedMulCharge_le (fits_of_covers hsq) (fits_of_covers hpt)
    have hprev := ih _ hk
    change (packedPower b pt (d+1) r).2 ≤ _
    unfold half pt at hc1 hc2
    dsimp only [pt]
    rw [Nat.succ_mul d]
    by_cases he : r%2=0 <;>
      simp only [packedPower, hz, ho, he, ↓reduceIte] <;> omega

/-- The packed comparison uses the shared denominator and the integer
`j` of the cached sample, without constructing a rational coordinate. -/
def packedCertify (j : ℤ) (z : Packed) : Option Bool :=
  if j + 1 ≤ z.low then some true else if z.high < j then some false else none

theorem packedCertify_eq (b : ℕ) (j : ℤ) (z : Packed) :
    packedCertify j z = certify (cellBox b j) (z.box b) := by
  have hlo : (j:ℚ) + 1 ≤ (z.low:ℚ) ↔ j+1 ≤ z.low := by exact_mod_cast Iff.rfl
  simp only [packedCertify, certify, cellBox, Packed.box, div_le_div_iff_of_pos_right (scale_pos b),
    div_lt_div_iff_of_pos_right (scale_pos b), hlo, Int.cast_lt]

def setupCharge (b : ℕ) (q : ℚ) : ℕ :=
  let scaled := q.num * 2^b
  b+1 + schoolbook q.num.natAbs (2^b) + divideCharge b q.den scaled scaled

theorem setupCharge_le {q : ℚ} (b S : ℕ) (hn : q.num.natAbs ≤ 2^S) (hd : q.den ≤ 2^S) :
    setupCharge b q ≤ b + 1 + 7*(S+b+2)^2 := by
  have hS := Nat.pow_le_pow_right (by decide : 0 < 2) (show S ≤ S+b by omega)
  have hb := Nat.pow_le_pow_right (by decide : 0 < 2) (show b ≤ S+b by omega)
  have ht : (q.num * 2^b).natAbs ≤ 2^(S+b) := by
    simp only [Int.natAbs_mul, Int.natAbs_pow, pow_add]
    exact Nat.mul_le_mul_right _ hn
  have hc := divideCharge_le b q.den (S+b) _ _ (by omega) (hd.trans hS) ht ht
  have hs := schoolbook_le (hn.trans hS) hb
  dsimp only [setupCharge]
  omega

def compareCharge (j : ℤ) (z : Packed) : ℕ :=
  schoolbook j.natAbs 1 + schoolbook (j+1).natAbs z.low.natAbs + schoolbook z.high.natAbs j.natAbs

private theorem compareCharge_le {j : ℤ} {z : Packed} {b : ℕ} (hj : j.natAbs ≤ 2^b) (hz : z.Fits b) :
    compareCharge j z ≤ 3*(2*b+3)^2 := by
  have hb := Nat.pow_le_pow_right (by decide : 0 < 2) (show b ≤ 2*b+1 by omega)
  have hp : (j+1).natAbs ≤ 2^(2*b+1) := by
    have hi := Int.natAbs_add_le j 1
    simp only [Int.natAbs_one] at hi
    have hpow := Nat.pow_le_pow_right (by decide : 0 < 2) (show b ≤ 2*b by omega)
    have hpos : 0 < 2^(2*b) := by positivity
    rw [pow_succ]
    omega
  have h1 := schoolbook_le (hj.trans hb) (Nat.one_le_pow (2*b+1) 2 (by decide))
  have h2 := schoolbook_le hp (hz.1.trans hb)
  have h3 := schoolbook_le (hz.2.trans hb) (hj.trans hb)
  rw [show 2*b+1+2 = 2*b+3 by omega] at h1 h2 h3
  dsimp only [compareCharge]
  omega

/-- The stage builds the point enclosure once and supplies it to this
comparator for every visited midpoint of the search. -/
def packedTest (b : ℕ) (j : ℤ) (point : Packed) (m k : ℕ) : Option Bool × ℕ :=
  if k ≤ m then
    let (power, cost) := packedPower b point (addressBits k) k
    (packedCertify j power, cost + compareCharge j power)
  else (some false, 0)

private theorem packedTest_answer (b : ℕ) (j : ℤ) (q : ℚ) (m k : ℕ) :
    (packedTest b j (packedPoint b q) m k).1 = gapTest b j q m k := by
  by_cases hk : k ≤ m <;>
    simp [packedTest, gapTest, hk, packedCertify_eq b, packedPower_box, packedPoint_box, survivalBox]

/-- The integer-only search without the accounting fields of the metered
evaluator. Each distinct power is computed by one repeated-square loop. -/
def packedValue (b : ℕ) (point : Packed) : ℕ → ℕ → Packed
  | 0, _ => packedOne b
  | d+1, r =>
    if r=0 then packedOne b else if r=1 then point else
    let half := packedValue b point d (r/2)
    let square := packedMul b half half
    if r%2=0 then square else packedMul b square point

private theorem packedValue_eq (b : ℕ) (pt : Packed) (d r : ℕ) :
    packedValue b pt d r = (packedPower b pt d r).1 := by
  induction d generalizing r with
  | zero => rfl
  | succ d ih =>
    by_cases hz : r=0 <;> by_cases ho : r=1 <;> by_cases he : r%2=0 <;>
      simp [packedValue, packedPower, hz, ho, he, ih]

def packedAnswer (q : ℚ) (m b : ℕ) (j : ℤ) : Option ℕ :=
  let point := packedPoint b q
  stageSearch (fun k => if k ≤ m then packedCertify j (packedValue b point (addressBits k) k)
    else some false) (addressBits m) 0

theorem packedAnswer_eq (q : ℚ) (m : ℕ) : packedAnswer q m = gapStage q m := by
  funext b j
  unfold packedAnswer gapStage
  apply congrArg (fun t => stageSearch t (addressBits m) 0)
  funext k
  by_cases hk : k ≤ m <;>
    simpa only [hk, ↓reduceIte, packedValue_eq, packedTest] using
      packedTest_answer b j q m k

private theorem packedTest_work {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (b m k : ℕ)
    {j : ℤ} (hj : j.natAbs ≤ 2^b) :
    (packedTest b j (packedPoint b q) m k).2 ≤ (16*addressBits m+3)*(2*b+3)^2 := by
  by_cases hk : k ≤ m
  · have hc := packedPower_work h₀ h₁ (b := b) (addressBits k) k (lt_addressWidth k)
    have hfit : ((packedPower b (packedPoint b q) (addressBits k) k).1).Fits b := by
      apply fits_of_covers (x := q^k)
      rw [packedPower_box, packedPoint_box]
      exact (survivalBox_spec h₀ h₁ b k).1
    have hcmp := compareCharge_le hj hfit
    have hd : addressBits k ≤ addressBits m := Nat.clog_mono_right 2 (Nat.succ_le_succ hk)
    have hk' : addressBits k*(16*(2*b+2)^2) ≤ addressBits m*(16*(2*b+3)^2) := by gcongr; omega
    simp only [packedTest, hk, ↓reduceIte]
    calc
      _ ≤ addressBits m*(16*(2*b+3)^2) + 3*(2*b+3)^2 := Nat.add_le_add (hc.trans hk') hcmp
      _ = _ := by ring
  · simp [packedTest, hk]

/-- Control overhead reserves twelve address-width primitives per inner
iteration for exponent parity, halving, loop comparison, midpoint construction
and indexing. The outer search and each square loop use at most `ell+1`
iterations. The bit charge for maintained indices is schoolbook quadratic. -/
def controlCharge (ell : ℕ) : ℕ := 12*(ell+1)^2*(ell+3)^2

def packedStage (q : ℚ) (m b : ℕ) (j : ℤ) : Option ℕ × ℕ :=
  let pt := packedPoint b q
  let out := meteredSearch (packedTest b j pt m) (addressBits m) 0
  (out.answer, setupCharge b q + out.products + controlCharge (addressBits m))

theorem packedStage_value (q : ℚ) (m b : ℕ) (j : ℤ) :
    (packedStage q m b j).1 = packedAnswer q m b j := by
  let test := packedTest b j (packedPoint b q) m
  have he (depth lo : ℕ) : (meteredSearch test depth lo).answer =
      stageSearch (fun k => (test k).1) depth lo := by
    induction depth generalizing lo with
    | zero => rfl
    | succ depth ih =>
      cases h : (test (lo + 2^depth)).1 <;> simp [meteredSearch, stageSearch, h, ih]
  unfold packedStage
  rw [packedAnswer_eq]
  simpa only [gapStage, test, packedTest_answer] using he (addressBits m) 0

theorem packedStage_spec {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (m b S : ℕ)
    (hn : q.num.natAbs ≤ 2^S) (hd : q.den ≤ 2^S) {j : ℤ} (hj : j.natAbs ≤ 2^b) :
    (packedStage q m b j).1 = gapStage q m b j ∧
    (packedStage q m b j).2 ≤ 40*(S + 2*b + 2*addressBits m + 8)^4 := by
  have hsearch := meteredSearch_spec (packedTest b j (packedPoint b q) m) _
    (fun k => packedTest_work h₀ h₁ b m k hj) (addressBits m) 0
  refine ⟨by simpa only [packedStage, packedTest_answer, gapStage] using hsearch.1, ?_⟩
  let W := S+2*b+2*addressBits m+8
  have hW : 1 ≤ W := by dsimp [W]; omega
  have hℓ : addressBits m ≤ W := by dsimp [W]; omega
  have hℓ₃ : addressBits m + 3 ≤ W := by dsimp [W]; omega
  have hu : 2*b+3 ≤ W := by dsimp [W]; omega
  have hS : S+b+2 ≤ W := by dsimp [W]; omega
  have hbase : b+1 ≤ W := by dsimp [W]; omega
  have hW₂ : W ≤ W^2 := by nlinarith
  have hW₄ : W^2 ≤ W^4 := by nlinarith [Nat.one_le_pow 2 W (by omega)]
  have hsetup : setupCharge b q ≤ 8*W^4 := by
    apply (setupCharge_le b S hn hd).trans
    have := Nat.pow_le_pow_left hS 2
    omega
  have hcontrol : controlCharge (addressBits m) ≤ 12*W^4 := by
    calc
      _ ≤ 12 * W^2 * W^2 := by unfold controlCharge; gcongr; omega
      _ = _ := by ring
  have hc : addressBits m * ((16*addressBits m+3) * (2*b+3)^2) ≤ 19*W^4 := by
    calc
      _ ≤ W * (19*W * W^2) := by gcongr; omega
      _ = _ := by ring
  have hs := hsearch.2.2.trans hc
  change setupCharge b q + _ + controlCharge (addressBits m) ≤ 40*W^4
  omega

end KVReads.SharedMarks.ChargedBits
