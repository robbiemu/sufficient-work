module

public import WideDigits.Split

/-! Reconstruction in the order used by the signed 128-bit reducer. -/

@[expose] public section

namespace WideDigits

def mix (a b hh hl lh ll : Int) : Int := (hh*a + lh)*b + hl*a + ll

def originalDot (row : List Entry) : Int := total row (fun p => p.weight * p.activation)

private theorem mix_add (a b hH hL lH lL hH' hL' lH' lL' : Int) :
    mix a b (hH+hH') (hL+hL') (lH+lH') (lL+lL') =
      mix a b hH hL lH lL + mix a b hH' hL' lH' lL' := by
  simp only [mix, Int.add_mul]
  omega

private theorem mix_pair (a b wh wl xh xl : Int) :
    mix a b (wh*xh) (wh*xl) (wl*xh) (wl*xl) = (wh*a + wl) * (xh*b + xl) := by
  unfold mix
  grind

/-- Both shifts are shared across the same paired coordinates. -/
theorem reconstruct (row : List Entry) (sw sx : Nat) :
    mix (radix sw) (radix sx) (digitDot row sw sx .high .high) (digitDot row sw sx .high .low)
      (digitDot row sw sx .low .high) (digitDot row sw sx .low .low) = originalDot row := by
  induction row with
  | nil => simp [digitDot, total, mix, originalDot]
  | cons p ps ih =>
    change mix _ _ (_ + digitDot ps sw sx .high .high) (_ + digitDot ps sw sx .high .low)
      (_ + digitDot ps sw sx .low .high) (_ + digitDot ps sw sx .low .low) =
      p.weight * p.activation + originalDot ps
    rw [mix_add, ih]
    simp only [digitProduct, mix_pair, split_eq]

/-- The four dot trees may each have a different leaf order and bracketing. -/
theorem checkedDot_exact {row : List Entry} {sw sx : Nat}
    (weights : WeightOK row sw) (accepted : checkShift (row.map Entry.activation) sx = true)
    (trees : Digit → Digit → Tree Entry) (pairs : ∀ dw dx, (trees dw dx).leaves.Perm row)
    (op : Operations) :
    let d := fun dw dx => (trees dw dx).eval op (fun p => dw.read sw p.weight) (fun p => dx.read sx p.activation)
    mix (radix sw) (radix sx) (d .high .high) (d .high .low) (d .low .high) (d .low .low) = originalDot row := by
  have eq (dw dx : Digit) := digitTree_exact weights accepted (trees dw dx) (pairs dw dx) op dw dx
  simpa only [eq] using reconstruct row sw sx

theorem radix_le {s n : Nat} (bound : s ≤ n) : (radix s).natAbs ≤ 2^n :=
  Nat.pow_le_pow_right (by decide) bound

/-- Source width follows from the shift and both individual digit caps. -/
theorem source_width {s n : Nat} (bound : s ≤ n) (z : Int)
    (parts : ∀ d : Digit, (d.read s z).natAbs < 2^n) : z.natAbs < 2^n * 2^n := by
  let hi := Digit.high.read s z
  let lo := Digit.low.read s z
  calc
    z.natAbs = (hi * radix s + lo).natAbs := congrArg Int.natAbs (split_eq s z).symm
    _ ≤ (hi * radix s).natAbs + lo.natAbs := Int.natAbs_add_le ..
    _ ≤ hi.natAbs * 2^n + lo.natAbs := by
      rw [Int.natAbs_mul]
      exact Nat.add_le_add_right (Nat.mul_le_mul_left _ (radix_le bound)) _
    _ < hi.natAbs * 2^n + 2^n := Nat.add_lt_add_left (parts .low) _
    _ ≤ 2^n * 2^n := by
      rw [← Nat.succ_mul]
      exact Nat.mul_le_mul_right _ (parts .high)

private theorem checkedShift_le {xs : List Int} {s : Nat} (ok : checkShift xs s = true) : s ≤ 26 := by
  simpa [checkShift] using (Bool.and_eq_true_iff.mp ok).1

/-- Source widths alone bound the true dot, independently of the guard. -/
theorem originalDot_lt {row : List Entry} (width : row.length < 2^15)
    (hw : ∀ p ∈ row, p.weight.natAbs < 2^38) (hx : ∀ p ∈ row, p.activation.natAbs < 2^52) :
    (originalDot row).natAbs < 2^105 := by
  calc
    _ ≤ mass row (fun p => p.weight * p.activation) := total_le_mass ..
    _ ≤ mass row Entry.activation * 2^38 := product_mass_le _ _ _ _ (fun p hp => Nat.le_of_lt (hw p hp))
    _ ≤ row.length * 2^52 * 2^38 :=
      Nat.mul_le_mul_right _ (mass_le_length _ _ _ (fun p hp => Nat.le_of_lt (hx p hp)))
    _ < 2^105 := by omega

theorem checkedOriginalDot_lt {row : List Entry} {sw sx : Nat} (width : row.length < 2^15)
    (weights : WeightOK row sw) (accepted : checkShift (row.map Entry.activation) sx = true) :
    (originalDot row).natAbs < 2^105 :=
  originalDot_lt width (fun p hp => source_width weights.1 p.weight (weights.2 p hp))
    (fun p hp => source_width (checkedShift_le accepted) p.activation
      (fun d => (digitCertificate accepted d).1 _ (List.mem_map_of_mem hp)))

/-- The six multiplications and additions in `mix`, in evaluation order. -/
def mixSteps (a b hh hl lh ll : Int) : List Int :=
  let high := hh*a
  let inner := high+lh
  let shifted := inner*b
  let cross := hl*a
  let joined := shifted+cross
  [high, inner, shifted, cross, joined, joined+ll]

private theorem scaled_lt {z scale : Int} {bits shift : Nat}
    (hz : z.natAbs < 2^bits) (hs : scale.natAbs ≤ 2^shift) :
    (z*scale).natAbs < 2^(bits+shift) := by
  rw [Int.natAbs_mul, Nat.pow_add]
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_left _ hs) ((Nat.mul_lt_mul_right (Nat.two_pow_pos _)).2 hz)

/-- Every intermediate of the integer reconstruction fits signed 128 bits. -/
theorem mixSteps_lt {sw sx : Nat} (hw : sw ≤ 19) (hx : sx ≤ 26)
    (hh hl lh ll : Int) (bounded : ∀ v ∈ [hh, hl, lh, ll], v.natAbs < 2^53) :
    ∀ v ∈ mixSteps (radix sw) (radix sx) hh hl lh ll, v.natAbs < 2^127 := by
  let a := radix sw
  let b := radix sx
  have high : (hh*a).natAbs < 2^72 := scaled_lt (bounded hh (by simp)) (radix_le hw)
  have cross : (hl*a).natAbs < 2^72 := scaled_lt (bounded hl (by simp)) (radix_le hw)
  have inner : (hh*a + lh).natAbs < 2^73 := by
    have := Int.natAbs_add_le (hh*a) lh
    have := bounded lh (by simp)
    omega
  have shifted : ((hh*a + lh)*b).natAbs < 2^99 := scaled_lt inner (radix_le hx)
  have joined := Int.natAbs_add_le ((hh*a + lh)*b) (hl*a)
  have last := Int.natAbs_add_le ((hh*a + lh)*b + hl*a) ll
  have := bounded ll (by simp)
  intro v hv
  change v ∈ [hh*a, hh*a+lh, (hh*a+lh)*b, hl*a, (hh*a+lh)*b+hl*a, (hh*a+lh)*b+hl*a+ll] at hv
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hv
  rcases hv with rfl | rfl | rfl | rfl | rfl | rfl <;> omega

theorem checkedMixSteps_lt {row : List Entry} {sw sx : Nat}
    (weights : WeightOK row sw) (accepted : checkShift (row.map Entry.activation) sx = true) :
    let d := digitDot row sw sx
    ∀ v ∈ mixSteps (radix sw) (radix sx) (d .high .high) (d .high .low) (d .low .high) (d .low .low),
      v.natAbs < 2^127 := by
  have part (dw dx : Digit) : (digitDot row sw sx dw dx).natAbs < 2^53 :=
    Nat.lt_of_le_of_lt (total_le_mass ..) (digitMass_lt weights accepted dw dx)
  apply mixSteps_lt weights.1 (checkedShift_le accepted)
  intro v hv
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hv
  rcases hv with rfl | rfl | rfl | rfl <;> exact part ..

end WideDigits
