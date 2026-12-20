module

public import WalshSigns.Scan.Packing.Recovery
import Mathlib.Tactic.Ring

/-!
# Width of the generated integers

One exponent `P` bounds the two input heights, the prime list, the encoded
axis, the width and the number of blocks. The exponent for the product is
linear in the length of the shorter axis. Multiplying by it in an integer
power introduces one further factor of the degree.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {a d n U V P Q h k : ℕ}

/-- Starting at width one, at most `P` doublings. An idle iteration retains
the previous level and width. -/
def shape (a : ℕ) : ℕ → ℕ × ℕ
  | 0 => (0, 1)
  | P+1 =>
    let r := shape a P
    if r.2 < a then (r.1+1, r.2+r.2) else r

structure Size (a P : ℕ) (r : ℕ × ℕ) : Prop where
  width : r.2 = 2^r.1
  levels : r.1 ≤ P
  reaches : a ≤ r.2 ∨ r.2 = 2^P
  minimal : r.2 ≤ 2*(a+1)

theorem shape_spec (a P : ℕ) : Size a P (shape a P) := by
  induction P with
  | zero => exact ⟨rfl, le_rfl, Or.inr rfl, by simp [shape]; omega⟩
  | succ P ih =>
    obtain ⟨he, hh, hr, hl⟩ := ih
    rw [shape]
    split
    next e =>
      refine ⟨?_, Nat.succ_le_succ hh, Or.inr ?_, ?_⟩
      · dsimp only
        rw [pow_succ, Nat.mul_two, he]
      · dsimp only
        rw [pow_succ, Nat.mul_two, hr.resolve_left (not_le_of_gt e)]
      · dsimp only
        omega
    next e => exact ⟨he, Nat.le_succ_of_le hh, Or.inl (Nat.le_of_not_lt e), hl⟩

structure Height (a P h : ℕ) : Prop where
  covers : a ≤ 2^h
  small : h ≤ P
  width : 2^h ≤ 2 * (a+1)

theorem height (ha : a ≤ 2^P) : Height a P (shape a P).1 := by
  obtain ⟨he, hh, hr, hl⟩ := shape_spec a P
  exact ⟨by omega, hh, by omega⟩

def unitBits (P k : ℕ) : ℕ := (P+1)*(k+1)
def limitBits (P k : ℕ) : ℕ := 4 * unitBits P k
def leafBits (P k : ℕ) : ℕ := limitBits P k + P
def packedBits (P k a : ℕ) : ℕ := 16 * ((a+1) * unitBits P k) * (k+1)
def registerBits (P k a : ℕ) : ℕ := 32 * (a+1) * (P+1) * (k+1)^2

theorem unit_p (P k : ℕ) : P+1 ≤ unitBits P k := Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
theorem unit_k (P k : ℕ) : k+1 ≤ unitBits P k := Nat.le_mul_of_pos_left _ (Nat.succ_pos _)

theorem leaf_le (P k : ℕ) : leafBits P k ≤ 5 * unitBits P k := by
  unfold leafBits limitBits
  have := unit_p P k
  omega

theorem register_eq (P k a : ℕ) : registerBits P k a = 2*packedBits P k a := by
  unfold registerBits packedBits unitBits
  ring

theorem root_le (hh : Height a P h) (k : ℕ) :
    Tree.bits (leafBits P k) h ≤ 10 * ((a+1) * unitBits P k) := by
  exact (Nat.mul_le_mul hh.width (leaf_le P k)).trans_eq (by ring)

theorem limit_le (hd : d ≤ 2^P) (hn : n ≤ 2^P) (hu : U ≤ 2^P) (hv : V ≤ 2^P) (k : ℕ) :
    2 * answerLimit d n U V k ≤ 2^limitBits P k := by
  have h2 : 2 ≤ (2:ℕ)^1 := le_rfl
  apply le_trans (Nat.mul_le_mul h2 (Nat.mul_le_mul hn (Nat.pow_le_pow_left
    (Nat.mul_le_mul hd (Nat.mul_le_mul h2 (Nat.mul_le_mul hu hv))) k)))
  simp only [← pow_add, ← pow_mul]
  apply Nat.pow_le_pow_right (by decide)
  unfold limitBits unitBits
  ring_nf
  omega

theorem packed_lower (P k a : ℕ) : 16*((a+1)*unitBits P k) ≤ packedBits P k a :=
  Nat.le_mul_of_pos_right _ (Nat.succ_pos _)

theorem leaf_fits (P k a : ℕ) : leafBits P k ≤ packedBits P k a := by
  have h₁ := leaf_le P k
  have h₂ : unitBits P k ≤ (a+1)*unitBits P k := Nat.le_mul_of_pos_left _ (Nat.succ_pos a)
  have h₃ := packed_lower P k a
  omega

theorem recover_fits (hh : Height a P h)
    (hQ : Q ≤ 2^Tree.bits (leafBits P k) h) :
    recoverPeak (packedBits P k a) Q ≤ 2^registerBits P k a := by
  have h₁ := root_le hh k
  have h₂ : unitBits P k ≤ (a+1)*unitBits P k := Nat.le_mul_of_pos_left _ (Nat.succ_pos a)
  have h₃ := packed_lower P k a
  have h₄ := unit_p P k
  rw [register_eq]
  apply max_le
  · rw [← pow_succ']
    exact Nat.pow_le_pow_right (by decide) (by omega)
  · apply (Nat.mul_le_mul_left 2 (Nat.mul_le_mul hQ hQ)).trans
    rw [← pow_add, ← pow_succ']
    exact Nat.pow_le_pow_right (by decide) (by omega)

structure Parameters (P a d n U V : ℕ) : Prop where
  rows : a ≤ 2^P
  columns : d ≤ 2^P
  blocks : n ≤ 2^P
  first : U ≤ 2^P
  second : V ≤ 2^P

theorem scan_fits (p : Parameters P a d n U V) (hh : Height a P h)
    (hQ : Q ≤ 2^Tree.bits (leafBits P k) h) :
    scanPeak d n k (rowLimit a Q U V) ≤ 2^packedBits P k a ∧
    a*(Q*U) ≤ 2^packedBits P k a := by
  let S := Tree.bits (leafBits P k) h
  let B := P + (1 + (P + (S + P) + P))
  let T := (a+1)*unitBits P k
  have h₁ : S ≤ 10*T := root_le hh k
  have h₂ : P+1 ≤ T := (unit_p P k).trans (Nat.le_mul_of_pos_left _ (Nat.succ_pos a))
  have h₃ : 16*T ≤ packedBits P k a := packed_lower ..
  have h₄ : B ≤ 15*T := by unfold B; omega
  have h₅ : P + B*k ≤ packedBits P k a := by
    have hx := Nat.mul_le_mul_right k h₄
    have he : packedBits P k a = 16*T*k + 16*T := Nat.mul_succ ..
    rw [he, Nat.mul_assoc]
    rw [Nat.mul_assoc] at hx
    omega
  have henc := Nat.mul_le_mul p.rows (Nat.mul_le_mul hQ p.first)
  have hr := Nat.mul_le_mul (show 2 ≤ (2:ℕ)^1 from le_rfl) (Nat.mul_le_mul henc p.second)
  have hbase : d * rowLimit a Q U V ≤ 2^B := by
    unfold B S
    simpa only [rowLimit, ← pow_add] using Nat.mul_le_mul p.columns hr
  refine ⟨max_le ?_ (max_le ?_ (max_le (Nat.two_pow_pos _) ?_)), ?_⟩
  · simp only [← pow_add] at hr
    apply hr.trans
    exact Nat.pow_le_pow_right (by decide) (by unfold B S at *; omega)
  · exact hbase.trans (Nat.pow_le_pow_right (by decide) (by omega))
  · apply (Nat.mul_le_mul p.blocks (Nat.pow_le_pow_left hbase k)).trans
    rw [← pow_mul, ← pow_add]
    exact Nat.pow_le_pow_right (by decide) h₅
  · simp only [← pow_add] at henc
    exact henc.trans (Nat.pow_le_pow_right (by decide) (by unfold S at *; omega))

end WalshSigns.Scan.Packing
