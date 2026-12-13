module

public import KVReads.Li.Index.Lattice

/-!
# Width of the two integer arrays

A shared radix leaves an extra low digit in the first coordinate. The
block size and declared rational width alone determine that radix.
-/

@[expose] public section

namespace KVReads.Li.Index

variable {m b : ℕ} {q k : Fin 128 → ℚ}

/-- The paper's L. The extra two bits cover the unit error of floor. -/
def baseWidth (b m : ℕ) : ℕ := 514*b + m.size + 12

def stride (b m : ℕ) : ℕ := 2^(2*baseWidth b m + 4)

def packedWidth (b m : ℕ) : ℕ := 3*baseWidth b m + 5

theorem packedWidth_le (b m : ℕ) : packedWidth b m + m.size + 1 ≤
    1600 * (b + m.size + 1) := by
  unfold packedWidth baseWidth
  omega

theorem block_lt (b m : ℕ) : m < 2^baseWidth b m :=
  (Nat.lt_size_self m).trans_le (Nat.pow_le_pow_right (by decide) (by unfold baseWidth; omega))

theorem block_lt_stride (b m : ℕ) : m < stride b m :=
  (block_lt b m).trans_le (Nat.pow_le_pow_right (by decide) (by omega))

theorem stride_pos (b m : ℕ) : 0 < stride b m := (block_lt_stride _ _).pos

theorem rounded_lt (hk : Fits b k) (m : ℕ) (j : Fin 128) :
    (rounded b k j).natAbs < 2^baseWidth b m := by
  have h₁ : (2:ℕ)^(514*b+10) < 2^(514*b+11) :=
    Nat.pow_lt_pow_right (by decide) (by omega)
  have h₂ : (2:ℕ)^(514*b+11) < 2^baseWidth b m :=
    Nat.pow_lt_pow_right (by decide) (by unfold baseWidth; omega)
  exact (rounded_bound hk j).trans_lt ((Nat.succ_le_of_lt h₁).trans_lt h₂)

theorem cleared_lt (hq : Fits b q) (m : ℕ) (j : Fin 128) :
    (cleared q j).natAbs < 2^baseWidth b m :=
  (cleared_bound hq j).trans_lt
    (Nat.pow_lt_pow_right (by decide) (by unfold baseWidth; omega))

def tagged (b m : ℕ) (x : Fin 128 → ℤ) (r : ℕ) (j : Fin 128) : ℤ :=
  stride b m * x j + if j = 0 then (r:ℤ) else 0

def key (b : ℕ) (i : Fin m) (k : Fin 128 → ℚ) : Fin 128 → ℤ :=
  tagged b m (rounded b k) i.val

def query (b m : ℕ) (q : Fin 128 → ℚ) : Fin 128 → ℤ :=
  tagged b m (cleared q) 1

private theorem tagged_lt {x : Fin 128 → ℤ} {r : ℕ}
    (hx : ∀ j, (x j).natAbs < 2^baseWidth b m) (hr : r ≤ 2^baseWidth b m)
    (j : Fin 128) : (tagged b m x r j).natAbs < 2^packedWidth b m := by
  have h₁ : (if j = 0 then (r:ℤ) else 0).natAbs ≤ 2^baseWidth b m := by
    split
    · exact hr
    · exact Nat.zero_le _
  have h₂ : (2:ℕ)^baseWidth b m < stride b m * 2^baseWidth b m :=
    by rw [stride, ← pow_add]; exact Nat.pow_lt_pow_right (by decide) (by omega)
  calc
    _ ≤ ((stride b m:ℤ) * x j).natAbs + (if j = 0 then (r:ℤ) else 0).natAbs :=
      Int.natAbs_add_le _ _
    _ ≤ stride b m * 2^baseWidth b m + 2^baseWidth b m := by
      rw [Int.natAbs_mul, Int.natAbs_natCast]
      exact Nat.add_le_add (Nat.mul_le_mul_left _ (hx j).le) h₁
    _ < stride b m * 2^baseWidth b m + stride b m * 2^baseWidth b m :=
      Nat.add_lt_add_left h₂ _
    _ = _ := by
      rw [← Nat.mul_two, stride, ← pow_add, ← pow_succ, packedWidth]
      congr 1
      omega

theorem key_lt (hk : Fits b k) (i : Fin m) (j : Fin 128) :
    (key b i k j).natAbs < 2^packedWidth b m :=
  tagged_lt (rounded_lt hk m) (i.isLt.trans (block_lt b m)).le j

theorem query_lt (hq : Fits b q) (m : ℕ) (j : Fin 128) :
    (query b m q j).natAbs < 2^packedWidth b m :=
  tagged_lt (cleared_lt hq m) (one_le_pow₀ (by decide)) j

end KVReads.Li.Index
