module

public import CalibrationInformation.Normal.Lower.Source

/-! Prefix sums on the 512 drive coordinates. The offset row breaks a pair at
odd prefix lengths, reaching three source-weight units at length 511. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def prefixTotal (w : Fin 512 → ℤ) (n : ℕ) : ℤ :=
  ∑ k, if k.val < n then w k else 0

theorem prefixTotal_succ (w : Fin 512 → ℤ) {n : ℕ} (h : n < 512) :
    prefixTotal w (n+1) = prefixTotal w n + w ⟨n,h⟩ := by
  let k' : Fin 512 := ⟨n,h⟩
  have entry (k : Fin 512) :
      (if k.val < n+1 then w k else 0) =
        (if k.val < n then w k else 0) + (if k = k' then w k else 0) := by
    by_cases e : k = k'
    · subst k; simp [k']
    · have he : k.val ≠ n := fun hn ↦ e (Fin.ext hn)
      split_ifs <;> omega
  unfold prefixTotal
  simp_rw [entry, sum_add_distrib]
  simp [k']

theorem prefix_constant (z : ℤ) {n : ℕ} (hn : n ≤ 512) :
    prefixTotal (fun _ ↦ z) n = (n : ℤ)*z := by
  induction n with
  | zero => simp [prefixTotal]
  | succ n ih => rw [prefixTotal_succ _ (by omega), ih (by omega)]; push_cast; ring

def offsetDrive (k : Fin 512) : ℤ := if k.val%2 = 0 then 4227072 else -4194304

theorem offset_prefix {n : ℕ} (hn : n ≤ 512) :
    prefixTotal offsetDrive n = ((n/2 : ℕ) : ℤ)*32768 + (if n%2=1 then 4227072 else 0) := by
  induction n with
  | zero => simp [prefixTotal]
  | succ n ih =>
    rw [prefixTotal_succ _ (by omega), ih (by omega)]
    unfold offsetDrive
    dsimp only
    split_ifs <;> omega

theorem offset_prefix_bound {n : ℕ} (hn : n ≤ 512) :
    |prefixTotal offsetDrive n| ≤ 3 * 2^22 := by
  rw [offset_prefix hn, abs_le]
  split_ifs <;> omega

theorem offset_prefix_511 : prefixTotal offsetDrive 511 = 3*2^22 := by
  rw [offset_prefix (by decide)]
  decide

theorem natAbs_le_of_abs_le {z : ℤ} {n : ℕ} (h : |z| ≤ (n : ℤ)) : z.natAbs ≤ n := by
  rw [abs_le] at h
  omega

theorem sum_prefixInput (u : Shared) (j : HighCol) (hu : |u.length| ≤ 512) :
    (∑ k, prefixInput u j k) = u.length * prefixUnit j := by
  change prefixTotal (fun _ ↦ u.length.sign * prefixUnit j) _ = _
  rw [prefix_constant _ (natAbs_le_of_abs_le hu)]
  have hz : (u.length.natAbs : ℤ) * u.length.sign = u.length := by
    cases u.length with
    | ofNat n => cases n <;> simp [Int.sign]; omega
    | negSucc n => simp [Int.sign]; omega
  rw [← mul_assoc, hz]

end CalibrationInformation.Normal.Lower
