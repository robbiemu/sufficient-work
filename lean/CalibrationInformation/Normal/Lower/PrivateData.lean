module

public import CalibrationInformation.Normal.Lower.Gains

/-! Each tile chooses 11 low digits and one unsigned level from 0 through
512 in each of its 76 high-column private fields. Translating by 256 gives
the signed physical input. Two fields stay in reserve for exact gain repair. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

abbrev InputField := HighCol × Field

def step (p : InputField) : ℕ := privateStep p.1 p.2
def reserved (p : InputField) : Bool := p.1.val < 2 && p.2.val = 3
def capacity (p : InputField) : ℕ := if reserved p then 0 else 512*step p

def freeSites : ℕ := ∑ p, capacity p
def reserveSites : ℕ := 2^77 + 512*step (0,3) + 512*step (1,3)

def fieldAmp (p : InputField) : ℚ := if reserved p then 0 else (fieldWeight p.2 : ℚ)/832
def freeFactor (p : InputField) : ℚ := fieldAmp p / 256

theorem capacity_eq (p : InputField) :
    (capacity p : ℚ) = 2*NormalBankCount.scale*a p.1*fieldAmp p := by
  revert p
  decide +kernel

theorem fieldAmp_sum (j : HighCol) : ∑ k, fieldAmp (j,k) = freeAmp j := by
  revert j
  decide +kernel

theorem freeSites_eq : (freeSites : ℚ) = 2*NormalBankCount.scale*dot a freeAmp := by decide +kernel

theorem site_partition : freeSites + reserveSites = NormalBankCount.privateSites := by decide +kernel

theorem reserve_capacity :
    step (0,3) ≤ 2^77 ∧ step (1,3) ≤ 2^77+512*step (0,3) ∧
      ∀ p, 0 < step p ∧ step p ≤ reserveSites := by decide +kernel

theorem free_overlap :
    2*NormalBankCount.trim < freeSites ∧ freeSites < NormalBankCount.ordinary ∧
    2600*(NormalBankCount.ordinary - freeSites + 2*NormalBankCount.trim) < NormalBankCount.ordinary :=
  by decide +kernel

structure Selection where
  low : Lane → Fin 128
  level : InputField → Fin 513

def Selection.request (v : Selection) : ℕ :=
  (∑ l, (v.low l).val * 128^l.val) + ∑ p, step p * (v.level p).val

def Selection.signed (v : Selection) (p : InputField) : ℤ := (v.level p).val - 256

theorem Selection.bounded (v : Selection) (p : InputField) : |v.signed p| ≤ 256 := by
  rw [Selection.signed, abs_le]
  have := (v.level p).isLt
  omega

def minimumOrigin (t : Bool) : ℤ := gainOrigin t - sign t*32*(256*(∑ p, (step p : ℤ)))

theorem selected_gain (t : Bool) (v : Tile → Selection) (u : HighCol → Shared)
    (e : EarlyAdjust) (hu : ∀ j, (u j).Valid j) (i : Tile) :
    gain t (source t (fun i ↦ (v i).low) (fun i j k ↦ (v i).signed (j,k)) u e) i =
      minimumOrigin t + sign t*32*(commonTicks u + ((v i).request : ℤ)) := by
  have hp : privateTicks (fun i j k ↦ (v i).signed (j,k)) i =
      (∑ p, (step p : ℤ)*((v i).level p).val) - 256*(∑ p, (step p : ℤ)) := by
    unfold privateTicks Selection.signed
    simp only [Fintype.sum_prod_type, mul_sub, sum_sub_distrib, mul_sum, step]
    simp_rw [mul_comm (256 : ℤ)]
  rw [source_gain t _ _ u e hu i, hp]
  unfold Selection.request minimumOrigin lowWord
  push_cast
  ring

def digits (r : ℕ) (l : Lane) : Fin 128 :=
  ⟨Necessary.digit r 7 l, Necessary.digit_lt r 7 l⟩

theorem digits_exact {r : ℕ} (hr : r < 2^77) : (∑ l, (digits r l).val * 128^l.val) = r :=
  Necessary.reconstruct r 7 11 hr

/-- Each translated interval touches the preceding one. -/
theorem digit_extension (b step count : ℕ) (h : step ≤ b) {z : ℕ}
    (hz : z < b+count*step) : ∃ k : Fin (count+1), ∃ r : Fin b, z = k.val*step+r.val := by
  induction count generalizing z with
  | zero => exact ⟨0,⟨z,by simpa using hz⟩,by simp⟩
  | succ n ih =>
    by_cases hb : z < b
    · exact ⟨0,⟨z,hb⟩,by simp⟩
    · rw [Nat.succ_mul] at hz
      obtain ⟨k,r,hr⟩ := ih (z := z-step) (by omega)
      refine ⟨k.succ,r,?_⟩
      rw [Fin.val_succ,Nat.succ_mul]
      omega

theorem fill_reserve {r : ℕ} (hr : r < reserveSites) :
    ∃ k₀ k₁ : Fin 513, ∃ lo : Lane → Fin 128,
      r = (∑ l, (lo l).val*128^l.val) + step (0,3)*k₀.val + step (1,3)*k₁.val := by
  obtain ⟨k₁,v,hv⟩ := digit_extension _ _ 512 reserve_capacity.2.1 hr
  obtain ⟨k₀,w,hw⟩ := digit_extension _ _ 512 reserve_capacity.1 v.isLt
  refine ⟨k₀,k₁,digits w,?_⟩
  rw [digits_exact w.isLt,hv,hw]
  ring

end CalibrationInformation.Normal.Lower
