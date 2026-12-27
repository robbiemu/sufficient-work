module

public import CalibrationInformation.Normal.Lower.PrivateData
public import Mathlib.NumberTheory.SumFourSquares

/-! The five small fields and the 256 independently cancellable pairs cover
every root below 2³⁶. All statements here count integer units of 2⁻⁴⁰. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Early

open Finset

abbrev SmallLetter := Fin 129

/-- The smallest positive BF16 binade and zero, in units of 2⁻²¹. -/
def smallValue (x : SmallLetter) : ℕ := Fin.cases 0 (fun d ↦ 128+d.val) x

@[simp] theorem smallValue_zero : smallValue 0 = 0 := rfl

@[simp] theorem smallValue_succ (d : Fin 128) : smallValue d.succ = 128+d.val := by
  simp [smallValue]

def fineSites : ℕ := 2^21+254*2^19

def fineValue (d : Fin 5 → Fin 128) : ℕ :=
  (d 0).val + 128*(d 1).val + 16384*(d 2).val + 524288*((d 3).val+(d 4).val)

theorem fine_digits (v : Fin fineSites) : ∃ d : Fin 5 → Fin 128, fineValue d = v.val := by
  obtain ⟨d₄, a, h₄⟩ := digit_extension (2^21+127*2^19) (2^19) 127 (by decide) v.isLt
  obtain ⟨d₃, b, h₃⟩ := digit_extension (2^21) (2^19) 127 (by decide) a.isLt
  let low (k : Fin 3) : Fin 128 := ⟨Necessary.digit b.val 7 k.val, Necessary.digit_lt ..⟩
  have h := Necessary.reconstruct b.val 7 3 b.isLt
  change (∑ k : Fin 3, (low k).val*128^k.val) = b.val at h
  simp only [Fin.sum_univ_three] at h
  change (low 0).val*1 + (low 1).val*128 + (low 2).val*16384 = b.val at h
  refine ⟨![low 0, low 1, low 2, d₃, d₄], ?_⟩
  change (low 0).val + 128*(low 1).val + 16384*(low 2).val + 524288*(d₃.val+d₄.val) = _
  omega

/-- Adding one pair has a first jump of 128 strides and unit spacing thereafter. -/
private theorem add_pair (b z : ℕ) (hb : 128*1052672 ≤ b) (hz : z < b+255*1052672) :
    ∃ k : SmallLetter, ∃ r : Fin b, z = 1052672 * smallValue k + r.val := by
  by_cases h : z < b
  · exact ⟨0, ⟨z,h⟩, by simp⟩
  · let a := min 255 (z/1052672)
    have ha : 128 ≤ a ∧ a ≤ 255 := by dsimp [a]; omega
    let d : Fin 128 := ⟨a-128, by omega⟩
    have value : smallValue d.succ = a := by rw [smallValue_succ]; dsimp [d]; omega
    let r := z-1052672*a
    have hr : r < b := by dsimp [r,a]; omega
    refine ⟨d.succ, ⟨r,hr⟩, ?_⟩
    rw [value]
    dsimp [r,a]
    omega

private theorem pairs_cover (n z : ℕ) (hz : z < fineSites + n*(255*1052672)) :
    ∃ k : Fin n → SmallLetter, ∃ r : Fin fineSites,
      z = 1052672*(∑ i, smallValue (k i))+r.val := by
  induction n generalizing z with
  | zero => exact ⟨Fin.elim0, ⟨z,by simpa using hz⟩, by simp⟩
  | succ n ih =>
    rw [Nat.succ_mul] at hz
    have base : 128*1052672 ≤ fineSites := by decide
    obtain ⟨k, w, hw⟩ := add_pair (fineSites+n*(255*1052672)) z
      (base.trans (Nat.le_add_right _ _)) (by simpa only [Nat.add_assoc] using hz)
    obtain ⟨ks, r, h⟩ := ih w.val w.isLt
    refine ⟨Fin.cons k ks, r, ?_⟩
    simp only [Fin.sum_univ_succ, Fin.cons_zero, Fin.cons_succ, Nat.mul_add]
    omega

theorem root_digits (v : Fin (2^36)) :
    ∃ k : Fin 256 → SmallLetter, ∃ d : Fin 5 → Fin 128,
      1052672*(∑ i, smallValue (k i)) + fineValue d = v.val := by
  have h : 2^36 ≤ fineSites+256*(255*1052672) := by decide
  obtain ⟨k,r,hr⟩ := pairs_cover 256 v.val (lt_of_lt_of_le v.isLt h)
  obtain ⟨d,hd⟩ := fine_digits r
  exact ⟨k, d, by rw [hd, hr]⟩

theorem seed_roots (v : Fin (2^72)) :
    ∃ f : Fin 4 → Fin (2^36), (∑ j, (f j).val^2) = v.val := by
  obtain ⟨a,b,c,d,hs⟩ := Nat.sum_four_squares v.val
  have limit {r : ℕ} (hr : r^2 ≤ v.val) : r < 2^36 := by
    by_contra! hl
    have h := Nat.pow_le_pow_left hl 2
    exact (lt_of_le_of_lt (h.trans hr) v.isLt).false
  refine ⟨![⟨a,limit (by omega)⟩, ⟨b,limit (by omega)⟩, ⟨c,limit (by omega)⟩,
    ⟨d,limit (by omega)⟩], ?_⟩
  simp [Fin.sum_univ_succ, ← hs, Nat.add_assoc]

end CalibrationInformation.Normal.Lower.Early
