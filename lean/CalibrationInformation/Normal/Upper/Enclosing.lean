module

public import CalibrationInformation.Normal.Upper.Constants
public import CalibrationInformation.Normal.Upper.Words
import Mathlib.Tactic.Ring

/-! Assign each labelled or sorted gain vector to its first enclosing cube.
Its largest digit reaches the top on every positive shift. The unknown common
shift lies between this shift and this shift plus the least residual digit. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

abbrev Digits := Word topDigit

def gainVector (t : Bool) (s : ℕ) (w : Digits) (i : Tile) : ℤ :=
  startGain t + 32*((s : ℤ)+(w i).val)

def gainSum (t : Bool) (s : ℕ) (w : Digits) : ℤ :=
  76*startGain t + 32*(76*(s : ℤ)+digitSum w)

def privateHigh (t face : Bool) (w : Digits) : ℤ :=
  if face then 76*privateLow t + 32*(digitSum w : ℤ)
  else 76*(privateLow t + 32*topDigit)

def privateFloor (t face : Bool) (w : Digits) : ℤ :=
  if face then privateHigh t face w - 32*76*(digitMin w : ℤ)
  else 76*privateLow t

theorem gain_sum (t : Bool) (s : ℕ) (w : Digits) : (∑ i, gainVector t s w i) = gainSum t s w := by
  simp [gainVector,gainSum,digitSum,mul_add,mul_sum,sum_add_distrib]
  ring

private theorem sum_const_tiles (a : ℤ) : (∑ _i : Tile, a) = 76*a := by simp

set_option maxRecDepth 8000 in
theorem enclosing {t : Bool} {x : Batch} (hx : Consistent t x) (sorted : Bool)
    (π : Equiv.Perm Tile) (hsort : sorted = true → Monotone (gain t x ∘ π)) :
    ∃ s ≤ lastShift, ∃ w ∈ wordSet sorted (decide (0 < s)) topDigit,
      gain t x ∘ π = gainVector t s w ∧
      privateFloor t (decide (0 < s)) w ≤ ∑ k, privateGain t x k ∧
      (∑ k, privateGain t x k) ≤ privateHigh t (decide (0 < s)) w := by
  obtain ⟨zspan,hspan,grid,_⟩ := profile_arithmetic t
  obtain ⟨zlo,zhi⟩ := common_gain_bounds hx
  let v (i : Tile) : ℤ := (gain t x (π i)-startGain t)/32
  let z := commonGain t x - sharedEnd false t
  have znonneg : 0 ≤ z := by dsimp [z]; omega
  have zlast : z ≤ 32*(lastShift : ℤ) := by dsimp [z]; omega
  have scaled (i : Tile) : 32*v i = z + privateGain t x (π i)-privateLow t := by
    have base := gain_grid t hx (π i)
    have dec := gain_decomposition t x (π i)
    dsimp [v,z]
    rw [start_eq, origin,privateLow_eq]
    omega
  have vBounds (i : Tile) : z ≤ 32*v i ∧ 32*v i ≤ z+32*(topDigit : ℤ) := by
    have hd := private_gain_bounds hx (π i)
    rw [scaled,privateLow_eq]
    omega
  obtain ⟨k,_,hmax⟩ := exists_mem_eq_sup' (univ_nonempty : (univ : Finset Tile).Nonempty) v
  have vk (i : Tile) : v i ≤ v k := by
    rw [← hmax]
    exact le_sup' v (mem_univ i)
  let s := (v k - topDigit).toNat
  have bounds (i : Tile) : (s : ℤ) ≤ v i ∧ v i ≤ (s : ℤ)+topDigit := by
    have hi := vBounds i
    have hk := vBounds k
    have hm := vk i
    dsimp [s]
    omega
  have sz : 32*(s : ℤ) ≤ z := by have hk := vBounds k; dsimp [s]; omega
  have sw : s ≤ lastShift := by omega
  let w : Digits := fun i ↦ ⟨(v i - (s : ℤ)).toNat, by have hh := bounds i; omega⟩
  have hw (i : Tile) : ((w i).val : ℤ) = v i - (s : ℤ) := by dsimp [w]; have hh := bounds i; omega
  have transfer (i : Tile) : gain t x (π i) = gainVector t s w i := by
    rw [gainVector,hw,start_eq,origin]
    have a := scaled i
    rw [privateLow_eq] at a
    dsimp [z] at a
    rw [gain_decomposition]
    omega
  refine ⟨s,sw,w,?_,funext transfer,?_⟩
  · simp only [wordSet,mem_filter,mem_univ,true_and]
    constructor
    · intro hs i j hij
      have h := hsort hs hij
      change gain t x (π i) ≤ gain t x (π j) at h
      rw [transfer, transfer, gainVector, gainVector] at h
      change (w i).val ≤ (w j).val
      omega
    · intro h
      have hs : 0 < s := of_decide_eq_true h
      refine ⟨k,?_⟩
      have hh := hw k
      dsimp [s] at hh hs
      omega
  have hp (i : Tile) : privateGain t x (π i) = privateLow t+32*((w i).val : ℤ)-(z-32*(s : ℤ)) := by
    rw [hw]; have h := scaled i; omega
  have flat : (∑ k, privateGain t x k) =
      76*privateLow t + 32*(digitSum w : ℤ)-76*(z-32*(s : ℤ)) := by
    rw [← Equiv.sum_comp π (privateGain t x)]
    simp only [hp,sum_sub_distrib,sum_add_distrib,← mul_sum,sum_const_tiles,digitSum,Nat.cast_sum]
    ring
  by_cases positive : 0 < s
  · simp only [positive,decide_true,privateFloor,privateHigh,↓reduceIte]
    obtain ⟨a,_,hmin⟩ := exists_mem_eq_inf' (univ_nonempty : (univ : Finset Tile).Nonempty)
      (fun i ↦ (w i).val)
    change digitMin w = (w a).val at hmin
    have hh := hw a
    have vh := vBounds a
    rw [hmin]
    omega
  · simp only [positive,decide_false,privateFloor,privateHigh,Bool.false_eq_true,↓reduceIte]
    have hr (k : Tile) : privateLow t ≤ privateGain t x k ∧
        privateGain t x k ≤ privateLow t + 32*(topDigit : ℤ) := by
      rw [privateLow_eq]
      have h := private_gain_bounds hx k
      omega
    constructor
    · simpa only [sum_const_tiles] using sum_le_sum (s := univ) (fun k _ ↦ (hr k).1)
    · simpa only [sum_const_tiles] using sum_le_sum (s := univ) (fun k _ ↦ (hr k).2)

end CalibrationInformation.Normal.Upper
