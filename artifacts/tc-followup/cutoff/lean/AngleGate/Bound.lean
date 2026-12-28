module

public import AngleGate.Challenge

/-! Clear the unknown norm by one square and the hidden Gram determinant. -/

@[expose] public section

namespace AngleGate

theorem square (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have := Int.mul_nonneg (show 0 ≤ -x by omega) (show 0 ≤ -x by omega)
    grind

theorem twoBlocks (m d v z r : Int) (hd : 0 < d) (hv : 0 ≤ v) (hr : 0 ≤ r)
    (cs : z*z ≤ v*r) : d*((m+z)*(m+z)) ≤ (m*m+v*d)*(d+r) := by
  by_cases h : r = 0
  · have hz : z = 0 := by
      subst r
      rw [Int.mul_zero] at cs
      have hc : z*z = 0 := Int.le_antisymm cs (square z)
      exact (Int.mul_eq_zero.mp hc).elim id id
    subst r z
    have := Int.mul_nonneg hv (square d)
    grind
  · apply Int.le_of_mul_le_mul_left (a := r) _ (by omega)
    have h₁ := square (m*r-d*z)
    have h₂ := Int.mul_nonneg (Int.mul_nonneg (show 0 ≤ d by omega)
      (show 0 ≤ d+r by omega)) (show 0 ≤ v*r-z*z by omega)
    grind

theorem sound {B T : Int} {s : Stage} {t : Tail}
    (ok : reject B T s = true) (cs : Compatible s t) :
    answer B T s t = false := by
  obtain ⟨a,d,v⟩ := s
  obtain ⟨k,z,r⟩ := t
  simp only [reject, decide_eq_true_eq] at ok
  obtain ⟨hb,ht,hd,hv,bound⟩ := ok
  simp only [Compatible] at cs
  obtain ⟨hk,hr,cs⟩ := cs
  simp only [answer, exact, decide_eq_false_iff_not, not_and]
  intro pos
  change 0 < k*a+z at pos
  let m := max a 0
  have hk2 := Int.mul_pos hk hk
  have hg := twoBlocks (k*m) (k*k*d) v z r (Int.mul_pos hk2 hd) hv hr cs
  have h₁ := Int.mul_le_mul_of_nonneg_left (show a ≤ m by omega) (show 0 ≤ k by omega)
  have h₂ := Int.mul_nonneg (show 0 ≤ k*m+z-(k*a+z) by omega) (show 0 ≤ k*m+z+(k*a+z) by omega)
  have h₃ := Int.mul_le_mul_of_nonneg_left
    (show (k*a+z)*(k*a+z) ≤ (k*m+z)*(k*m+z) by grind)
    (show 0 ≤ k*k*d by exact Int.le_of_lt (Int.mul_pos hk2 hd))
  have h₄ := Int.mul_le_mul_of_nonneg_left (Int.le_trans h₃ hg) (Int.le_of_lt hb)
  change B*(m*m+v*d) ≤ T*d at bound
  have h₅ := Int.mul_le_mul_of_nonneg_right
    (Int.mul_le_mul_of_nonneg_left bound (Int.le_of_lt hk2))
    (show 0 ≤ k*k*d+r from Int.add_nonneg (Int.le_of_lt (Int.mul_pos hk2 hd)) hr)
  apply Int.not_lt.mpr
  apply Int.le_of_mul_le_mul_left (a := k*k*d) _ (Int.mul_pos hk2 hd)
  grind

end AngleGate
