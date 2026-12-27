import LossRectangles

namespace RelativeMenu
open LossRectangles

/-- A floor in integer ticks. The menu contract takes `left = D-j` and `right = j`. -/
def allowance {n : Nat} (left right : Nat) (cost : Values n) (r q : Mask n) : Nat :=
  (left * total cost r + right * total cost q) / (left + right)

/-- Cross-multiplication preserves the inclusive boundary and avoids truncated differences. -/
def fits {n : Nat} (left right : Nat) (cost : Values n) (r q m : Mask n) : Prop :=
  left * total cost m + right * total cost m ≤ left * total cost r + right * total cost q

instance {n left right : Nat} {cost : Values n} {r q m : Mask n} :
    Decidable (fits left right cost r q m) := inferInstanceAs (Decidable (_ ≤ _))

theorem affordable_iff_fits {n left right : Nat} (positive : 0 < left + right)
    (cost : Values n) (r q m : Mask n) :
    total cost m ≤ allowance left right cost r q ↔ fits left right cost r q m := by
  rw [allowance, Nat.le_div_iff_mul_le positive, Nat.mul_comm, Nat.add_mul]
  rfl

theorem fits_iff_signed {n left right : Nat} (cost : Values n) (r q m : Mask n) :
    fits left right cost r q m ↔
      (left : Int) * ((total cost m : Int) - total cost r) ≤
      (right : Int) * ((total cost q : Int) - total cost m) := by
  simp only [Int.mul_sub, ← Int.natCast_mul, fits]
  omega

/-- Each endpoint comparison is against the same selected mask. -/
private theorem transport {n left right : Nat} {u v : Values n} {r q m : Mask n}
    (hr : total v r + total u m ≤ total u r + total v m)
    (hq : total v q + total u m ≤ total u q + total v m)
    (h : fits left right v r q m) : fits left right u r q m := by
  have lr := Nat.mul_le_mul_left left hr
  have rq := Nat.mul_le_mul_left right hq
  simp only [Nat.mul_add] at lr rq
  unfold fits at *
  omega

theorem corner_bounds {n left right : Nat} {ranges : Ranges n} {cost : Values n}
    (valid : Admits ranges cost) (r q m : Mask n) :
    (fits left right (tilt ranges m true) r q m → fits left right cost r q m) ∧
    (fits left right cost r q m → fits left right (tilt ranges m false) r q m) := by
  have hr := tilt_differences valid m r
  have hq := tilt_differences valid m q
  exact ⟨transport hr.2 hq.2, transport hr.1 hq.1⟩

end RelativeMenu
