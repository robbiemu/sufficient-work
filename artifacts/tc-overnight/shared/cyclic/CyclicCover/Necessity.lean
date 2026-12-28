module

public import CyclicCover.Challenge
public import CyclicCover.Sum

/-! Count the modes meeting a fiber, and then exchange the axes. -/

@[expose] public section

namespace CyclicCover

def visit (d w s x : Nat) : Nat := if offset d s x < w then 1 else 0

theorem visit_count (d w s : Nat) : total d (visit d w s) = min d w := by
  have initial (n : Nat) : total n (fun x => if x < w then 1 else 0) = min n w := by
    induction n with
    | zero => simp [total.zero]
    | succ n ih =>
      rw [total.succ, ih]
      split <;> omega
  exact (total.rotate d (d - s % d) (fun x => if x < w then 1 else 0)).trans (initial d)

theorem visit_upper (d w s : Nat) : total d (visit d w s) ≤ w := by
  rw [visit_count]
  exact Nat.min_le_right _ _

theorem fiber_bound {d m a b : Nat} {layout : Layout}
    (hd : 0 < d) (cover : Covers d m a b layout) : d ≤ a * (m * b / d) := by
  let h i := visit d a (layout i).1
  let v i := visit d b (layout i).2
  let count y := total m (fun i => v i y)
  apply total.average hd count
  · calc
      total d count = total m (fun i => total d (v i)) :=
        total.swap d m (fun y i => v i y)
      _ ≤ total m (fun _ => b) := total.mono fun i _ => visit_upper d b (layout i).2
      _ = m * b := total.const m b
  intro y hy
  calc
    d = total d (fun _ => 1) := by rw [total.const, Nat.mul_one]
    _ ≤ total d (fun x => total m (fun i => h i x * v i y)) := by
      apply total.mono
      intro x hx
      obtain ⟨i, hi, hix, hiy⟩ := cover x hx y hy
      apply Nat.le_trans _ (total.term _ hi)
      unfold Inside at hix hiy
      simp only [h, v, visit, ite_eq_left hix, ite_eq_left hiy, Nat.mul_one, Nat.le_refl]
    _ = total m (fun i => total d (fun x => h i x * v i y)) :=
      total.swap d m (fun x i => h i x * v i y)
    _ ≤ total m (fun i => v i y * a) := by
      apply total.mono
      intro i _
      rw [total.mul, Nat.mul_comm]
      exact Nat.mul_le_mul_left _ (visit_upper d a (layout i).1)
    _ = a * count y := by rw [total.mul, Nat.mul_comm]

theorem necessary {d m a b : Nat} {layout : Layout}
    (hd : 0 < d) (cover : Covers d m a b layout) : Bounds d m a b := by
  refine ⟨fiber_bound hd cover, fiber_bound (layout := fun i => (layout i).swap) hd ?_⟩
  intro y hy x hx
  obtain ⟨i, hi, hix, hiy⟩ := cover x hx y hy
  exact ⟨i, hi, hiy, hix⟩

end CyclicCover
