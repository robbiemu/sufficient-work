module

public import CyclicCover.Challenge

/-! Project equally spaced starts even when the coarse grid cuts the spacing. -/

@[expose] public section

namespace CyclicCover

theorem add_offset {d : Nat} (hd : 0 < d) (start x : Nat) :
    (start + offset d start x) % d = x % d := by
  have hs := Nat.mod_lt start hd
  rw [offset, Nat.add_mod_mod, ← Nat.mod_add_mod]
  rw [show start % d + (x + (d - start % d)) = x + d by omega, Nat.add_mod_right]

/-- Equivalence with taking the first width cells, in cyclic order. -/
theorem inside_iff {d w s x : Nat} (hd : 0 < d) :
    Inside d w s x ↔ ∃ r, r < w ∧ (s + r) % d = x % d := by
  refine ⟨fun h => ⟨offset d s x, h, add_offset hd s x⟩, ?_⟩
  rintro ⟨r, hr, heq⟩
  have hs := Nat.mod_lt s hd
  have he : (s % d + r) % d = x % d := by rw [Nat.mod_add_mod, heq]
  unfold Inside offset
  rw [← Nat.add_mod_eq_add_mod_right _ he,
      show s % d + r + (d - s % d) = r + d by omega, Nat.add_mod_right]
  exact Nat.lt_of_le_of_lt (Nat.mod_le r d) hr

/-- Start at the cell containing j/n of a turn. -/
def phase (d n j : Nat) : Nat := j * d / n % d

/-- Use the last of n subcells of the coarse cell x. -/
def sample (n x : Nat) : Nat := n * x + (n - 1)

theorem phase_mod (d n j : Nat) : phase d n (j % n) = phase d n j := by
  unfold phase
  rw [← Nat.mul_mod_mul_right, Nat.mod_mul_right_div_self, Nat.mod_mod]

/-- At a last subcell, dividing the start and the offset separately
has no carry. Thus every fine hit projects to a coarse hit. -/
theorem project_hit {d n j w x r : Nat} (hd : 0 < d) (hn : 0 < n)
    (hr : r < w * n)
    (heq : (j * d + r) % (d * n) = sample n x % (d * n)) :
    Inside d w (phase d n j) x := by
  have last : n - 1 < n := by omega
  have hmod := congrArg (· % n) heq
  simp only [Nat.mod_mul_left_mod, sample, Nat.mul_add_mod, Nat.mod_eq_of_lt last] at hmod
  have hdiv : n ∣ j * d + r + 1 := by
    apply Nat.dvd_of_mod_eq_zero
    rw [← Nat.mod_add_mod, hmod, Nat.sub_add_cancel hn, Nat.mod_self]
  have coarse := congrArg (· / n) heq
  simp only [Nat.mod_mul_left_div_self, Nat.add_div_of_dvd_add_add_one hdiv,
    sample, Nat.mul_add_div hn, Nat.div_eq_of_lt last, Nat.add_zero] at coarse
  refine (inside_iff hd).mpr ⟨r / n, (Nat.div_lt_iff_lt_mul hn).mpr hr, ?_⟩
  rw [phase, Nat.mod_add_mod]
  exact coarse

end CyclicCover
