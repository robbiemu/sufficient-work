module

public import Pilot.Sharp

@[expose] public section

namespace Pilot

variable {k m h : Nat} {is os : List Nat} {stat : Statistic}

theorem Panel.possible (P : Panel k m is os) : misses k is ≤ min k m := by
  apply Nat.le_min.mpr
  constructor
  · exact Nat.le_trans List.countP_le_length (Nat.le_of_eq P.insiders)
  · rw [← P.balance]
    exact Nat.le_trans List.countP_le_length (Nat.le_of_eq P.outsiders)

/-- First miss count strictly below the target recall `r/d`. -/
def firstBad (k r d : Nat) : Nat := k * (d-r) / d + 1

theorem below_target {r d : Nat} (hr : r ≤ d) (hd : 0 < d) (hh : h ≤ k) :
    d * (k-h) < r * k ↔ firstBad k r d ≤ h := by
  rw [firstBad, Nat.succ_le_iff, Nat.div_lt_iff_lt_mul hd, Nat.mul_sub, Nat.mul_sub,
    Nat.mul_comm k d, Nat.mul_comm k r, Nat.mul_comm h d]
  have misses_le := Nat.mul_le_mul_left d hh
  have target_le := Nat.mul_le_mul_right k hr
  omega

theorem Panel.automatic (P : Panel k m is os) {r d : Nat} (hr : r ≤ d) (hd : 0 < d)
    (empty : min k m < firstBad k r d) :
    r*k ≤ d * (k - misses k is) := by
  have hk := (Nat.le_min.mp P.possible).1
  exact Nat.le_of_not_gt (fun wrong => Nat.not_le_of_lt empty
    (Nat.le_trans ((below_target hr hd hk).mp wrong) P.possible))

theorem lowerTail_mono (k m h s t : Nat) {a b : Nat} (hab : a ≤ b) :
    lowerTail k m h s t a ≤ lowerTail k m h s t b := by
  apply total_mono
  intro x _
  apply Nat.mul_le_mul_left
  apply total_mono
  intro y _
  apply Nat.mul_le_mul_left
  exact indicator_mono hab _

/-- Test the exact lower tail at the observed statistic against risk `r/d`. -/
def assurances (stat : Statistic) (is os : List Nat) (h s t r d : Nat) : Nat :=
  pilots is os s t fun u v =>
    indicator (r * draws is.length os.length s t)
      (d * lowerTail is.length os.length h s t (stat u v))

private theorem cutoff (Q : Nat → Prop) [DecidablePred Q] (b : Nat) :
    (∀ z, z ≤ b → ¬Q z) ∨ ∃ a, Q a ∧ ∀ z, z ≤ b → Q z → z ≤ a := by
  induction b with
  | zero =>
    by_cases q : Q 0
    · exact Or.inr ⟨0, q, fun _ hz _ => hz⟩
    · exact Or.inl (fun _ hz => (Nat.eq_zero_of_le_zero hz).symm ▸ q)
  | succ b ih =>
    by_cases q : Q (b+1)
    · exact Or.inr ⟨b+1, q, fun _ hz _ => hz⟩
    · have drop : ∀ z, z ≤ b+1 → Q z → z ≤ b := by
        intro z hz hq
        exact (Nat.le_or_eq_of_le_succ hz).resolve_right (fun he => q (Eq.mp (congrArg Q he) hq))
      rcases ih with none | ⟨a, qa, greatest⟩
      · exact Or.inl (fun z hz hq => none z (drop z hz hq) hq)
      · exact Or.inr ⟨a, qa, fun z hz hq => greatest z (drop z hz hq) hq⟩

private theorem stat_bound (hs : Between stat) (P : Panel k m is os)
    {u v : List Nat} (hu : u.Sublist is) (hv : v.Sublist os) : stat u v ≤ k*m := by
  have left : u.length ≤ k := Nat.le_trans hu.length_le (Nat.le_of_eq P.insiders)
  have right : v.length ≤ m := Nat.le_trans hv.length_le (Nat.le_of_eq P.outsiders)
  have hitsBound : inversions u v ≤ total v (fun _ => u.length) :=
    total_mono (fun _ _ => List.countP_le_length)
  rw [total_const, Nat.mul_comm] at hitsBound
  exact Nat.le_trans (hs u v (P.sorted.sublist hv)).2
    (Nat.le_trans hitsBound (Nat.mul_le_mul left right))

/-- False assurances per fixed bad panel, including discrete CDF jumps and
the case where no value can pass. Divide by `d * draws k m s t` when positive. -/
theorem calibrated (hs : Between stat) (P : Panel k m is os) (bad : h ≤ misses k is)
    (s t r d : Nat) :
    d * assurances stat is os h s t r d ≤ r * draws k m s t := by
  rw [assurances, P.insiders, P.outsiders]
  rcases cutoff (fun z => d * lowerTail k m h s t z ≤ r * draws k m s t) (k*m)
    with none | ⟨a, ok, greatest⟩
  · have noDraw : pilots is os s t
        (fun u v => indicator (r * draws k m s t) (d * lowerTail k m h s t (stat u v))) =
        pilots is os s t (fun _ _ => 0) := by
      apply pilots_congr
      intro u hu v hv
      exact ite_eq_right (none _ (stat_bound hs P hu hv))
    rw [noDraw]
    simp [pilots, total_const]
  · refine Nat.le_trans (Nat.mul_le_mul_left d ?_) ok
    refine Nat.le_trans ?_ (upper hs P bad s t a)
    apply pilots_mono
    intro u hu v hv
    unfold indicator
    split
    · next accepted => simp [greatest _ (stat_bound hs P hu hv) accepted]
    · exact Nat.zero_le _

end Pilot
