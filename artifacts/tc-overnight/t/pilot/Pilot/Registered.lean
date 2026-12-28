module

public import Pilot.Calibration
public import Pilot.Shuffle

@[expose] public section

namespace Pilot.Registered

variable {is os : List Nat}

theorem bad_iff (P : Panel 16 48 is os) :
    4 * (16 - misses 16 is) < 3 * 16 ↔ 5 ≤ misses 16 is :=
  below_target (r := 3) (d := 4) (by decide) (by decide) (Nat.le_min.mp P.possible).1

/-- Only the two six-bin histograms enter the computation. -/
theorem counts :
    draws 16 48 10 22 = 219304343511437184 ∧
    lowerTail 16 48 5 10 22 1 = 10161049974090048 ∧
    lowerTail 16 48 5 10 22 2 = 21482017224540048 := by
  decide

theorem cutoff (z : Nat) :
    20 * lowerTail 16 48 5 10 22 z ≤ draws 16 48 10 22 ↔ z ≤ 1 := by
  obtain ⟨w, one, two⟩ := counts
  constructor
  · intro hz
    by_cases low : z ≤ 1
    · exact low
    · have := lowerTail_mono 16 48 5 10 22 (a := 2) (b := z) (by omega)
      omega
  · intro low
    have := lowerTail_mono 16 48 5 10 22 low
    omega

/-- The exact CDF test can be implemented by counting reversed cross pairs. -/
theorem gate {u v : List Nat} (ord : v.Pairwise (· < ·)) :
    20 * lowerTail 16 48 5 10 22 (area u v) ≤ draws 16 48 10 22 ↔
    inversions u v ≤ 1 :=
  (cutoff _).trans (gate_iff u ord)

theorem assurance_count (P : Panel 16 48 is os) :
    assurances area is os 5 10 22 1 20 = passes inversions is os 10 22 1 := by
  rw [assurances, P.insiders, P.outsiders, Nat.one_mul]
  apply pilots_congr
  intro u _ v hv
  simp only [indicator, gate (P.sorted.sublist hv)]

/-- Universal bad-panel bound with the actual size of the draw space. -/
theorem risk (P : Panel 16 48 is os) (bad : 5 ≤ misses 16 is) :
    pilots is os 10 22 (fun _ _ => 1) = 219304343511437184 ∧
    passes inversions is os 10 22 1 ≤ 10161049974090048 ∧
    25662 * passes inversions is os 10 22 1 ≤ 1189 * draws 16 48 10 22 ∧
    20 * passes inversions is os 10 22 1 < draws 16 48 10 22 := by
  have bound := upper inversions_between P bad 10 22 1
  rw [counts.2.1] at bound
  rw [pilots_one, P.insiders, P.outsiders, counts.1]
  exact ⟨rfl, bound, by omega, by omega⟩

/-- The same bad order attains the first bound and defeats a cutoff of two
for the pair count as well as the area. -/
theorem attained :
    ∃ is os, Panel 16 48 is os ∧ misses 16 is = 5 ∧
      passes inversions is os 10 22 1 = 10161049974090048 ∧
      25662 * passes inversions is os 10 22 1 = 1189 * draws 16 48 10 22 ∧
      2360904 * passes inversions is os 10 22 2 = 231263 * draws 16 48 10 22 ∧
      20 * passes inversions is os 10 22 2 > draws 16 48 10 22 ∧
      20 * passes area is os 10 22 2 > draws 16 48 10 22 := by
  have hk : 5 ≤ 16 := by decide
  have hm : 5 ≤ 48 := by decide
  refine ⟨worstIn 16 5, worstOut 16 48 5, worst_panel hk hm, worst_misses .., ?_⟩
  have same (stat : Statistic) (hs : Between stat) (a : Nat) :
      passes stat (worstIn 16 5) (worstOut 16 48 5) 10 22 a =
      lowerTail 16 48 5 10 22 a := worst_distribution hs hk hm 10 22 (indicator a)
  rw [same _ inversions_between 1, same _ inversions_between 2, same _ area_between 2,
    counts.1, counts.2.1, counts.2.2]
  decide

private theorem protocol (P : Panel 16 48 is os) :
    ∃ c : Nat, 0 < c ∧ (orders (is ++ os)).length = c * draws 16 48 10 22 ∧
      ∀ a, approved is os 10 22 a = c * passes inversions is os 10 22 a := by
  have hd := P.ranks.symm.nodup List.nodup_range
  have h := shuffle_counts hd (s := 10) (t := 22)
    (by rw [P.insiders]; decide) (by rw [P.outsiders]; decide)
  rwa [P.insiders, P.outsiders] at h

/-- Sharp bound when both prefixes are taken from one uniform permutation. -/
theorem shuffle_risk (P : Panel 16 48 is os) (bad : 5 ≤ misses 16 is) :
    25662 * approved is os 10 22 1 ≤ 1189 * (orders (is ++ os)).length ∧
    20 * approved is os 10 22 1 < (orders (is ++ os)).length := by
  obtain ⟨c, pos, size, pass⟩ := protocol P
  obtain ⟨_, _, bound, strict⟩ := risk P bad
  rw [pass, size, Nat.mul_left_comm 25662 c, Nat.mul_left_comm 1189 c, Nat.mul_left_comm 20 c]
  exact ⟨Nat.mul_le_mul_left c bound, Nat.mul_lt_mul_of_pos_left strict pos⟩

theorem shuffle_attained :
    ∃ is os, Panel 16 48 is os ∧ misses 16 is = 5 ∧
      25662 * approved is os 10 22 1 = 1189 * (orders (is ++ os)).length ∧
      20 * approved is os 10 22 2 > (orders (is ++ os)).length := by
  obtain ⟨is, os, P, bad, _, eq, _, excess, _⟩ := attained
  obtain ⟨c, pos, size, pass⟩ := protocol P
  refine ⟨is, os, P, bad, ?_⟩
  rw [pass, pass, size, Nat.mul_left_comm 25662 c, Nat.mul_left_comm 1189 c,
    Nat.mul_left_comm 20 c, eq]
  exact ⟨rfl, Nat.mul_lt_mul_of_pos_left excess pos⟩

end Pilot.Registered
