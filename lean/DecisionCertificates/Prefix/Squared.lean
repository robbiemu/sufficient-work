module

public import DecisionCertificates.Prefix.Proof

/-! An exact squared error bound produces a rational C2 band without taking
a square root. The caller still has to establish the bound for its summary.
The scaled test below models the arithmetic of replay_tc_c2_packed.py. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Squared

/-- Distance to the nearer finite cell boundary, including saturated cells. -/
def margin (c : Rat) : Rat :=
  let q := code c
  let left := c - ((q : Rat) - 1 / 2)
  let right := (q : Rat) + 1 / 2 - c
  if q = -3 then right else if q = 3 then left else min left right

theorem strictMargin_iff_lt {c r : Rat} :
    (Band.mk c r).StrictMargin ↔ 0 ≤ r ∧ r < margin c := by
  unfold Band.StrictMargin margin
  grind

def radius (m s : Rat) : Rat := (m ^ 2 + s) / (2 * m)

private theorem sq_nonneg (a : Rat) : 0 ≤ a ^ 2 := by
  rcases Rat.nonneg_total a with h | h
  · exact Rat.pow_nonneg h
  · have : 0 ≤ (-a) ^ 2 := Rat.pow_nonneg h
    grind

/-- Completing the square gives 2md ≤ m² + d² ≤ m² + s. -/
theorem le_radius {d m s : Rat} (hm : 0 < m) (hs : d ^ 2 ≤ s) :
    d ≤ radius m s := by
  unfold radius
  rw [← Rat.not_lt, Rat.div_lt_iff (Rat.mul_pos (by decide) hm)]
  have := sq_nonneg (d - m)
  grind

theorem radius_contains {c x m s : Rat} (hm : 0 < m) (hs : (x - c) ^ 2 ≤ s) :
    (Band.mk c (radius m s)).Contains x := by
  have hu := le_radius hm hs
  have hl := le_radius (d := c - x) (s := s) hm (by grind)
  unfold Band.Contains
  grind

/-- Any positive lower bound on the finite clearance suffices. -/
theorem radius_strictMargin {c m s : Rat} (hm : 0 < m) (hc : m ≤ margin c)
    (hs : 0 ≤ s) (hlt : s < m ^ 2) : (Band.mk c (radius m s)).StrictMargin := by
  have hr : radius m s < m := by
    apply (Rat.div_lt_iff (Rat.mul_pos (by decide) hm)).mpr
    grind
  exact strictMargin_iff_lt.mpr ⟨le_radius hm (by grind), by grind⟩

def Passes (c s : Rat) : Prop := 0 ≤ s ∧ 0 < margin c ∧ s < margin c ^ 2

instance (c s : Rat) : Decidable (Passes c s) := by
  unfold Passes
  infer_instance

/-- A failed test returns a zero-width band at a tie, forcing abstention.
The same pair (1/2, 0) can be supplied at a sketch cap. -/
def band (c s : Rat) : Band :=
  if Passes c s then ⟨c, radius (margin c) s⟩ else ⟨1 / 2, 0⟩

theorem strictMargin_iff {c s : Rat} : (band c s).StrictMargin ↔ Passes c s := by
  unfold band
  split
  · rename_i h
    refine ⟨fun _ => h, ?_⟩
    rintro ⟨hs, hm, hlt⟩
    exact radius_strictMargin hm Rat.le_refl hs hlt
  · rename_i h
    simp only [h, iff_false]
    decide +kernel

theorem contains {c s x : Rat} (h : Passes c s) (hs : (x - c) ^ 2 ≤ s) :
    (band c s).Contains x := by
  rw [band, ite_eq_left h]
  exact radius_contains h.2.1 hs

theorem code_eq {c s x : Rat} (h : Passes c s) (hs : (x - c) ^ 2 ≤ s) :
    code x = code c := by
  have heq := code_eq_of_strictMargin (contains h hs) (strictMargin_iff.mpr h)
  rw [band, ite_eq_left h] at heq
  exact heq

/-- Boundary gap in units of 1/(2n), using the same clipped code. -/
def gap (a n : Rat) : Rat :=
  let q := code (a / n)
  let left := 2 * a - (2 * (q : Rat) - 1) * n
  let right := (2 * (q : Rat) + 1) * n - 2 * a
  if q = -3 then right else if q = 3 then left else min left right

private theorem mul_min {k : Rat} (hk : 0 < k) (x y : Rat) :
    min x y * k = min (x * k) (y * k) := by
  have := Rat.mul_lt_mul_right (a := y) (b := x) hk
  grind

theorem gap_eq (a : Rat) {n : Rat} (hn : 0 < n) :
    gap a n = margin (a / n) * (2 * n) := by
  have hd := Rat.div_mul_cancel (a := a) (Rat.ne_of_gt hn)
  have hp : 0 < 2 * n := Rat.mul_pos (by decide) hn
  dsimp only [gap, margin]
  split
  · grind
  · split
    · grind
    · rw [mul_min hp]
      congr 1 <;> grind

/-- The packed screen requires a positive gap even for zero squared error.
Here a, n and s are the numerator, base and squared error numerator. -/
theorem packed_iff (a : Rat) {n s : Rat} (hn : 0 < n) (hs : 0 ≤ s) :
    Passes (a / n) (s / n ^ 2) ↔ 0 < gap a n ∧ 4 * s < gap a n ^ 2 := by
  have hn2 : 0 < n ^ 2 := Rat.pow_pos hn
  have hs' : 0 ≤ s / n ^ 2 := by
    rw [← Rat.not_lt, Rat.div_lt_iff hn2, Rat.zero_mul]
    grind
  unfold Passes
  rw [gap_eq a hn, Rat.mul_pos_iff_of_pos_right (Rat.mul_pos (by decide) hn),
      Rat.div_lt_iff hn2]
  grind

def sketch (center square : Next) : Sketch :=
  fun p => band (center p) (square p)

/-- The numerical obligation is needed only at successful tests reached
after the first direct code, with the exact same frozen prefix. -/
def Sound (full center square : Next) (d : Nat) : Prop :=
  ∀ k, 0 < k → k < d → PassedBefore full (sketch center square) k →
    let p := dense full k
    Passes (center p) (square p) → (full p - center p) ^ 2 ≤ square p

theorem enclosesFullGram {full center square : Next} {d : Nat}
    (hs : Sound full center square d) :
    EnclosesFullGram full (sketch center square) d := by
  intro k hk hd hp p hm
  have h := strictMargin_iff.mp hm
  exact contains h (hs k hk hd hp h)

theorem screen_certified {full center square : Next} {d : Nat} {first : Rat}
    (hfirst : full [] = first) (hs : Sound full center square d) :
    let estimate := sketch center square
    let p := screen first estimate d
    Certified full estimate d p ∧
      ∀ k, k ≤ p.length → fallback full d k p = dense full d :=
  solve.2 full _ d first hfirst (enclosesFullGram hs)

/-- Saturation on both sides, equality at the boundary, a singleton tie
and a malformed squared error. -/
theorem boundaries :
    (band (-8) 30).StrictMargin ∧ (band 8 30).StrictMargin ∧
    ¬ (band 8 (121 / 4)).StrictMargin ∧ ¬ (band (1 / 2) 0).StrictMargin ∧
    ¬ (band 0 (-1)).StrictMargin := by decide +kernel

/-- The intervals [51/22, 3] and [51/22, 111/46] in the two-column
example of drafts/tc-directional-prefix.md stop at different prefixes. -/
theorem two_columns :
    let coarse := sketch (fun _ => 117 / 44) (fun _ => 225 / 44 ^ 2)
    let fine := sketch (fun _ => 1197 / 506) (fun _ => 576 / 506 ^ 2)
    screen (1 / 4) coarse 2 = [0] ∧ screen (1 / 4) fine 2 = [0, 2] ∧
      (fine [0]).Contains (51 / 22) := by
  dsimp only [Band.Contains]
  decide +kernel

end DecisionCertificates.Prefix.Squared
