module

public import AngleGate.Bound

/-! Explicit positive and negative decisions at an undecided prefix. -/

@[expose] public section

namespace AngleGate

theorem rejectExample {B T : Int} (s : Stage)
    (hb : 0 < B) (ht : 0 < T) (ok : Valid s) :
    ∃ t : Tail, Aligned s t ∧ answer B T s t = false := by
  obtain ⟨a,d,v⟩ := s
  simp only [Valid] at ok
  obtain ⟨hd,hv⟩ := ok
  by_cases h : v = 0
  · subst v
    -- Increase the squared norm with no change to the dot.
    refine ⟨⟨1,0,B*(a*a)⟩, ?_, ?_⟩
    · have := Int.mul_nonneg (Int.le_of_lt hb) (square a)
      simp [Aligned, Compatible, this]
    · have h₁ := Int.mul_nonneg (Int.le_of_lt hb) (square a)
      have h₂ := Int.mul_nonneg (show 0 ≤ T-1 by omega) h₁
      have h₃ := Int.mul_pos ht hd
      simp [answer, exact]
      grind
  · -- Cancel the visible dot with a multiple of the hidden query.
    refine ⟨⟨v,-a*v,a*a*v⟩, ?_, ?_⟩
    · have := Int.mul_nonneg (square a) hv
      simp only [Aligned, Compatible]
      grind
    · simp only [answer, exact, decide_eq_false_iff_not]
      grind

private theorem smallVisible {B T a d v : Int}
    (hb : 0 < B) (ht : 0 < T) (hd : 0 < d) (ha : a ≤ 0)
    (excess : T < B*v) :
    ∃ t : Tail, Aligned ⟨a,d,v⟩ t ∧ answer B T ⟨a,d,v⟩ t = true := by
  have hv : 0 < v := by
    by_cases h : 0 < v
    · exact h
    · have := Int.mul_nonneg (Int.le_of_lt hb) (show 0 ≤ -v by omega)
      grind
  let w := 1+T*d-2*B*a
  have cost := Int.mul_pos ht hd
  have cross := Int.mul_nonneg (show 0 ≤ B-1 by omega) (show 0 ≤ -a by omega)
  have hw : 0 < w := by unfold w; grind
  have hbig : 0 < a+w := by unfold w; grind
  have hwv := Int.mul_nonneg (show 0 ≤ v-1 by omega) (Int.le_of_lt hw)
  have hwv' : 0 < v*w := Int.mul_pos hv hw
  refine ⟨⟨1,w*v,w*w*v⟩, ?_, ?_⟩
  · have := Int.mul_nonneg (square w) (Int.le_of_lt hv)
    simp only [Aligned, Compatible]
    grind
  · simp only [answer, exact, decide_eq_true_eq]
    constructor
    · grind
    · have h₁ := Int.mul_nonneg (show 0 ≤ B*v-T-1 by omega)
        (Int.mul_nonneg (square w) (Int.le_of_lt hv))
      have h₂ := Int.mul_nonneg (show 0 ≤ v*w-1 by omega) (Int.le_of_lt cost)
      have h₃ := Int.mul_nonneg (Int.le_of_lt hb) (square a)
      have eq : w*v*(w+2*B*a) = w*v*(1+T*d) := by unfold w; grind
      grind

theorem acceptExample {B T : Int} (s : Stage)
    (hb : 0 < B) (ht : 0 < T) (ok : Valid s) (no : reject B T s = false) :
    ∃ t : Tail, Aligned s t ∧ answer B T s t = true := by
  obtain ⟨a,d,v⟩ := s
  simp only [Valid] at ok
  obtain ⟨hd,hv⟩ := ok
  have ex : T*d < B*(max a 0 * max a 0 + v*d) := by
    simp [reject, hb, ht, hd, hv] at no
    exact no
  by_cases h : 0 < a
  · -- Equality in the two-block bound at a positive dot.
    rw [Int.max_eq_left (Int.le_of_lt h)] at ex
    have hx := Int.add_pos_of_pos_of_nonneg (Int.mul_pos h h)
      (Int.mul_nonneg hv (Int.le_of_lt hd))
    refine ⟨⟨a,d*v,d*d*v⟩, ?_, ?_⟩
    · have := Int.mul_nonneg (square d) hv
      simp only [Aligned, Compatible]
      grind
    · have := Int.mul_lt_mul_of_pos_right ex hx
      simp only [answer, exact, decide_eq_true_eq]
      grind
  · have ha : a ≤ 0 := by omega
    rw [Int.max_eq_right ha, Int.zero_mul, Int.zero_add] at ex
    apply smallVisible hb ht hd ha
    exact Int.lt_of_mul_lt_mul_left (a := d) (by grind) (Int.le_of_lt hd)

theorem sharp : SharpChallenge := by
  intro B T s hb ht ok
  refine ⟨⟨fun yes _ cs => sound yes cs, ?_⟩,
    rejectExample s hb ht ok, acceptExample s hb ht ok⟩
  intro nonePass
  cases h : reject B T s with
  | true => rfl
  | false =>
    obtain ⟨t, good, yes⟩ := acceptExample s hb ht ok h
    have := nonePass t good.1
    simp [yes] at this

end AngleGate
