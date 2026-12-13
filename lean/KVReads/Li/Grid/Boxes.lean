module

public import KVReads.Li.Grid.Budget
public import KVReads.Li.Marks.Basic

/-! # Local marks and the exact test

A proposed row carries one local uniform. A single head compares it
with w / τ / c, without clipping that expression. A two-unit weight
enclosure buys one local unit after the change of scale. -/

@[expose] public section

namespace KVReads.Li.Grid

open Halfspace (precision)

variable {B m H : ℕ}

def digits (p l : ℕ) (a : Level) := l + 2*p + a.k.size + 1

def box (δ : ℚ) (a : Level) (c : ℚ) (p l : ℕ) : ℚ × ℚ :=
  let y := Weight.interval δ (digits p l a)
  (y.1 / a.threshold p / c, y.2 / a.threshold p / c)

theorem box_bounds {δ : ℚ} (hδ : 0 ≤ δ) {a : Level} (ha : a.Valid)
    {c : ℚ} (hc : 0 < c) (p l : ℕ) :
    let t := Weight.exactWeight δ / (a.threshold p:ℝ) / (c:ℝ)
    ((box δ a c p l).1:ℝ) ≤ t ∧ t ≤ ((box δ a c p l).2:ℝ) := by
  have hτ := (Rat.cast_pos (K := ℝ)).mpr (Level.positive ha p)
  have hcap := (Rat.cast_pos (K := ℝ)).mpr hc
  obtain ⟨hl,hu⟩ := Weight.enclosure hδ (digits p l a)
  dsimp only [box]
  simp only [Rat.cast_div]
  exact ⟨div_le_div_of_nonneg_right (div_le_div_of_nonneg_right hl hτ.le) hcap.le,
    div_le_div_of_nonneg_right (div_le_div_of_nonneg_right hu hτ.le) hcap.le⟩

theorem box_width {a : Level} (ha : a.Valid) {C : ℕ} (hC : 0 < C) (δ : ℚ) (p l : ℕ) :
    let y := box δ a ((C:ℚ)/2^p) p l
    y.2 - y.1 ≤ 1 / (2:ℚ)^l := by
  obtain ⟨hs,hk⟩ := ha
  dsimp only [box]
  rw [← sub_div, ← sub_div, Weight.interval_width]
  calc
    _ = ((a.k:ℚ) / (2^a.k.size * a.s * C)) / 2^l := by
      rw [digits, two_mul, pow_add, pow_add, pow_add, pow_add, Level.threshold]
      field_simp
    _ ≤ _ := by
      apply div_le_div_of_nonneg_right _ (by positivity)
      rw [div_le_one (by positivity)]
      exact_mod_cast (Nat.lt_size_self a.k).le.trans
        ((Nat.le_mul_of_pos_right _ hs).trans (Nat.le_mul_of_pos_right _ hC))

/-- The reader supplies a rational box on demand, using one original score. -/
def boxesAt (s : Scores B m H) (v : Summary B H) (g : Grid H) (j : Fin B) (c : ℚ) :
    Marks.Boxes m H :=
  fun l i h => box (v.shift h - s h (j,i)) (g h) c (precision (B*m)) l

def boxes (s : Scores B m H) (v : Summary B H) (g : Grid H) (j : Fin B) : Marks.Boxes m H :=
  boxesAt s v g j (cap v g (precision (B*m)) j)

variable [NeZero B] [NeZero m]

noncomputable def cut (s : Scores B m H) (g : Grid H) (j : Fin B) (i : Fin m) (h : Fin H) :=
  weights s h (j,i) / ((g h).threshold (precision (B*m)):ℝ)

theorem valid_boxes [NeZero H] {s : Scores B m H} {v : Summary B H} {g : Grid H}
    (hv : Sound s v) (hg : Valid g) (j : Fin B) {w : ℕ} (hw : precision (B*m) ≤ w) :
    Marks.Valid (cap v g (precision (B*m)) j) w (cut s g j) (boxes s v g j) := by
  let p := precision (B*m)
  have hc := cap_pos hg hv.positive p j
  have hh := survival_size v g p j
  have hpow := Nat.pow_le_pow_right (by decide : 0 < 2) hw
  refine ⟨hc, cap_unit .., hh.1.trans hpow, hh.2.trans hpow, covers hv hg j, ?_, ?_, ?_⟩
  · intro l i h
    rw [boxes, boxesAt, hv.exact]
    exact (box_bounds (deficit_nonneg s h (j,i)) (hg h) hc p l).1
  · intro l i h
    rw [boxes, boxesAt, hv.exact]
    exact (box_bounds (deficit_nonneg s h (j,i)) (hg h) hc p l).2
  · intro l i h
    have hC : 0 < capNum v g p j := by
      rw [cap, lt_div_iff₀ (by positivity), zero_mul] at hc
      exact_mod_cast hc
    exact box_width (hg h) hC (v.shift h - s h (j,i)) p l

end KVReads.Li.Grid
