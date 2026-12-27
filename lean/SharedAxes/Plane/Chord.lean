module

public import SharedAxes.Plane.Frontier
public import Mathlib.Analysis.Convex.Function
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Strict concavity makes every interior deterministic point more expensive
than time sharing. Normalize both coordinate increases by their endpoint rises. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Set

variable {m n k : ℕ}

def line (f : ℝ → ℝ) (w t : ℝ) := f 0 + t * (f w - f 0)

def share (f : ℝ → ℝ) (w y : ℝ) := (y - f 0) / (f w - f 0)

variable {f g : ℝ → ℝ} {w : ℝ}

theorem rise (hw : 0 < w) (hf : StrictMonoOn f (Icc 0 w)) : 0 < f w - f 0 :=
  sub_pos.mpr (hf (left_mem_Icc.mpr hw.le) (right_mem_Icc.mpr hw.le) hw)

theorem share_mono (hw : 0 < w) (hf : StrictMonoOn f (Icc 0 w)) :
    Monotone (share f w) :=
  fun _ _ h ↦ div_le_div_of_nonneg_right (sub_le_sub h le_rfl) (rise hw hf).le

theorem line_le (hw : 0 < w) (hf : StrictMonoOn f (Icc 0 w)) {t y : ℝ} :
    line f w t ≤ y ↔ t ≤ share f w y := by
  rw [line,share,le_div_iff₀ (rise hw hf)]
  constructor <;> intro h <;> linarith only [h]

theorem line_increasing (hw : 0 < w) (hf : StrictMonoOn f (Icc 0 w)) :
    StrictMono (line f w) :=
  fun _ _ h ↦ add_lt_add_right (mul_lt_mul_of_pos_right h (rise hw hf)) _

private theorem above {x : ℝ} (hw : 0 < w) (hf : StrictMonoOn f (Icc 0 w))
    (hc : StrictConcaveOn ℝ (Icc 0 w) f) (hx : x ∈ Ioo 0 w) :
    x / w < share f w (f x) := by
  have u := div_pos hx.1 hw
  have v := sub_pos.mpr ((div_lt_one hw).mpr hx.2)
  have h := hc.2 (left_mem_Icc.mpr hw.le) (right_mem_Icc.mpr hw.le) hw.ne v u (by ring)
  simp only [smul_eq_mul,mul_zero,zero_add,div_mul_cancel₀ _ hw.ne'] at h
  rw [share,lt_div_iff₀ (rise hw hf)]
  linarith only [h]

/-- The strict normalized gap holds also at one-zero singular spectra. -/
theorem strict_chord {R : ℝ → ℝ → Prop} (h : Frontier R f g w)
    (hw : 0 < w) (hf : StrictConcaveOn ℝ (Icc 0 w) f)
    (hg : StrictConcaveOn ℝ (Icc 0 w) g) {x : ℝ} (hx : x ∈ Ioo 0 w) :
    1 < share f w (f (w-x)) + share g w (g x) := by
  have ho : w - x ∈ Ioo 0 w := ⟨sub_pos.mpr hx.2, sub_lt_self w hx.1⟩
  calc
    (1:ℝ) = (w-x) / w + x / w := by rw [← add_div, sub_add_cancel, div_self hw.ne']
    _ < _ := add_lt_add (above hw h.left hf ho) (above hw h.right hg hx)

theorem chord_bound {R : ℝ → ℝ → Prop} (h : Frontier R f g w)
    (hw : 0 < w) (hf : StrictConcaveOn ℝ (Icc 0 w) f)
    (hg : StrictConcaveOn ℝ (Icc 0 w) g) {r s : ℝ} (hrs : R r s) :
    1 ≤ share f w r + share g w s := by
  obtain ⟨x,hx,h₁,h₂⟩ := h.dominate r s hrs
  apply le_trans _ (add_le_add (share_mono hw h.left h₁) (share_mono hw h.right h₂))
  rcases hx.1.eq_or_lt with h₀|h₀
  · rw [← h₀, sub_zero]
    simp [share, (rise hw h.left).ne']
  rcases hx.2.eq_or_lt with he|he
  · rw [he, sub_self]
    simp [share, (rise hw h.right).ne']
  exact (strict_chord h hw hf hg ⟨h₀,he⟩).le

theorem segment_dominates {R : ℝ → ℝ → Prop} (h : Frontier R f g w)
    (hw : 0 < w) {r s : ℝ} (hr : f 0 ≤ r) (hs : g 0 ≤ s)
    (hl : 1 ≤ share f w r + share g w s) :
    ∃ t ∈ Icc (0:ℝ) 1, line f w (1-t) ≤ r ∧ line g w t ≤ s := by
  have hu : 0 ≤ share f w r := div_nonneg (sub_nonneg.mpr hr) (rise hw h.left).le
  have hv : 0 ≤ share g w s := div_nonneg (sub_nonneg.mpr hs) (rise hw h.right).le
  refine ⟨min 1 (share g w s),⟨le_min zero_le_one hv,min_le_left _ _⟩,
    (line_le hw h.left).mpr ?_, (line_le hw h.right).mpr (min_le_right _ _)⟩
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add']
  exact le_min (sub_le_self _ hu) (sub_le_iff_le_add'.mpr hl)

end SharedAxes.Plane
