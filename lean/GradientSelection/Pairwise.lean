module

public import GradientSelection.Pairwise.SharedEmbedding

/-!
# Sharp pairwise cosine gap

For fixed residual radii and a fixed latent dot, the actual affine gradient
cosine gap has the two attained endpoints from Theorem `thm:paired-cosine`.
The relation `observed` can specify every other entry of the latent Gram.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace

variable {ι V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace V] [CompleteSpace H]

/-- The manuscript's sharp pairwise cosine gap. Its feasible values are scores
of actual affine gradients. The supplied family witnesses feasibility, and both
endpoint realizations preserve all additionally observed latent dots. -/
theorem sharp_pairwise_cosine_gap (X : ι → V) (observed : ι → ι → Prop) (i j : ι)
    (L R : AffineRow V H) (m : H) (hm : ‖m‖ = 1)
    (hL : 0 < ‖L.visible‖) (hR : 0 < ‖R.visible‖) :
    let values := gapValues X observed i j fun x y =>
      normalizedDot (L.gradient x) m - normalizedDot (R.gradient y) m
    let d := L.normalizer (X i)
    let e := R.normalizer (X j)
    let center := ⟪L.visible, m⟫_ℝ/d - ⟪R.visible, m⟫_ℝ/e
    let radius := correction (X i) (X j) (L.pullback m) (R.pullback m) d e
    IsLeast values (center - radius) ∧ IsGreatest values (center + radius) := by
  dsimp only
  let d := L.normalizer (X i)
  let e := R.normalizer (X j)
  let a := ⟪L.visible, m⟫_ℝ
  let b := ⟪R.visible, m⟫_ℝ
  have hvalues : gapValues X observed i j (fun x y =>
      normalizedDot (L.gradient x) m - normalizedDot (R.gradient y) m) =
      gapValues X observed i j (fixedGap a b d e (L.pullback m) (R.pullback m)) := by
    rw [gapValues_eq_common_orbit, gapValues_eq_common_orbit]
    congr 1
    funext Q
    exact congrArg₂ (· - ·) (L.score_at_radius m hm (X i) _ (Q.norm_map _))
      (R.score_at_radius m hm (X j) _ (Q.norm_map _))
  rw [hvalues]
  exact fixed_normalizer_gap X observed i j a b d e (L.normalizer_pos hL _) (R.normalizer_pos hR _)
    (L.pullback m) (R.pullback m)

end GradientSelection.Pairwise
