module

public import DecisionCertificates.StrictCutoff.Jitter

/-! Keep the original rational step 3 / pos s. At the actual coordinate u,
the logit change is scaled by u / pos s. Its discrepancy at the selected
row is at most 3/4096. No rationality assumption on u is needed. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve.Panel

open Std Lean.Grind OrderedRing Field.IsOrdered Mass Prefix.Coefficients

attribute [local instance] Semiring.natCast

variable {ι α : Type} {n k : Nat} [Field α] [LE α] [LT α] [IsLinearOrder α]
    [LawfulOrderLT α] [OrderedRing α] (p : Panel ι α n)

private theorem ratio_bound {u s : α} (hs : 1 ≤ s) (near : Jitter.Near u s) :
    1 - 1/4096 ≤ u/s ∧ u/s ≤ 1 + 1/4096 := by
  have hp : 0 < s := by grind
  unfold Jitter.Near at near
  constructor <;> rw [← mul_le_mul_iff_of_pos_right hp,
    Field.div_mul_cancel (Preorder.ne_of_gt hp)] <;> grind

private theorem scaled_step {r m : α} {bit : Bool}
    (ratio : 1 - 1/4096 ≤ r ∧ r ≤ 1 + 1/4096)
    (step : base bit + m = base (!bit)) :
    -3/4096 ≤ base bit + r*m - base (!bit) ∧
      base bit + r*m - base (!bit) ≤ 3/4096 := by
  cases bit <;> simp [base] at step ⊢
  · rw [show m = -3 by grind]
    grind
  · rw [show m = 3 by grind]
    grind

variable [DecidableEq ι] [DecidableLT α] (E : Exp α) (u : Fin n → α) (label : Fin n → ι)

/-- Evaluate the perturbed weight matrix at each actual feature. -/
def decisions_near (x : Vec n) (i : Fin n) : Bool :=
  decide (1/4 < Label.truthAt E p.rows (p.move x) p.target (u i) (p.z i) (fun _ => 0) (label i))

theorem original_near (i : Fin n) (near : Jitter.Near (u i) (p.pos (p.selected i)))
    (ordinary : label i ∈ p.selected i :: p.rest i) :
    p.decisions_near E u label (fun _ => 0) i = p.bits (p.selected i) := by
  have h : p.move (fun _ => 0) = p.W := by
    funext r
    cases e : p.key r <;> simp [move, delta, e, p.cast.zero, Semiring.add_zero]
  unfold decisions_near
  rw [h]
  have sep := Jitter.of_fit E (p.layout i) (fit (p.pass i)) near (fun _ => 0)
    (p.bits (p.selected i)) rfl rfl (by intros; grind) (by grind)
  exact sep.ordinary_answer (label i) ordinary

theorem flips_near (near : ∀ i, Jitter.Near (u i) (p.pos (p.selected i)))
    (ordinary : ∀ i, label i ∈ p.selected i :: p.rest i) :
    Linear.Flips (fun _ => 0) (p.decisions_near E u label) p.sign p.scale := by
  intro i
  refine ⟨by unfold sign; split <;> simp, p.positive i, ?_⟩
  intro v small own
  let x := fun j => p.scale i * v j
  let s := p.pos (p.selected i)
  let r := u i / s
  have hs : 1 ≤ s := by
    have := (p.layout i).positions (p.selected i) List.mem_cons_self
    have hn : (0:α) ≤ (p.dv (p.selected i) : α) := natCast_nonneg
    grind
  have ratio : 1 - 1/4096 ≤ r ∧ r ≤ 1 + 1/4096 := ratio_bound hs (near i)
  have cancel : r * s = u i := Field.div_mul_cancel (Preorder.ne_of_gt (show 0 < s by grind))
  let change := fun k => r * p.impact x i k
  have moveEq :
      Label.truthAt E p.rows (p.move x) p.target (u i) (p.z i) (fun _ => 0) =
      Label.truthAt E p.rows p.W p.target (u i) (p.z i) change := by
    have shift (k : ι) : eval (p.move x k) (u i) (p.z i) =
        eval (p.W k) (u i) (p.z i) + change k := by
      have eq : change k = u i * p.delta x k := by
        change r * (s * p.delta x k) = _
        rw [← Semiring.mul_assoc, cancel]
      rw [eq]
      unfold eval move
      simp only
      grind
    funext y
    unfold Label.truthAt
    simp only [Semiring.add_zero, shift]
    rfl
  obtain ⟨h1, h2, h3, h4⟩ := p.face i v small own
  have bound (k : ι) (_ : k ∈ p.rest i) : change k ≤ 3 + 3/4096 := by
    have := mul_le_mul_of_nonneg_left (h3 k) (show 0 ≤ r by grind)
    exact le_trans this (by grind)
  have sep := Jitter.of_fit E (p.layout i) (fit (p.pass i)) (near i) change
    (!(p.bits (p.selected i))) (by unfold change x; rw [h1, Semiring.mul_zero])
    (by unfold change x; rw [h2, Semiring.mul_zero]) bound (scaled_step ratio h4)
  simp only [Rat.zero_add, p.original_near E u label i (near i) (ordinary i)]
  change p.decisions_near E u label x i ≠ p.bits (p.selected i)
  unfold decisions_near
  rw [moveEq, sep.ordinary_answer (label i) (ordinary i)]
  simp

/-- Distinct selected positions still force n scalar observations, even
when the coordinates are jittered and the label map is constant. -/
theorem necessary_near {t : Vec n → Fin n → Option Bool}
    (near : ∀ i, Jitter.Near (u i) (p.pos (p.selected i)))
    (ordinary : ∀ i, label i ∈ p.selected i :: p.rest i)
    (reads : Linear.Reads (fun _ => 0) k t)
    (claimed : ∀ i, ∃ b, t (fun _ => 0) i = some b)
    (sound : ∀ x i b, t x i = some b → b = p.decisions_near E u label x i) : n ≤ k :=
  Linear.certified (p.flips_near E u label near ordinary) reads claimed sound

end DecisionCertificates.StrictCutoff.Curve.Panel
