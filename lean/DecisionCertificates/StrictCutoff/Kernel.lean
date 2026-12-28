module

public import DecisionCertificates.StrictCutoff.KernelChallenge

/-! Compose logit, exponential, normalization, positive reduction, gain
and endpoint calculations. This is an arithmetic theorem, with no claim
about the compiler, format decoding or the success of resource limits. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Guard

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Overlap Mass Inflation

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
    [LawfulOrderLT α] [OrderedRing α] {rows : List ι} {d : Nat}
    {W : ι → Vec α} {x v : Vec α} {y : ι} {r : α → α}
    {p : Trace ι α} {s : Reading α} {lo hi : α}

private theorem exp_sum (E : Exp α) (z : ι → α) (hy : y ∈ rows) :
    0 < total rows (fun i => E.exp (z i)) := by
  suffices ∀ l : List ι, l ≠ [] → 0 < total l (fun i => E.exp (z i)) from
    this rows (by intro he; simp [he] at hy)
  intro l
  induction l with
  | nil => intro h; exact False.elim (h rfl)
  | cons i l ih =>
    intro _
    have h : 0 ≤ total l (fun j => E.exp (z j)) := by
      by_cases empty : l = []
      · subst l; exact le_refl _
      · exact le_of_lt (ih empty)
    change 0 < E.exp (z i) + total l (fun j => E.exp (z j))
    have := E.pos (z i)
    grind

/-- An arbitrary finite anchor may be subtracted from all original logits.
No claim that the computed maximum was the true maximum is necessary. -/
theorem shift (E : Exp α) (z : ι → α) (m : α) :
    normalize rows (fun i => E.exp (z i - m)) = normalize rows (fun i => E.exp (z i)) := by
  have he (i : ι) : E.exp (z i - m) = E.exp (z i) * E.exp (-m) := by
    rw [← E.add, show z i - m = z i + -m by grind]
  have scale : total rows (fun i => E.exp (z i - m)) =
      total rows (fun i => E.exp (z i)) * E.exp (-m) := by
    induction rows with
    | nil => simp [total, Semiring.zero_mul]
    | cons i l ih =>
      change E.exp (z i - m) + total l _ = (E.exp (z i) + total l _) * _
      rw [ih, he, Semiring.right_distrib]
  funext i
  rw [normalize, normalize, scale, he, Field.div_eq_mul_inv, Field.div_eq_mul_inv, Field.inv_mul]
  have := Field.mul_inv_cancel (Preorder.ne_of_gt (E.pos (-m)))
  grind

variable [Max α] [LawfulOrderSup α]

theorem logit_error [DecidableEq ι] (h : Evaluated r rows d W x y p) (i : ι) (hi : i ∈ rows) :
    exactLogit d W x i ≤ p.logit d W i + p.radius ∧
    p.logit d W i ≤ exactLogit d W x i + p.radius := by
  have m := Dot.measured_logit h.width h.cap h.precision.1 h.precision.2
    (h.products i hi) (h.norms i hi) h.packing h.length h.radius
  change Dot.mag (p.logit d W i - exactLogit d W x i) ≤ p.radius at m
  obtain ⟨a, b⟩ := max_le_iff.mp m
  grind

theorem feature_error (h : Feature d x v s) :
    s.hLo ≤ Dot.sumTo d (fun j => x j * v j) ∧ Dot.sumTo d (fun j => x j * v j) ≤ s.hHi := by
  obtain ⟨a,b,ha,hb,hl,hu⟩ := h
  have hit := Dot.feature ha hb x v
  exact ⟨le_trans hl hit.1, le_trans hit.2 hu⟩

variable [DecidableEq ι]

theorem row_bound (E : Exp α) (hy : y ∈ rows) (h : Evaluated r rows d W x y p) :
    let a := probabilities E rows d W x
    total rows a = 1 ∧ (∀ i ∈ rows, 0 ≤ a i) ∧
      Close E rows p.output (offLabel y a) (entryCost p.radius) := by
  have pos := exp_sum E (exactLogit d W x) hy
  refine ⟨normalized (Preorder.ne_of_gt pos),
    normalize_nonneg (fun i _ => le_of_lt (E.pos _)) (Preorder.ne_of_gt pos), ?_⟩
  dsimp only [probabilities]
  rw [← shift E (exactLogit d W x) p.anchor]
  apply normalized_close (x := p.raw r d W) (r := r)
    (den := p.denominator) (rest := p.rest)
  refine ⟨?_, ?_, exp_sum E _ hy, h.denominator, h.numerator, h.entries, h.off⟩
  · have := logit_error h y hy
    grind
  · intro i hi
    obtain ⟨a, b⟩ := logit_error h i hi
    exact Mass.logit_bound E (h.domain i hi) (h.kernel i hi) a b

omit [Max α] [LawfulOrderSup α] in
theorem outward_corners (hg : 0 < s.G) (ord : s.left ≤ s.right)
    (out : Outward s lo hi) : Corners s lo hi := by
  obtain ⟨a,b,c,e,f,l,h,ha,hb,hbnd,hc,he,hf,heh,prod⟩ := out
  have hl : l ≤ s.left := by unfold Reading.left; grind
  have hr : s.right ≤ h := by
    have := mul_le_mul_of_nonneg_right hc (le_of_lt hg)
    unfold Reading.right
    grind
  have hit (z : α) (hz : z = s.hLo ∨ z = s.hHi)
      (w : α) (hw : l ≤ w ∧ w ≤ h) : lo ≤ z*w ∧ z*w ≤ hi := by
    obtain ⟨p, q⟩ := prod z hz
    rw [CommRing.mul_comm z] at p q ⊢
    exact Inflation.between hw p q
  have a₀ : l ≤ s.left ∧ s.left ≤ h := ⟨hl, le_trans ord hr⟩
  have a₁ : l ≤ s.right ∧ s.right ≤ h := ⟨le_trans hl ord, hr⟩
  exact ⟨hit _ (.inl rfl) _ a₀, hit _ (.inr rfl) _ a₀,
    hit _ (.inl rfl) _ a₁, hit _ (.inr rfl) _ a₁⟩

variable [Min α] [LawfulOrderInf α] [DecidableLE α] [DecidableLT α]

theorem solve : KernelChallenge ι α := by
  intro E r rows d W x v y t K J p q s lo hi τ fallback
    distinct hy ht hx hv htms hg fh out truth repair
  obtain ⟨hp, np, a⟩ := row_bound E hy hx
  obtain ⟨hq, nq, b⟩ := row_bound E ht hv
  have hb := budget hy ht a b htms hg (feature_error fh)
  obtain ⟨_, _, limited⟩ := compact_bounds hy ht (offLabel_nonneg y np) (offLabel_nonneg t nq) K J
  have hd := difference hb limited
  have corners := outward_corners hb.gain (le_trans hd.1 hd.2) out
  have h : lo ≤ truth ∧ truth ≤ hi := by
    unfold truth target
    rw [gradient_identity distinct hy ht hp hq]
    exact encloses hb limited corners
  exact ⟨h, (strictCutoff τ truth (some (lo,hi)) fallback (fun _ => h) repair).2⟩

end DecisionCertificates.StrictCutoff.Guard
