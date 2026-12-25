module

public import DecisionCertificates.StrictCutoff.CurvePair
public import DecisionCertificates.StrictCutoff.JitterLinear

/-! One fixed label, both signs, and independent jitter in the mixed
pair at budget equality. Only the two second entries are free. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve.Pair

open Std Lean.Grind OrderedRing Field.IsOrdered Prefix.Coefficients

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α]
    [OrderedRing α] [DecidableLT α]

/-- The full decision map uses two scalar observations. Every universally
sound reader that claims both outputs at this head needs at least two,
even if it can abstain off the observed path. -/
theorem exact_two_near (E : Mass.Exp α) (u₁ u₂ : α)
    (first : Jitter.Near u₁ 1) (second : Jitter.Near u₂ 2) :
    let p := panel (canon (α := α)) at3 at32
    let u := fun i : Fin 2 => if i = 0 then u₁ else u₂
    let f := p.decisions_near E u (fun _ => 1)
    budget [1,2] (W (α := α)) pos bits = 1/16 ∧
    f (fun _ => 0) 0 = true ∧ f (fun _ => 0) 1 = false ∧
    Linear.Reads (fun _ => 0) 2 (fun x i => some (f x i)) ∧
    ∀ {k : Nat} {t : Vec 2 → Fin 2 → Option Bool},
      Linear.Reads (fun _ => 0) k t →
      (∀ i, ∃ b, t (fun _ => 0) i = some b) →
      (∀ x i b, t x i = some b → b = f x i) → 2 ≤ k := by
  intro p u f
  have near (i : Fin 2) : Jitter.Near (u i) (p.pos (p.selected i)) := by
    have hi : i = 0 ∨ i = 1 := by omega
    rcases hi with rfl | rfl
    · exact first
    · exact second
  have ordinary (i : Fin 2) : 1 ∈ p.selected i :: p.rest i := by
    have hi : i = 0 ∨ i = 1 := by omega
    rcases hi with rfl | rfl
    · exact List.mem_cons_self
    · exact List.mem_cons_of_mem _ List.mem_cons_self
  refine ⟨edge 0, ?_, ?_, Linear.sharp _ _, ?_⟩
  · exact p.original_near E u (fun _ => 1) 0 (near 0) (ordinary 0)
  · exact p.original_near E u (fun _ => 1) 1 (near 1) (ordinary 1)
  · intro k t
    exact p.necessary_near E u (fun _ => 1) near ordinary

end DecisionCertificates.StrictCutoff.Curve.Pair
