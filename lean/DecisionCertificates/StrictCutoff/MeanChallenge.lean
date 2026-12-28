module

public import DecisionCertificates.StrictCutoff.MassAlgebra
public import DecisionCertificates.StrictCutoff.Overlap

/-! Exact certificates from sums of omitted logits. A group may use its
mean or equalize the weighted masses. The proof derives a bound on the
unknown weighted sum from pointwise witnesses and a logit sum comparison.
No logarithm or rounding rule is assumed. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mean

open Std Lean.Grind Signs Overlap Mass

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α]

def masses [LE α] (E : Exp α) (a : ι → α) (i : ι) : α := E.exp (a i)

def coefficient [DecidableEq ι] (q : ι → α) (y t : ι) (H τ : α) (i : ι) : α :=
  H * ((q i - oneHot t i) - (q y - oneHot t y)) - τ

def bound (groups : List (List ι)) (z : List ι → α) : α :=
  total groups fun g => (g.length : α) * z g

/-- Each group supplies a nonnegative per-row floor z. The sum of the
target logits may underestimate the actual sum. -/
def Group [LE α] (E : Exp α) (g : List ι) (a b : ι → α) (z : α) : Prop :=
  0 ≤ z ∧ ∃ v : ι → α, total g v ≤ total g a ∧ ∀ i ∈ g, z ≤ b i * E.exp (v i)

def Certified [LE α] (E : Exp α) (groups : List (List ι)) (a b : ι → α)
    (z : List ι → α) : Prop :=
  ∀ g ∈ groups, Group E g a b (z g)

/-- The accept branch uses a lower certificate for b, the reject branch
one for −b. Only an inconclusive comparison calls the fallback. -/
def read [LE α] [LT α] [DecidableLE α] [DecidableLT α] (accept : Bool) (S L : α)
    (fallback : Unit → Bool) : Bool :=
  if accept then
    if 0 < S + L then true else fallback ()
  else
    if S ≤ L then false else fallback ()

/-- J is observed. The permutation and distinctness give a disjoint cover.
Only the applicable side needs a certificate. Equality rejects on the upper
side. No restriction on the signs of H, the cutoff or the observed sum. -/
def Challenge (ι α : Type) [DecidableEq ι] [Field α] [LE α] [LT α] : Prop :=
  ∀ (E : Exp α) (rows J : List ι) (groups : List (List ι)) (a q : ι → α)
      (y t : ι) (H τ : α) (z : List ι → α),
    rows.Nodup → y ∈ rows → rows.Perm (J ++ groups.flatten) → total rows q = 1 →
    let p := masses E a
    let b := coefficient q y t H τ
    let S := dot J b p
    let L := bound groups z
    let truth := score rows (normalize rows p) q y t H
    (Certified E groups a b z → 0 < S + L → τ < truth) ∧
    (Certified E groups a (fun i => -b i) z → S ≤ L → truth ≤ τ)

end DecisionCertificates.StrictCutoff.Mean
