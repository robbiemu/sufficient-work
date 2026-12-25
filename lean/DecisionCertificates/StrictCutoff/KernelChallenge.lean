module

public import DecisionCertificates.StrictCutoff.Terms
public import DecisionCertificates.StrictCutoff.Mass

/-! End-to-end arithmetic challenge for the dense and compact CPU paths.
The correspondence of these expressions and local arithmetic obligations
to C++ and NumPy is external. The exact target uses the unrounded head
applied to the original features and the same single stored threshold. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Guard

open Std Lean.Grind Signs Overlap Mass Inflation

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
    [LawfulOrderLT α] [OrderedRing α] [Max α] [LawfulOrderSup α] [DecidableEq ι]

abbrev Vec (α : Type) := Nat → α

def exactLogit (d : Nat) (W : ι → Vec α) (x : Vec α) (i : ι) : α :=
  Dot.sumTo d (fun j => W i j * x j)

def probabilities (E : Exp α) (rows : List ι) (d : Nat) (W : ι → Vec α) (x : Vec α) : ι → α :=
  normalize rows (fun i => E.exp (exactLogit d W x i))

def target (E : Exp α) (rows : List ι) (d : Nat) (W : ι → Vec α) (x v : Vec α) (y t : ι) : α :=
  score rows (probabilities E rows d W x) (probabilities E rows d W v) y t
    (Dot.sumTo d (fun j => x j * v j))

/-- One row of head results. The used feature may differ from the original,
which is the packing case. Values in estimation trees refer to the original
computation even for entries that the compact reader no longer stores. -/
structure Trace (ι α : Type) where
  used : Vec α
  errors : ι → Dot.Errors α
  unit : α
  maximum : α
  packing : α
  length : α
  radius : α
  anchor : α
  low : α
  denominator : α
  rest : α
  output : Row ι α

def Trace.logit (z : Trace ι α) (d : Nat) (W : ι → Vec α) (i : ι) : α :=
  (Dot.tile d (z.errors i)).rounded (fun j => W i j * z.used j)

def Trace.raw (z : Trace ι α) (r : α → α) (d : Nat) (W : ι → Vec α) (i : ι) : α :=
  mass r z.anchor (z.logit d W i)

structure Evaluated (r : α → α) (rows : List ι) (d : Nat) (W : ι → Vec α)
    (x : Vec α) (y : ι) (z : Trace ι α) : Prop where
  width : 16 ∣ d
  cap : d ≤ 1024
  precision : 0 ≤ z.unit ∧ z.unit ≤ 1 / 2 ^ 24
  products : ∀ i ∈ rows, (z.errors i).Valid d z.unit
  norms : ∀ i ∈ rows, Dot.Measured d (W i) z.maximum
  packing : Dot.Measured d (fun j => x j - z.used j) z.packing
  length : Dot.Measured d z.used z.length
  radius : Dot.Radius z.maximum z.packing z.length (((d / 16 + 17 : Nat) : α) * z.unit) z.radius
  domain : ∀ i ∈ rows, Guarded r z.anchor z.low (z.logit d W i)
  kernel : ∀ i ∈ rows, KernelSteps r (argument r z.anchor (z.logit d W i))
  denominator : Reduction z.denominator (total rows (z.raw r d W))
  numerator : Reduction z.rest (total rows (offLabel y (z.raw r d W)))
  entries : ∀ i ∈ rows,
    let q := offLabel y (z.raw r d W) i / z.denominator
    Rounded r q ∧ z.output.value i = r q
  off : Rounded r (z.rest / z.denominator) ∧ z.output.off = r (z.rest / z.denominator)

/-- Features and the two endpoints may use different, covered reduction
trees. The last two inequalities include exact power-of-two scaling and
outward endpoint operations. -/
def Feature (d : Nat) (x v : Vec α) (s : Reading α) : Prop :=
  ∃ a b : Dot.Tree α, Dot.Reduction a d ∧ Dot.Reduction b d ∧
    let f := fun j => x j * v j
    let h := a.rounded f
    let dh := 1 / (2 : α)^41 * b.rounded (Dot.mag ∘ f)
    s.hLo ≤ h-dh ∧ h+dh ≤ s.hHi

/-- Only elementary outward inequalities on the values reached in this
call. Dense multiplication may take c = s.a since its s.u is zero. -/
def Outward (s : Reading α) (lo hi : α) : Prop :=
  ∃ a b c e f l h : α,
    a ≤ s.a/s.G ∧ s.b*s.G ≤ b ∧ l ≤ a-b ∧
    s.a+s.u ≤ c ∧ c*s.G ≤ e ∧ f ≤ s.b/s.G ∧ e-f ≤ h ∧
    (∀ z, z = s.hLo ∨ z = s.hHi →
      (lo ≤ z*l ∧ z*l ≤ hi) ∧ (lo ≤ z*h ∧ z*h ≤ hi))

variable [Min α] [LawfulOrderInf α]

/-- The dense case sets J = all rows and uses two zero reductions for
the tail. Compact rows use the actual K and J, with fresh probes justified
by the common trace. A nonfinite or failed report uses strictCutoff directly. -/
def KernelChallenge (ι α : Type) [DecidableEq ι] [Field α] [LE α] [LT α]
    [Max α] [Min α] [DecidableLE α] [DecidableLT α] : Prop :=
  ∀ (E : Exp α) (r : α → α) (rows : List ι) (d : Nat) (W : ι → Vec α)
      (x v : Vec α) (y t : ι) (K J : ι → Bool) (p q : Trace ι α) (s : Reading α)
      (lo hi τ : α) (fallback : Unit → Bool),
    rows.Nodup → y ∈ rows → t ∈ rows →
    Evaluated r rows d W x y p → Evaluated r rows d W v t q →
    Terms rows p.output q.output y t K J s → GainSteps r p.radius q.radius s.G →
    Feature d x v s → Outward s lo hi →
    let truth := target E rows d W x v y t
    (NeedsExact τ (some (lo,hi)) → fallback () = decide (τ < truth)) →
    (lo ≤ truth ∧ truth ≤ hi) ∧
    (∀ b, screen τ (some (lo,hi)) = some b → b = decide (τ < truth)) ∧
    resolve τ (some (lo,hi)) fallback = decide (τ < truth)

end DecisionCertificates.StrictCutoff.Guard
