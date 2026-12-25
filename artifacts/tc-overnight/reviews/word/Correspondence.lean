import WordBudget.Proof
import WordBudget.Probability

/-!
Check the four-row encoding against functions on the source observations.
Check the finite randomization convention in both directions.
-/

open WordBudget Std Lean.Grind

namespace WordReview

abbrev Encoder := Nat → Nat → Nat → Bool × Bool × Bool

def rows (f : Encoder) : Encoding :=
  let z := f 0 2 0
  let l := f 1 4 0
  let p := f 4 2 1
  let q := f 4 2 2
  ⟨⟨z.1, l.1, p.1, q.1⟩, ⟨z.2.1, l.2.1, p.2.1, q.2.1⟩, ⟨z.2.2, l.2.2, p.2.2, q.2.2⟩⟩

theorem joint (e : Encoding) : e.allowed .joint ↔ ∃ f : Encoder, e = rows f := by
  constructor
  · intro _
    refine ⟨fun x _ z =>
      if x == 0 then (e.u.z, e.v.z, e.w.z)
      else if x == 1 then (e.u.l, e.v.l, e.w.l)
      else if z == 1 then (e.u.p, e.v.p, e.w.p)
      else (e.u.q, e.v.q, e.w.q), ?_⟩
    rfl
  · intro _
    trivial

theorem separate (e : Encoding) :
    e.allowed .separate ↔ ∃ u v w : Nat → Bool, e = rows (fun x y z => (u x, v y, w z)) := by
  constructor
  · rcases e with ⟨⟨uz, ul, up, uq⟩, ⟨vz, vl, vp, vq⟩, ⟨wz, wl, wp, wq⟩⟩
    simp only [Encoding.allowed]
    rintro ⟨rfl, rfl, rfl, rfl⟩
    exact ⟨fun x => if x == 0 then uz else if x == 1 then ul else up,
      fun y => if y == 2 then vz else vl,
      fun z => if z == 0 then wz else if z == 1 then wp else wq, rfl⟩
  · rintro ⟨u, v, w, rfl⟩
    exact ⟨rfl, rfl, rfl, rfl⟩

variable {R : Type} [Field R]

def errors (b : Books R) (f : Encoder) (x y z : Nat) : R × R :=
  let bits := f x y z
  let a := b.u bits.1
  ((a * b.v bits.2.1 - OfNat.ofNat (x*y))^2, (a * b.w bits.2.2 - OfNat.ofNat (x*z))^2)

theorem products (b : Books R) (f : Encoder) :
    let z := errors b f 0 2 0
    let l := errors b f 1 4 0
    let p := errors b f 4 2 1
    let q := errors b f 4 2 2
    firstSum b (rows f) = z.1 + l.1 + p.1 + q.1 ∧
    secondSum b (rows f) = z.2 + l.2 + p.2 + q.2 := by
  simp only [errors, rows, firstSum, secondSum]
  grind

/-- Prepend a copy of the left table scaled by p. -/
private def prepend (p : R) (a b : Table R) : Table R :=
  a.map (fun e => (p * e.1, e.2)) ++ b

private theorem prepend_mass (p : R) (a b : Table R) :
    mass (prepend p a b) = p * mass a + mass b := by
  induction a with
  | nil =>
    simp only [prepend, List.map_nil, List.nil_append, mass]
    grind
  | cons t a ih =>
    rcases t with ⟨x,e⟩
    change mass ((p*x,e) :: prepend p a b) = _
    rw [mass, ih, mass]
    grind

private theorem prepend_total (loss : Encoding → R) (p : R) (a b : Table R) :
    total loss (prepend p a b) = p * total loss a + total loss b := by
  induction a with
  | nil =>
    simp only [prepend, List.map_nil, List.nil_append, total]
    grind
  | cons t a ih =>
    rcases t with ⟨x,e⟩
    change total loss ((p*x,e) :: prepend p a b) = _
    rw [total, ih, total]
    grind

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {m : Access}

private theorem prepend_legal {p : R} {a b : Table R} (hp : 0 ≤ p) (ha : Legal m a)
    (hb : Legal m b) : Legal m (prepend p a b) := by
  intro t ht
  rcases List.mem_append.mp ht with h|h
  · obtain ⟨x, hx, rfl⟩ := List.mem_map.mp h
    exact ⟨OrderedRing.mul_nonneg hp (ha x hx).1, (ha x hx).2⟩
  · exact hb t h

theorem expand {b : Books R} {x y : R} (h : Sums b m x y) :
    ∃ t : Table R, Legal m t ∧ mass t = 1 ∧ total (firstSum b) t = x ∧
      total (secondSum b) t = y := by
  induction h with
  | pure e he =>
    refine ⟨[(1,e)], ?_, ?_, ?_, ?_⟩
    · intro a ha
      obtain rfl := List.mem_singleton.mp ha
      exact ⟨by grind, he⟩
    all_goals simp only [mass, total] <;> grind
  | mix p hp hq _ _ ih ik =>
    obtain ⟨a, ha, ma, xa, ya⟩ := ih
    obtain ⟨c, hc, mc, xc, yc⟩ := ik
    refine ⟨prepend p a (prepend (1-p) c []), ?_, ?_, ?_, ?_⟩
    · exact prepend_legal (by grind) ha (prepend_legal (by grind) hc (by simp [Legal]))
    all_goals
      simp only [prepend_mass, prepend_total, ma, mc, xa, ya, xc, yc, mass, total]
      grind

theorem finite_iff {x y : R} :
    Attains m x y ↔ ∃ (b : Books R) (t : Table R), Legal m t ∧ mass t = 1 ∧
      total (firstSum b) t / 4 = x ∧ total (secondSum b) t / 4 = y := by
  constructor
  · rintro ⟨b, h⟩
    obtain ⟨t, ht, h1, hx, hy⟩ := expand h
    exact ⟨b, t, ht, h1, by grind, by grind⟩
  · rintro ⟨b, t, ht, h1, rfl, rfl⟩
    exact from_table b ht h1

end WordReview

#print axioms WordReview.joint
#print axioms WordReview.separate
#print axioms WordReview.products
#print axioms WordReview.expand
#print axioms WordReview.finite_iff
