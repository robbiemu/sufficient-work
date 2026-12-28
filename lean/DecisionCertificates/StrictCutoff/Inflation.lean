module

public import DecisionCertificates.StrictCutoff.Proof
public import DecisionCertificates.StrictCutoff.Overlap

/-! The guarded dense and compact readers use two nonnegative terms
before cancellation, then multiply by a feature interval of either sign.
This module makes explicit which per-term inequalities numerical work
has to establish. Its own operations are in the ordered score field. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Inflation

open Std Lean.Grind

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

/-- a is the inspected positive contribution, b the negative one,
u an upper estimate for the omitted tail. G is the inflation factor. -/
structure Reading (α : Type) where
  a : α
  b : α
  u : α
  G : α
  hLo : α
  hHi : α

/-- I, B and U are exact values of the inspected positive contribution,
the negative contribution and the tail bound. Only U needs no lower estimate. -/
structure Budget (s : Reading α) (H I B U : α) : Prop where
  gain : 0 < s.G
  feature : s.hLo ≤ H ∧ H ≤ s.hHi
  inspected : s.a ≤ I * s.G ∧ I ≤ s.a * s.G
  negative : s.b ≤ B * s.G ∧ B ≤ s.b * s.G
  omitted : U ≤ s.u * s.G

def Reading.left (s : Reading α) := s.a / s.G - s.b * s.G

def Reading.right (s : Reading α) := (s.a + s.u) * s.G - s.b / s.G

private theorem lower {x a G : α} (pos : 0 < G) (budget : a ≤ x * G) : a / G ≤ x := by
  apply not_lt.mp
  intro bad
  have h := OrderedRing.mul_lt_mul_of_pos_right bad pos
  rw [Field.div_mul_cancel (Preorder.ne_of_gt pos)] at h
  exact not_lt_of_ge budget h

/-- Subtract only after applying the respective multiplicative bounds. -/
theorem difference {s : Reading α} {H I A B U : α} (budget : Budget s H I B U)
    (limited : I ≤ A ∧ A ≤ I + U) :
    s.left ≤ A - B ∧ A - B ≤ s.right := by
  have hlo := lower budget.gain budget.inspected.1
  have hhi := lower budget.gain budget.negative.1
  obtain ⟨_, top⟩ := budget.inspected
  have bot := budget.negative.2
  have tail := budget.omitted
  unfold Reading.left Reading.right
  grind

theorem between {a b x t lo hi : α} (hx : a ≤ x ∧ x ≤ b)
    (ha : lo ≤ a*t ∧ a*t ≤ hi) (hb : lo ≤ b*t ∧ b*t ≤ hi) :
    lo ≤ x*t ∧ x*t ≤ hi := by
  rcases (le_total (a := 0) (b := t)) with pos | neg
  · exact ⟨le_trans ha.1 (OrderedRing.mul_le_mul_of_nonneg_right hx.1 pos),
      le_trans (OrderedRing.mul_le_mul_of_nonneg_right hx.2 pos) hb.2⟩
  · exact ⟨le_trans hb.1 (OrderedRing.mul_le_mul_of_nonpos_right hx.2 neg),
      le_trans (OrderedRing.mul_le_mul_of_nonpos_right hx.1 neg) ha.2⟩

/-- A real implementation may widen either endpoint. It suffices to
bound the four exact corners, including when both intervals cross zero. -/
structure Corners (s : Reading α) (lo hi : α) : Prop where
  ll : lo ≤ s.hLo*s.left ∧ s.hLo*s.left ≤ hi
  hl : lo ≤ s.hHi*s.left ∧ s.hHi*s.left ≤ hi
  lh : lo ≤ s.hLo*s.right ∧ s.hLo*s.right ≤ hi
  hh : lo ≤ s.hHi*s.right ∧ s.hHi*s.right ≤ hi

theorem encloses {s : Reading α} {H I A B U lo hi : α}
    (budget : Budget s H I B U) (limited : I ≤ A ∧ A ≤ I + U)
    (rounding : Corners s lo hi) :
    lo ≤ H * (A - B) ∧ H * (A - B) ≤ hi := by
  have l := between budget.feature rounding.ll rounding.hl
  have r := between budget.feature rounding.lh rounding.hh
  rw [CommRing.mul_comm H] at l r ⊢
  exact between (difference budget limited) l r

theorem checked [DecidableLE α] [DecidableLT α] {s : Reading α} {H I A B U lo hi : α}
    (budget : Budget s H I B U) (limited : I ≤ A ∧ A ≤ I + U)
    (rounding : Corners s lo hi) (τ : α) (fallback : Unit → Bool)
    (repair : NeedsExact τ (some (lo,hi)) → fallback () = decide (τ < H * (A - B))) :
    resolve τ (some (lo,hi)) fallback = decide (τ < H * (A - B)) :=
  (strictCutoff (α := α) τ (H * (A - B)) (some (lo,hi)) fallback (fun _ => encloses budget limited rounding) repair).2.2

section Hull

variable [Min α] [Max α] [LawfulOrderInf α] [LawfulOrderSup α]

def Reading.low (s : Reading α) :=
  min (min (s.hLo*s.left) (s.hHi*s.left)) (min (s.hLo*s.right) (s.hHi*s.right))

def Reading.high (s : Reading α) :=
  max (max (s.hLo*s.left) (s.hHi*s.left)) (max (s.hLo*s.right) (s.hHi*s.right))

omit [LT α] [LawfulOrderLT α] [OrderedRing α] in
theorem hull (s : Reading α) : Corners s s.low s.high := by
  unfold Reading.low Reading.high
  exact ⟨⟨le_trans min_le_left min_le_left, le_trans left_le_max left_le_max⟩,
    ⟨le_trans min_le_left min_le_right, le_trans right_le_max left_le_max⟩,
    ⟨le_trans min_le_right min_le_left, le_trans left_le_max right_le_max⟩,
    ⟨le_trans min_le_right min_le_right, le_trans right_le_max right_le_max⟩⟩

open Overlap Signs in
/-- Use the true normalized arrays to state the obligations on numerical
term estimates. No exact table, exact exponential evaluator, or ranking
property is assumed. The masks describe the actual inspected sets. -/
theorem checked_gradient [DecidableLE α] [DecidableLT α]
    {ι : Type} [DecidableEq ι] {rows : List ι} {y t : ι} {p q : ι → α}
    {s : Reading α} {K J : ι → Bool} {lo hi H : α}
    (distinct : rows.Nodup) (hy : y ∈ rows) (ht : t ∈ rows)
    (hp : total rows p = 1) (hq : total rows q = 1)
    (np : ∀ i ∈ rows, 0 ≤ p i) (nq : ∀ i ∈ rows, 0 ≤ q i)
    (budget : Budget s H
      (known rows (offLabel y p) (offLabel t q) y t K J)
      (negative rows (offLabel y p) (offLabel t q) y t)
      (tailBound rows (offLabel y p) (offLabel t q) K J))
    (rounding : Corners s lo hi) (τ : α) (fallback : Unit → Bool)
    (repair : NeedsExact τ (some (lo,hi)) → fallback () = decide (τ < score rows p q y t H)) :
    resolve τ (some (lo,hi)) fallback = decide (τ < score rows p q y t H) := by
  obtain ⟨_, _, h⟩ := compact_bounds hy ht (offLabel_nonneg y np) (offLabel_nonneg t nq) K J
  rw [gradient_identity distinct hy ht hp hq H] at repair ⊢
  exact checked budget h rounding τ fallback repair

end Hull

/-- Flat four-class probabilities with different labels give A=1/8,
B=3/8. With H=1 the score is -1/4. Taking only the two same-order
products would give two positive numbers and a wrong decision at zero. -/
theorem crossing :
    let s : Reading Rat := ⟨1/8, 3/8, 0, 2, -2, 1⟩
    Budget s 1 (1/8) (3/8) 0 ∧
    s.low = -11/16 ∧ s.high = 11/8 ∧
    0 < s.hLo*s.left ∧ 0 < s.hHi*s.right ∧
    screen 0 (some (s.low, s.high)) = none ∧
    screen s.high (some (s.low, s.high)) = some false ∧
    resolve 0 (some (s.low, s.high)) (fun _ => decide (0 < (-1 : Rat)/4)) = false := by
  dsimp only
  refine ⟨?_, ?_⟩
  · constructor <;> decide +kernel
  · decide +kernel

end DecisionCertificates.StrictCutoff.Inflation
