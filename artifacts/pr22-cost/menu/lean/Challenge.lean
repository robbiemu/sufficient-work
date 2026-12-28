import RelativeMenu

namespace MenuChallenge
open LossRectangles RelativeMenu

-- Specialize the exact criterion starting with both executable order-certificate checks.
example {n : Nat} (box : Box n) (rows : List (Mask n))
    (complete : ∀ m, m ∈ rows ↔ m ∈ survivors (2^n) box)
    (passes : orderPass (2^n) box rows = true) (r q : Mask n) (j : Nat) (bound : j ≤ 64) :
    cornersPass box rows (64-j) j r q = true ↔
    ∀ v, Valid box v → ∀ w, Valid box w →
      reply (2^n) v (((64-j) * total v.cost r + j * total v.cost q) / 64) =
      reply (2^n) w (((64-j) * total w.cost r + j * total w.cost q) / 64) := by
  have cert := (common_order_iff (Nat.le_refl (2^n))).mp
    ((common_order_iff_checks (Nat.le_refl _) box rows).mpr ⟨complete, passes⟩)
  exact cornersPass_iff (Nat.le_refl _) (by decide) bound cert r q

private def point (k : Nat) : Interval := ⟨k, k, Nat.le_refl _⟩
private def crossed : Box 2 :=
  ⟨(((), fun b => if b then point 0 else point 1), fun b => if b then point 0 else point 2),
   (((), fun b => if b then ⟨1, 2, by decide⟩ else point 0), fun b => if b then ⟨3,6,by decide⟩ else point 0)⟩
private def masks : List (Mask 2) := [(((),false),false), (((),true),false), (((),false),true), (((),true),true)]
private def r : Mask 2 := (((),false),false)
private def q : Mask 2 := (((),true),true)
private def m : Mask 2 := (((),true),false)

-- Both global cost endpoints return 1. The adverse mixed assignment returns 0.
example : orderPass 4 crossed masks = true ∧
    (menuReply 4 3 1 (endpoint crossed false) r q).map unsigned = some 1 ∧
    (menuReply 4 3 1 (endpoint crossed true) r q).map unsigned = some 1 ∧
    (menuReply 4 3 1 ⟨ends crossed.price false, tilt crossed.cost m true⟩ r q).map unsigned = some 0 ∧
    cornersPass crossed masks 3 1 r q = false := by decide

-- At equality 4*C(m) = 3*C(r)+C(q), the selected mask is affordable.
example : fits 3 1 (endpoint crossed false).cost r q m := by decide

-- The two switches for mask 1 straddle the first quarter of this grid.
example : switchIndex 4 (tilt crossed.cost m false) r q m = 1 ∧
    switchIndex 4 (tilt crossed.cost m true) r q m = 2 := by decide

-- No external implication about agreement or the anchors' costs is supplied.
example {n d : Nat} (hd : 0 < d) {box : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible (2^n) box xs) {a b : Mask n}
    (ha : xs.head? = some a) (hb : xs.getLast? = some b) :
    (∀ u ∈ xs, switchIndex d (tilt box.cost u false) a b u =
               switchIndex d (tilt box.cost u true) a b u) ↔
    ∀ j ≤ d, ∀ v, Valid box v → ∀ w, Valid box w →
      menuReply (2^n) (d-j) j v a b = menuReply (2^n) (d-j) j w a b :=
  sameSwitches_iff_uniformMenu (Nat.le_refl _) hd cert ha hb

end MenuChallenge
