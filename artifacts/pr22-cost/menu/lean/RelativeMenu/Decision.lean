import RelativeMenu.Costs
import RelativeMenu.Order

namespace RelativeMenu
open LossRectangles

def menuReply {n : Nat} (stride left right : Nat) (v : World n) (r q : Mask n) :=
  reply stride v (allowance left right v.cost r q)

private def costCorner {n : Nat} (box : Box n) (m : Mask n) (high : Bool) : World n :=
  ⟨ends box.price false, tilt box.cost m high⟩

private theorem costCorner_valid {n : Nat} (box : Box n) (m : Mask n) (high : Bool) :
    Valid box (costCorner box m high) := ⟨ends_admitted _ _, tilt_admitted _ _ _⟩

/-- Exact even for arbitrary designated anchors. The client uses the first and last list members. -/
theorem menu_agrees_iff {n stride left right : Nat} (wide : 2 ^ n ≤ stride)
    (positive : 0 < left + right) {box : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible stride box xs) (r q : Mask n) :
    (∀ v, Valid box v → ∀ w, Valid box w →
      menuReply stride left right v r q = menuReply stride left right w r q) ↔
    ∀ m ∈ xs, (fits left right (tilt box.cost m false) r q m ↔
               fits left right (tilt box.cost m true) r q m) := by
  have compare {v w : World n} (hv : Valid box v) (hw : Valid box w) :
      menuReply stride left right v r q = menuReply stride left right w r q ↔
      ∀ m ∈ xs, (fits left right v.cost r q m ↔ fits left right w.cost r q m) := by
    simp only [menuReply, replies_eq_iff wide cert hv hw, affordable_iff_fits positive]
  constructor
  · intro uniform m hm
    exact (compare (costCorner_valid box m false) (costCorner_valid box m true)).mp
      (uniform _ (costCorner_valid box m false) _ (costCorner_valid box m true)) m hm
  · intro tests v hv w hw
    apply (compare hv hw).mpr
    intro m hm
    have bv := corner_bounds (left := left) (right := right) hv.2 r q m
    have bw := corner_bounds (left := left) (right := right) hw.2 r q m
    exact ⟨fun h => bw.1 ((tests m hm).mp (bv.2 h)), fun h => bv.1 ((tests m hm).mp (bw.2 h))⟩

/-- Executable per-mask agreement test. Different masks can use different realizing corners. -/
def cornersPass {n : Nat} (box : Box n) (xs : List (Mask n)) (left right : Nat) (r q : Mask n) :=
  xs.all fun m => decide (fits left right (tilt box.cost m false) r q m ↔
                          fits left right (tilt box.cost m true) r q m)

theorem cornersPass_iff {n stride D j : Nat} (wide : 2 ^ n ≤ stride) (hD : 0 < D) (hj : j ≤ D)
    {box : Box n} {xs : List (Mask n)} (cert : OrderedPossible stride box xs) (r q : Mask n) :
    cornersPass box xs (D-j) j r q = true ↔
    ∀ v, Valid box v → ∀ w, Valid box w →
      reply stride v (((D-j) * total v.cost r + j * total v.cost q) / D) =
      reply stride w (((D-j) * total w.cost r + j * total w.cost q) / D) := by
  have pos : 0 < (D-j) + j := by omega
  simpa only [cornersPass, List.all_eq_true, decide_eq_true_eq, menuReply, allowance,
    Nat.sub_add_cancel hj] using (menu_agrees_iff wide pos cert r q).symm

/-- The favorable decisions directly give the last affordable mask whenever every test agrees. -/
def cornerChoice {n : Nat} (box : Box n) (xs : List (Mask n)) (left right : Nat) (r q : Mask n) :=
  (xs.filter (fun m => decide (fits left right (tilt box.cost m false) r q m))).getLast?

theorem cornerChoice_correct {n stride left right : Nat} (wide : 2 ^ n ≤ stride)
    (positive : 0 < left + right) {box : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible stride box xs) {r q : Mask n}
    (pass : cornersPass box xs left right r q = true) {v : World n} (hv : Valid box v) :
    cornerChoice box xs left right r q = menuReply stride left right v r q := by
  rw [menuReply, ← lastAffordable_eq_reply wide cert hv]
  apply congrArg List.getLast? (List.filter_congr ?_)
  intro m hm
  have eqv := of_decide_eq_true (List.all_eq_true.mp pass m hm)
  obtain ⟨fromHard, toEasy⟩ := corner_bounds (left := left) (right := right) hv.2 r q m
  have test : fits left right (tilt box.cost m false) r q m ↔ fits left right v.cost r q m :=
    ⟨fun h => fromHard (eqv.mp h), toEasy⟩
  simp only [affordable_iff_fits positive, test]

end RelativeMenu
