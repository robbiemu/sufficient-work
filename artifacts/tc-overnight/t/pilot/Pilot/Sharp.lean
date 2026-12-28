module

public import Pilot.Rectangle
public import Pilot.Witness

@[expose] public section

namespace Pilot

/-- Both endpoints, and any statistic between them, share the sharp lower tail. -/
def Between (stat : Statistic) : Prop :=
  ∀ u v, v.Pairwise (· < ·) → area u v ≤ stat u v ∧ stat u v ≤ inversions u v

theorem area_between : Between area :=
  fun u _ hv => ⟨Nat.le_refl _, area_le_inversions u hv⟩

theorem inversions_between : Between inversions :=
  fun u _ hv => ⟨area_le_inversions u hv, Nat.le_refl _⟩

variable {k m h : Nat} {is os : List Nat} {stat : Statistic}

theorem Panel.mark_bad (P : Panel k m is os) (bad : h ≤ misses k is) :
    ∃ p q : Nat → Bool, is.countP p = h ∧ os.countP q = h ∧ Crosses is os p q := by
  obtain ⟨di, do', _⟩ := List.nodup_append.mp (P.ranks.symm.nodup List.nodup_range)
  obtain ⟨p, hp, pi⟩ := mark (p := missed k) di bad
  obtain ⟨q, hq, qo⟩ := mark (p := winner k) do' (h := h) (by rwa [P.balance])
  refine ⟨p, q, hp, hq, ?_⟩
  intro i _ o _ hi ho
  exact Nat.lt_of_lt_of_le (of_decide_eq_true (qo o ho)) (of_decide_eq_true (pi i hi))

theorem upper (hs : Between stat) (P : Panel k m is os) (bad : h ≤ misses k is)
    (s t a : Nat) : passes stat is os s t a ≤ lowerTail k m h s t a := by
  obtain ⟨p, q, hp, hq, cross⟩ := P.mark_bad bad
  have law := product_law hp hq s t (indicator a)
  rw [P.insiders, P.outsiders] at law
  rw [lowerTail, ← law]
  apply pilots_mono
  intro u hu v hv
  have rect : Crosses u v p q :=
    fun i hi o ho => cross i (hu.subset hi) o (hv.subset ho)
  exact indicator_anti (Nat.le_trans (rectangle_lower rect)
    (hs u v (P.sorted.sublist hv)).1) a

/-- The four-block order attains the product on every draw. -/
theorem worst_draw (hs : Between stat) (hk : h ≤ k) (hm : h ≤ m)
    {u v : List Nat} (hu : u.Sublist (worstIn k h)) (hv : v.Sublist (worstOut k m h)) :
    stat u v = u.countP (missed k) * v.countP (winner k) := by
  have exactCross : ∀ i ∈ u, ∀ o ∈ v, o < i ↔ missed k i ∧ winner k o :=
    fun i hi o ho => worst_cross hk m i (hu.subset hi) o (hv.subset ho)
  have cross : Crosses u v (missed k) (winner k) :=
    fun i hi o ho pi qo => (exactCross i hi o ho).mpr ⟨pi, qo⟩
  obtain ⟨lo, up⟩ := hs u v ((worst_panel hk hm).sorted.sublist hv)
  rw [inversions_eq exactCross] at up
  exact Nat.le_antisymm up (Nat.le_trans (rectangle_lower cross) lo)

/-- Equality of the whole law, including every atom. -/
theorem worst_distribution (hs : Between stat) (hk : h ≤ k) (hm : h ≤ m)
    (s t : Nat) (f : Nat → Nat) :
    pilots (worstIn k h) (worstOut k m h) s t (fun u v => f (stat u v)) =
      productLaw k m h s t f := by
  have P := worst_panel hk hm
  have hp : (worstIn k h).countP (missed k) = h := worst_misses k h
  have hq := P.balance.trans hp
  have law := product_law hp hq s t f
  rw [P.insiders, P.outsiders] at law
  rw [← law]
  exact pilots_congr (fun _ hu _ hv => congrArg f (worst_draw hs hk hm hu hv))

/-- One order with exactly `h` misses maximizes every lower tail simultaneously
over all panels with at least `h` misses. -/
theorem sharp (hs : Between stat) (hk : h ≤ k) (hm : h ≤ m) :
    (∀ is os, Panel k m is os → h ≤ misses k is →
      ∀ s t a, passes stat is os s t a ≤ lowerTail k m h s t a) ∧
    (∃ is os, Panel k m is os ∧ misses k is = h ∧
      ∀ s t a, passes stat is os s t a = lowerTail k m h s t a) :=
  ⟨fun _ _ => upper hs,
    worstIn k h, worstOut k m h, worst_panel hk hm, worst_misses k h,
    fun s t a => worst_distribution hs hk hm s t (indicator a)⟩

theorem gate_count (P : Panel k m is os) (s t : Nat) :
    passes area is os s t 1 = passes inversions is os s t 1 := by
  apply pilots_congr
  intro u _ v hv
  simp only [indicator, gate_iff u (P.sorted.sublist hv)]

end Pilot
