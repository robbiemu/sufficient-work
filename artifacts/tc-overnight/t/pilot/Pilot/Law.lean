module

public import Pilot.Hypergeometric
public import Pilot.Sum

@[expose] public section

namespace Pilot

abbrev Statistic := List Nat → List Nat → Nat

/-- Counting measure on independent, uniform, without-replacement samples.
This definition serves as a specification, even when enumeration is infeasible. -/
def pilots (is os : List Nat) (s t : Nat) (f : Statistic) : Nat :=
  total (samples is s) fun u => total (samples os t) fun v => f u v

def draws (k m s t : Nat) : Nat := choose k s * choose m t

theorem pilots_one (is os : List Nat) (s t : Nat) :
    pilots is os s t (fun _ _ => 1) = draws is.length os.length s t := by
  simp only [pilots, total_const, samples_length, Nat.mul_one, draws]

theorem draws_pos {k m s t : Nat} (hs : s ≤ k) (ht : t ≤ m) : 0 < draws k m s t :=
  Nat.mul_pos (choose_pos hs) (choose_pos ht)

theorem pilots_mono {is os : List Nat} {s t : Nat} {f g : Statistic}
    (h : ∀ u, u.Sublist is → ∀ v, v.Sublist os → f u v ≤ g u v) :
    pilots is os s t f ≤ pilots is os s t g :=
  total_mono (fun u hu => total_mono (fun v hv =>
    h u (mem_samples.mp hu).1 v (mem_samples.mp hv).1))

theorem pilots_congr {is os : List Nat} {s t : Nat} {f g : Statistic}
    (h : ∀ u, u.Sublist is → ∀ v, v.Sublist os → f u v = g u v) :
    pilots is os s t f = pilots is os s t g :=
  total_congr (fun u hu => total_congr (fun v hv =>
    h u (mem_samples.mp hu).1 v (mem_samples.mp hv).1))

def histogram (n h s : Nat) (f : Nat → Nat) : Nat :=
  total (List.range (h+1)) fun x => mass n h s x * f x

theorem marked_sum (is : List Nat) (p : Nat → Bool) (s : Nat) (f : Nat → Nat) :
    total (samples is s) (fun u => f (u.countP p)) =
    histogram is.length (is.countP p) s f := by
  rw [group_by_value (samples is s) (List.countP p) f (is.countP p)
    (fun _ hu => (mem_samples.mp hu).1.countP_le)]
  simp only [marked_law, histogram]

/-- Product of two independent hypergeometric counts, tested by any weight `f`. -/
def productLaw (k m h s t : Nat) (f : Nat → Nat) : Nat :=
  histogram k h s fun x => histogram m h t fun y => f (x*y)

theorem product_law {is os : List Nat} {p q : Nat → Bool} {h : Nat}
    (hp : is.countP p = h) (hq : os.countP q = h) (s t : Nat) (f : Nat → Nat) :
    pilots is os s t (fun u v => f (u.countP p * v.countP q)) =
    productLaw is.length os.length h s t f := by
  unfold pilots productLaw
  rw [marked_sum is p s (fun x => total (samples os t) (fun v => f (x * v.countP q))), hp]
  apply total_congr
  intro x _
  simp only [marked_sum os q t (fun y => f (x*y)), hq]

def indicator (a z : Nat) : Nat := if z ≤ a then 1 else 0

def lowerTail (k m h s t a : Nat) : Nat := productLaw k m h s t (indicator a)

def passes (stat : Statistic) (is os : List Nat) (s t a : Nat) : Nat :=
  pilots is os s t (fun u v => indicator a (stat u v))

theorem indicator_anti {x y : Nat} (he : x ≤ y) (a : Nat) :
    indicator a y ≤ indicator a x := by
  unfold indicator
  split <;> split <;> omega

theorem indicator_mono {a b : Nat} (h : a ≤ b) (z : Nat) :
    indicator a z ≤ indicator b z := by
  unfold indicator
  split <;> split <;> omega

theorem passes_mono (stat : Statistic) (is os : List Nat) (s t : Nat)
    {a b : Nat} (h : a ≤ b) :
    passes stat is os s t a ≤ passes stat is os s t b := by
  exact pilots_mono (fun _ _ _ _ => indicator_mono h _)

end Pilot
