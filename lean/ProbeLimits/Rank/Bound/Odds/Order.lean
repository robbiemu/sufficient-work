module

public import ProbeLimits.Rank.Bound.Odds.Polynomial
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Ratio order of elementary symmetric polynomials. All comparisons are
cross-multiplied so they still have meaning above the support of a list. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

/-- Moving `d` degrees from the higher index of the smaller list to the
lower index of the larger list can only increase the product. Applied to
one list and `d = 1`, this includes log concavity at every degree. -/
def Ordered (xs ys : List ℕ) : Prop :=
  ∀ i j d : ℕ, i ≤ j → es xs (j+d) * es ys i ≤ es xs j * es ys (i+d)

theorem ordered_nil (ys : List ℕ) : Ordered [] ys := by
  intro i j d hij
  cases d with
  | zero => simp
  | succ d => rw [Nat.add_succ,es_nil_succ,Nat.zero_mul]; exact Nat.zero_le _

private theorem le_cons (w : ℕ) (xs : List ℕ) (k : ℕ) : es xs k ≤ es (w::xs) k := by
  cases k <;> simp [es_cons]

/-- Add a linear factor to each polynomial. Write the heavier weight as
`x + z`. The two mixed terms with coefficient `x` use relative degree
shifts `d-1` and `d+1`. The remaining mixed term uses shift `d`. -/
theorem Ordered.cons {xs ys : List ℕ} (h : Ordered xs ys) {x y : ℕ} (hw : x ≤ y) :
    Ordered (x::xs) (y::ys) := by
  intro i j d hij
  cases d with
  | zero => simp
  | succ d =>
    cases i with
    | zero =>
      have term (t : ℕ) : es xs (j+t) ≤ es xs j * es ys t := by
        simpa using h 0 j t (by omega)
      simp only [es_zero,mul_one,Nat.zero_add]
      calc
        es (x::xs) (j+(d+1)) = es xs (j+(d+1)) + x * es xs (j+d) := by
          rw [Nat.add_succ,es_cons]
        _ ≤ es xs j * es ys (d+1) + y * (es xs j * es ys d) :=
          Nat.add_le_add (term (d+1)) (Nat.mul_le_mul hw (term d))
        _ = es xs j * es (y::ys) (d+1) := by rw [es_cons]; ring
        _ ≤ es (x::xs) j * es (y::ys) (d+1) := Nat.mul_le_mul_right _ (le_cons ..)
    | succ i =>
      obtain ⟨j,rfl⟩ : ∃ j', j = j'+1 := by cases j <;> first | omega | exact ⟨_,rfl⟩
      obtain ⟨z,rfl⟩ := Nat.exists_eq_add_of_le hw
      have hbase := h (i+1) (j+1) (d+1) hij
      have hfirst := Nat.mul_le_mul_left x (h (i+1) (j+1) d hij)
      have hsecond := Nat.mul_le_mul_left x (h i j (d+2) (by omega))
      have hextra := Nat.mul_le_mul_left z (h i (j+1) (d+1) (by omega))
      have hquad := Nat.mul_le_mul_left (x*(x+z)) (h i j (d+1) (by omega))
      simp only [Nat.succ_add,Nat.add_succ,es_cons] at *
      nlinarith only [hbase,hfirst,hsecond,hextra,hquad]

theorem Ordered.prefix {xs ys : List ℕ} (h : Ordered xs ys) (ws : List ℕ) :
    Ordered (ws ++ xs) (ws ++ ys) := by
  induction ws with
  | nil => exact h
  | cons w ws ih => exact ih.cons le_rfl

theorem Ordered.coeff {xs ys : List ℕ} (h : Ordered xs ys) (s : ℕ) : es xs s ≤ es ys s := by
  simpa using h 0 0 s le_rfl

/-- Compare corresponding weights, allowing extra weights at the end of the
larger list. The weights need not be distinct or nonzero. -/
theorem ordered_of_entries {xs ys : List ℕ} (hlen : xs.length ≤ ys.length)
    (hle : ∀ t (hx : t < xs.length) (hy : t < ys.length), xs[t] ≤ ys[t]) : Ordered xs ys := by
  induction xs generalizing ys with
  | nil => exact ordered_nil _
  | cons x xs ih =>
    cases ys with
    | nil => simp at hlen
    | cons y ys =>
      apply Ordered.cons (x := x) (y := y)
      · apply ih (by simpa using hlen)
        intro t hx hy
        exact hle (t+1) (by simpa using hx) (by simpa using hy)
      · exact hle 0 (by simp) (by simp)

theorem Ordered.compare {xs ys : List ℕ} (h : Ordered xs ys) {s k : ℕ} (hs : s ≤ k) :
    es xs k * es ys s ≤ es ys k * es xs s := by
  simpa [Nat.add_sub_of_le hs,mul_comm] using h s s (k-s) le_rfl

/-- Drawing more elements makes avoiding a fixed list of forbidden items
less likely. Adding a list to the available slots gives the ratio order. -/
theorem larger_draw (allowed forbidden : List ℕ) {s k : ℕ} (hs : s ≤ k) :
    es allowed k * es (forbidden ++ allowed) s ≤
      es (forbidden ++ allowed) k * es allowed s := by
  have h := (ordered_nil forbidden).prefix allowed
  simp only [List.append_nil] at h
  simpa only [es_append_comm allowed forbidden] using h.compare hs

/-- Improve the allowed weights in the presence of the same forbidden items.
Expansion in those items keeps the degree on the right at most `s`. -/
theorem Ordered.with_forbidden {xs ys : List ℕ} (h : Ordered xs ys) (forbidden : List ℕ)
    {s k : ℕ} (hk : k ≤ s) :
    es xs s * es (forbidden ++ ys) k ≤ es ys s * es (forbidden ++ xs) k := by
  induction forbidden generalizing k with
  | nil => exact h.compare hk
  | cons w ws ih =>
    cases k with
    | zero => simpa using h.coeff s
    | succ k =>
      simp only [List.cons_append,es_cons]
      calc
        _ = es xs s * es (ws ++ ys) (k+1) + w * (es xs s * es (ws ++ ys) k) := by ring
        _ ≤ es ys s * es (ws ++ xs) (k+1) + w * (es ys s * es (ws ++ xs) k) :=
          Nat.add_le_add (ih hk) (Nat.mul_le_mul_left _ (ih (by omega)))
        _ = _ := by ring

end ProbeLimits.Rank.Bound.Odds
