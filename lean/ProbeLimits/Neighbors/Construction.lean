module

public import ProbeLimits.Neighbors.Paths
public import Mathlib.Data.Fintype.Pi

/-! The moving cutoff as an actual sequence of independent pairs of marked ID sets.
The other randomness can first be fixed, including reserve permutations and the orders
that assign values to each step's marks. Replies can depend on the public ID. -/

@[expose] public section

namespace ProbeLimits.Neighbors

noncomputable section

abbrev MarkPair (r : ℕ) := Marks 16 r × Marks 48 r
abbrev Schedule (L r : ℕ) := Fin L → MarkPair r
abbrev OtherSteps {L : ℕ} (j : Fin L) (r : ℕ) := {t : Fin L // t ≠ j} → MarkPair r

/-- Replace just the current pair, keeping all other steps fixed. -/
def put {L r : ℕ} (j : Fin L) (other : OtherSteps j r) (i : Marks 16 r) (o : Marks 48 r) :
    Schedule L r := (Equiv.funSplitAt j (MarkPair r)).symm ((i, o), other)

@[simp] theorem put_here {L r : ℕ} (j : Fin L) (other : OtherSteps j r)
    (i : Marks 16 r) (o : Marks 48 r) : put j other i o j = (i, o) := by
  simp [put, Equiv.funSplitAt_symm_apply]

theorem put_elsewhere {L r : ℕ} (j : Fin L) (other : OtherSteps j r)
    (i : Marks 16 r) (o : Marks 48 r) {t : Fin L} (ht : t ≠ j) :
    put j other i o t = other ⟨t, ht⟩ := by simp [put, Equiv.funSplitAt_symm_apply, ht]

/-- In the uniform schedule, the current insider and outsider marks are independent
uniform sets even after the full schedule away from this step has been exposed. -/
theorem mean_schedule_at {L r : ℕ} (j : Fin L) (f : Schedule L r → ℝ) :
    mean f = mean (fun other : OtherSteps j r ↦ mean (fun i : Marks 16 r ↦
      mean (fun o : Marks 48 r ↦ f (put j other i o)))) := by
  rw [mean_equiv (Equiv.funSplitAt j (MarkPair r)), mean_pair, mean_swap]
  apply mean_congr
  intro other
  exact mean_pair _

/-- The reserve replies and the reply for each marked ID in each ordered level block.
A row-local numerical or gradient decoder can already be composed with these fields. -/
structure Cutoff (Reply : Type*) (L r : ℕ) where
  reserveI : Fin 16 → Reply
  reserveO : Fin 48 → Reply
  markI : Fin L → Marks 16 r → Fin 16 → Reply
  markO : Fin L → Marks 48 r → Fin 48 → Reply

namespace Cutoff

variable {Reply : Type*} {L r : ℕ} (c : Cutoff Reply L r)

def scan {α : Type*} (reserve : α) (change : ℕ → Option α) : ℕ → α
  | 0 => reserve
  | t + 1 => (change t).getD (scan reserve change t)

private theorem scan_congr {α : Type*} (reserve : α) (f g : ℕ → Option α) (n : ℕ)
    (h : ∀ t < n, f t = g t) : scan reserve f n = scan reserve g n := by
  induction n with
  | zero => rfl
  | succ t ih =>
    rw [scan, scan, h t (Nat.lt_succ_self _), ih (fun a ha ↦ h a (by omega))]

/-- The first mark at or after the cutoff, obtained by scanning from the high reserve. -/
def insider (w : Schedule L r) (cut : ℕ) (i : Fin 16) : Reply :=
  scan (c.reserveI i) (fun time ↦ if h : time < L then
    let j : Fin L := ⟨L - (time + 1), by omega⟩
    if i ∈ (w j).1.val then some (c.markI j (w j).1 i) else none
    else none) (L - cut)

/-- The last mark strictly before the cutoff, obtained by scanning from the low reserve. -/
def outsider (w : Schedule L r) (cut : ℕ) (o : Fin 48) : Reply :=
  scan (c.reserveO o) (fun time ↦ if h : time < L then
    let j : Fin L := ⟨time, h⟩
    if o ∈ (w j).2.val then some (c.markO j (w j).2 o) else none
    else none) cut

theorem insider_step (w : Schedule L r) (j : Fin L) (i : Fin 16) :
    c.insider w j.val i = if i ∈ (w j).1.val then c.markI j (w j).1 i
      else c.insider w (j.val + 1) i := by
  have h := j.isLt
  unfold insider
  rw [show L - j.val = (L - (j.val + 1)) + 1 by omega, scan]
  simp only [dite_eq_left (show L - (j.val + 1) < L by omega)]
  have heq : (⟨L - (L - (j.val + 1) + 1), by omega⟩ : Fin L) = j := Fin.ext (by dsimp; omega)
  rw [heq]
  split <;> rfl

theorem outsider_step (w : Schedule L r) (j : Fin L) (o : Fin 48) :
    c.outsider w (j.val + 1) o = if o ∈ (w j).2.val then c.markO j (w j).2 o
      else c.outsider w j.val o := by
  unfold outsider
  rw [scan]
  simp only [dite_eq_left j.isLt]
  split <;> rfl

theorem future_insider {u v : Schedule L r} (j : Fin L) (other : ∀ t, t ≠ j → u t = v t)
    (i : Fin 16) : c.insider u (j.val + 1) i = c.insider v (j.val + 1) i := by
  apply scan_congr
  intro time ht
  have hl : time < L := by omega
  simp only [dite_eq_left hl]
  rw [other _ (fun h ↦ by have := congrArg Fin.val h; dsimp at this; omega)]

theorem past_outsider {u v : Schedule L r} (j : Fin L) (other : ∀ t, t ≠ j → u t = v t)
    (o : Fin 48) : c.outsider u j.val o = c.outsider v j.val o := by
  apply scan_congr
  intro time ht
  have hl : time < L := Nat.lt_trans ht j.isLt
  simp only [dite_eq_left hl]
  rw [other _ (fun h ↦ by have := congrArg Fin.val h; dsimp at this; omega)]

def perfect (w : Schedule L r) (cut : ℕ) : Oracle Reply :=
  Sum.elim (c.insider w cut) (c.outsider w cut)

/-- Take insiders from the left perfect neighbor and outsiders from the right. -/
def bad (w : Schedule L r) (j : Fin L) : Oracle Reply :=
  Sum.elim (c.insider w j.val) (c.outsider w (j.val + 1))

/-- Ordinary replies before inserting either current marked set. An unused reply at an ID
that will be marked has no effect on a path avoiding that ID. -/
def ordinary (w : Schedule L r) (j : Fin L) : Oracle Reply :=
  Sum.elim (c.insider w (j.val + 1)) (c.outsider w j.val)

/-- Freezing all other steps, the right perfect panel does not use the insider marks. -/
theorem right_independent (j : Fin L) {u v : Schedule L r} (other : ∀ t, t ≠ j → u t = v t)
    (ho : (u j).2 = (v j).2) : c.perfect u (j.val + 1) = c.perfect v (j.val + 1) := by
  funext id
  cases id with
  | inl i => exact c.future_insider j other i
  | inr o => simp only [perfect, Sum.elim_inr, outsider_step, ho, c.past_outsider j other o]

/-- Freezing all other steps, the left perfect panel does not use the outsider marks. -/
theorem left_independent (j : Fin L) {u v : Schedule L r} (other : ∀ t, t ≠ j → u t = v t)
    (hi : (u j).1 = (v j).1) : c.perfect u j.val = c.perfect v j.val := by
  funext id
  cases id with
  | inl i => simp only [perfect, Sum.elim_inl, insider_step, hi, c.future_insider j other i]
  | inr o => exact c.past_outsider j other o

/-- The ordinary per-ID assignments are independent of both current marked sets. -/
theorem ordinary_independent (j : Fin L) {u v : Schedule L r} (other : ∀ t, t ≠ j → u t = v t) :
    c.ordinary u j = c.ordinary v j := by
  funext id
  cases id with
  | inl i => exact c.future_insider j other i
  | inr o => exact c.past_outsider j other o

end Cutoff

end

end ProbeLimits.Neighbors
