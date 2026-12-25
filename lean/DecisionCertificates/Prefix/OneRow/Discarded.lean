module

public import DecisionCertificates.Prefix.OneRow.Challenge

/-! The linear-size check implies a two-sided quadratic bound. Expanding
one discarded row at a time counts each unordered pair exactly once.
The pair slacks in (2) are nonnegative for both signs. -/

@[expose] public section

namespace DecisionCertificates.Prefix.OneRow

open Coefficients

variable {n d : Nat}

private def diag (a z : Vec d) : Rat := dot a (fun k => z k ^ 2)

private theorem diag_add (a b z : Vec d) :
    diag (fun k => a k + b k) z = diag a z + diag b z := by
  unfold diag
  rw [dot_comm, dot_comm a, dot_comm b]
  simpa only [Rat.one_mul] using dot_linear 1 1 a b (fun k => z k ^ 2)

private theorem diag_scale (p : Rat) (a z : Vec d) :
    diag (fun k => p * a k) z = p * diag a z := by
  unfold diag
  rw [dot_comm, dot_comm a]
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear p 0 a a (fun k => z k ^ 2)

private theorem diag_const (p : Rat) (z : Vec d) : diag (fun _ => p) z = p * normSq z := by
  induction d with
  | zero => rw [show normSq z = 0 from rfl, Rat.mul_zero]; rfl
  | succ d ih =>
    change p * z 0 ^ 2 + diag (fun _ => p) (fun k : Fin d => z k.succ) =
      p * (z 0 * z 0 + normSq (fun k : Fin d => z k.succ))
    rw [ih]
    grind

private theorem diag_mono {a b : Vec d} (h : ∀ k, a k ≤ b k) (z : Vec d) :
    diag a z ≤ diag b z := by
  induction d with
  | zero => exact Rat.le_refl
  | succ d ih =>
    have h0 := Rat.mul_le_mul_of_nonneg_right (h 0) (sq_nonneg (z 0))
    have htail := ih (a := fun k => a k.succ) (b := fun k => b k.succ)
      (fun k => h k.succ) (fun k => z k.succ)
    simp only [diag, dot] at htail ⊢
    grind

private theorem abs_sign (a : Rat) : a.abs = a ∨ a.abs = -a := by
  rcases Rat.nonneg_total a with h | h
  · exact Or.inl (Rat.abs_of_nonneg h)
  · exact Or.inr (Rat.abs_of_nonpos (by grind))

/-- The two slacks are |ab|(x ± y)², in an order depending on the sign of ab. -/
private theorem pair (a b x y : Rat) :
    let m := a.abs * b.abs * (x ^ 2 + y ^ 2)
    (-m) ≤ 2 * a * b * x * y ∧ 2 * a * b * x * y ≤ m := by
  have hm : 0 ≤ a.abs * b.abs := Rat.mul_nonneg Rat.abs_nonneg Rat.abs_nonneg
  have h1 := Rat.mul_nonneg hm (sq_nonneg (x - y))
  have h2 := Rat.mul_nonneg hm (sq_nonneg (x + y))
  rcases abs_sign a with ha | ha <;> rcases abs_sign b with hb | hb <;>
    rw [ha, hb] at h1 h2 ⊢ <;> grind

private theorem cross (a x : Rat) (r z : Vec d) :
    let m := a.abs * (l1 r * x ^ 2 + diag (fun k => (r k).abs) z)
    (-m) ≤ 2 * a * x * dot r z ∧ 2 * a * x * dot r z ≤ m := by
  induction d with
  | zero =>
    simp only [l1, diag, dot]
    grind
  | succ d ih =>
    have htail := ih (fun k => r k.succ) (fun k => z k.succ)
    have h0 := pair a (r 0) x (z 0)
    simp only [l1, diag, dot] at htail ⊢
    grind

private def squares (r : Vec d) : Vec d := fun k => r k ^ 2

private def off (r : Vec d) : Vec d := fun k => (r k).abs * (l1 r - (r k).abs)

private theorem off_step (r z : Vec (d + 1)) :
    let t := fun k : Fin d => r k.succ
    let w := fun k : Fin d => z k.succ
    diag (off r) z = (r 0).abs * (l1 t * z 0 ^ 2 + diag (fun k => (t k).abs) w)
      + diag (off t) w := by
  intro t w
  have h : (fun k : Fin d => off r k.succ) =
      fun k => (r 0).abs * (t k).abs + off t k := by
    funext k
    simp only [off, l1, t]
    grind
  change off r 0 * z 0 ^ 2 + diag (fun k : Fin d => off r k.succ) w = _
  rw [h, diag_add, diag_scale]
  have h0 : off r 0 = (r 0).abs * l1 t := by
    simp only [off, l1, t]
    grind
  rw [h0]
  grind

/-- Add the pairs containing the first coordinate to the bounds for
all remaining pairs. This needs no ordering on the discarded samples. -/
private theorem single_row (r z : Vec d) :
    let e := dot r z ^ 2 - diag (squares r) z
    let m := diag (off r) z
    (-m) ≤ e ∧ e ≤ m := by
  induction d with
  | zero =>
    simp only [diag, dot]
    grind
  | succ d ih =>
    let t := fun k : Fin d => r k.succ
    let w := fun k : Fin d => z k.succ
    have htail := ih t w
    have h0 := cross (r 0) (z 0) t w
    have hs : diag (squares r) z = (r 0) ^ 2 * z 0 ^ 2 + diag (squares t) w := rfl
    have hd : dot r z = r 0 * z 0 + dot t w := rfl
    dsimp only
    rw [off_step, hs, hd]
    dsimp only [t, w] at htail h0
    grind

private def b (R : Columns n d) : Vec d := fun k => normSq (R k)

private def g (R : Columns n d) : Vec d := budget R (totals R)

private theorem b_step (R : Columns (n + 1) d) :
    b R = fun k => squares (first R) k + b (rest R) k := by
  funext k
  change R k 0 * R k 0 + b (rest R) k = R k 0 ^ 2 + b (rest R) k
  grind

private theorem g_step (R : Columns (n + 1) d) :
    g R = fun k => off (first R) k + g (rest R) k := by
  funext k
  simp only [g, budget, totals, unpack_ofFn, dot]
  rfl

private theorem discarded (R : Columns n d) (z : Vec d) :
    let e := normSq (combine R z) - diag (b R) z
    let m := diag (g R) z
    (-m) ≤ e ∧ e ≤ m := by
  induction n with
  | zero =>
    have hb : b R = fun _ => 0 := rfl
    have hg : g R = fun _ => 0 := rfl
    dsimp only
    rw [hb, hg, diag_const, show normSq (combine R z) = 0 from rfl]
    grind
  | succ n ih =>
    have htail := ih (rest R)
    have h0 := single_row (first R) z
    have hn : normSq (combine R z) =
        dot (first R) z * dot (first R) z + normSq (combine (rest R) z) := rfl
    dsimp only
    rw [hn, b_step, g_step, diag_add, diag_add]
    grind

private theorem column {a u : Rat} (h : (a - 1).abs + u ≤ 1 / 20) :
    19 ≤ 20 * (a + (-1) * u) ∧ 20 * (a + u) ≤ 21 := by
  have habs : 0 ≤ (a - 1).abs := Rat.abs_nonneg
  have hsign := abs_sign (a - 1)
  grind

/-- Equation (1) gives 19 I ≤ 20(ρ I + Rᵀ R) ≤ 21 I. The result
holds on all vectors, independent of the retained row. -/
theorem quadratic {ρ : Rat} {R : Columns n d} (h : Check ρ R) (z : Vec d) :
    19 * normSq z ≤ 20 * (ρ * normSq z + normSq (combine R z)) ∧
    20 * (ρ * normSq z + normSq (combine R z)) ≤ 21 * normSq z := by
  have hl : ∀ k, 19 ≤ 20 * ((ρ + b R k) + (-1) * g R k) :=
    fun k => (column (h k)).1
  have hu : ∀ k, 20 * ((ρ + b R k) + g R k) ≤ 21 :=
    fun k => (column (h k)).2
  have lower := diag_mono (a := fun _ => 19) hl z
  have upper := diag_mono (b := fun _ => 21) hu z
  rw [diag_const, diag_scale, diag_add, diag_add, diag_const, diag_scale] at lower
  rw [diag_const, diag_scale, diag_add, diag_add, diag_const] at upper
  have he := discarded R z
  grind

/-! ## Streaming construction and damping -/

private theorem sum_step (x : Vec (d + 1)) :
    sumEntries x = x 0 + sumEntries (fun k : Fin d => x k.succ) := by
  simp only [sumEntries, List.ofFn_succ, List.foldr_cons]

theorem sumSquares_eq (x : Vec d) : sumSquares x = normSq x := by
  unfold sumSquares
  induction d with
  | zero => rfl
  | succ d ih =>
    rw [sum_step, ih (fun k => x k.succ)]
    change x 0 ^ 2 + _ = x 0 * x 0 + normSq (fun k : Fin d => x k.succ)
    grind

private theorem sum_abs (x : Vec d) :
    sumEntries (fun k => (x k).abs) = l1 x := by
  induction d with
  | zero => rfl
  | succ d ih => rw [sum_step, ih (fun k => x k.succ), l1]

private theorem sum_b (R : Columns n d) : sumEntries (b R) = energy R := by
  induction d with
  | zero => rfl
  | succ d ih =>
    rw [sum_step, energy]
    exact congrArg (normSq (R 0) + ·) (ih (dropFirst R))

private theorem energy_step (A : Columns (n + 1) d) :
    energy A = normSq (first A) + energy (rest A) := by
  induction d with
  | zero => exact (Rat.zero_add _).symm
  | succ d ih =>
    have h := ih (dropFirst A)
    change (A 0 0 * A 0 0 + normSq (rest A 0)) + energy (dropFirst A) =
      (A 0 0 * A 0 0 + normSq (first (dropFirst A))) +
      (normSq (rest A 0) + energy (rest (dropFirst A)))
    grind

private def remaining (R : Columns n d) {i t : Nat} (h : i + t = n) : Columns t d :=
  fun k j => R k ⟨i + j.val, by omega⟩

private theorem remaining_step {i t : Nat} (R : Columns n d) (h : i + (t + 1) = n) :
    rest (remaining R h) = remaining R (show i + 1 + t = n by omega) := by
  funext k j
  unfold rest remaining
  congr 1
  apply Fin.ext
  simp only [Fin.val_succ]
  omega

private theorem accumulate_spec (R : Columns n d) (i : Nat) (a : Totals d) (t : Nat)
    (h : i + t = n) :
    let u := accumulate R i a t
    let Q := remaining R h
    (∀ k, unpack u.diagonal k = unpack a.diagonal k + b Q k) ∧
    (∀ k, unpack u.offDiag k = unpack a.offDiag k + g Q k) := by
  induction t generalizing i a with
  | zero =>
    dsimp only [accumulate]
    exact ⟨fun _ => (Rat.add_zero _).symm, fun _ => (Rat.add_zero _).symm⟩
  | succ t ih =>
    have hi : i < n := by omega
    let r := first (remaining R h)
    have hs := ih (i + 1) (a.add r) (by omega)
    rw [← remaining_step R h] at hs
    dsimp only
    rw [accumulate, dite_eq_left hi, unpack_ofFn, b_step, g_step]
    constructor
    · intro k
      refine (hs.1 k).trans ?_
      simp only [Totals.add, unpack_ofFn, squares, Rat.add_assoc, r]
    · intro k
      refine (hs.2 k).trans ?_
      simp only [Totals.add, unpack_ofFn, sum_abs, off, Rat.add_assoc, r]

private theorem accumulate_eq (R : Columns n d) :
    let a := accumulate R 0 (Totals.empty d) n
    unpack a.diagonal = b R ∧ unpack a.offDiag = g R := by
  have hr : remaining R (Nat.zero_add n) = R := by
    funext k i
    simp [remaining]
  have h := accumulate_spec R 0 (Totals.empty d) n (Nat.zero_add n)
  rw [hr] at h
  simp only [Totals.empty, unpack_ofFn, Rat.zero_add] at h
  exact ⟨funext h.1, funext h.2⟩

/-- The row-by-row setup gives exactly the same bit, including
equality at 1/20. Its ridge uses the sum of the accumulated diagonal
plus the retained row's energy. -/
theorem build_eq : SetupChallenge := by
  intro n d A
  let a := accumulate (rest A) 0 (Totals.empty d) n
  have h := accumulate_eq (rest A)
  have he : sumSquares (first A) + sumEntries (unpack a.diagonal) = energy A := by
    rw [sumSquares_eq, h.1, sum_b, energy_step]
  have hc : a.Valid (energy A / c2Factor d) ↔ Check (energy A / c2Factor d) (rest A) := by
    unfold Totals.Valid
    rw [h.1, h.2]
    rfl
  dsimp only [build, summarize]
  rw [unpack_ofFn, he]
  congr 1
  exact decide_eq_decide.mpr hc

end DecisionCertificates.Prefix.OneRow
