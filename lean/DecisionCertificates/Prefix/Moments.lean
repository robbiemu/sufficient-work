module

public import DecisionCertificates.Prefix.Solves

/-! Sample moments for the C2 suffix in drafts/tc-moment-suffix.md.
All quantities are rational, with A in the units of the activation inputs,
E = ‖A‖² and C = 50d. The numerical bounds below are obligations on the
caller. We do not model binary64 operations or the native checker. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients.Moments

variable {n m d : Nat} {E C : Rat}

private theorem scale_dot (x y : Vec n) (a : Rat) :
    dot x (fun i => a * y i) = a * dot x y := by
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear a 0 y y x

def basis (j : Fin m) : Vec m := fun i => if i = j then 1 else 0

private theorem basis_dot (j : Fin m) (x : Vec m) : dot (basis j) x = x j := by
  induction m with
  | zero => exact Fin.elim0 j
  | succ m ih =>
    cases j using Fin.cases with
    | zero =>
      have hz := scale_dot (fun i : Fin m => x i.succ) (fun _ => 0) 0
      rw [dot_comm] at hz
      simp only [Rat.zero_mul] at hz
      simp [basis, dot, Fin.succ_ne_zero, Rat.one_mul, hz, Rat.add_zero]
    | succ j =>
      have hn : (0 : Fin (m + 1)) ≠ j.succ := Ne.symm (Fin.succ_ne_zero j)
      simpa [dot, basis, hn, Rat.zero_mul, Rat.zero_add] using! ih j (fun i => x i.succ)

/-- Pair Bk = C Tⱼ with k and complete the square in Tᵀk. The
nonnegative remainder uses the same column j on both sides. -/
theorem key_decomposition {T : Columns n m} {k : Vec n} (j : Fin m)
    (hk : ∀ i, normal E C T k i = C * T j i) :
    4 * E * normSq k + C * normSq (fun i => basis j i - 2 * project T k i) = C := by
  have h := normal_energy E C T k
  rw [funext hk, scale_dot, dot_comm k] at h
  have hb : normSq (basis j) = 1 := by rw [normSq, basis_dot]; simp [basis]
  have he := normSq_linear 1 (-2) (basis j) (project T k)
  rw [basis_dot, hb] at he
  simp only [Rat.one_mul, Rat.neg_mul, ← Rat.sub_eq_add_neg] at he
  rw [he]
  change C * project T k j = _ at h
  grind

/-- Equivalently ‖k‖² ≤ 1/(4λ) when λ = E/C and E,C > 0. -/
theorem key_bound {T : Columns n m} {k : Vec n} (j : Fin m) (hC : 0 ≤ C)
    (hk : ∀ i, normal E C T k i = C * T j i) :
    4 * E * normSq k ≤ C := by
  have he := key_decomposition j hk
  have := Rat.mul_nonneg hC (normSq_nonneg (fun i => basis j i - 2 * project T k i))
  grind

/-- A check on the trial key y uses only its residual By − Ca.
Dropping the nonnegative cross term and last square gives ‖Bx‖² ≥ E²‖x‖². -/
theorem trial_bound {T : Columns n m} {a k y : Vec n} {e : Rat}
    (hE : 0 < E) (hC : 0 ≤ C) (hk : ∀ i, normal E C T k i = C * a i)
    (hr : normSq (residual E C 1 T a y) ≤ (E * e) ^ 2) :
    normSq (fun i => y i - k i) ≤ e ^ 2 := by
  let δ := fun i => y i - 1 * k i
  have hδ : E ^ 2 * normSq δ ≤ normSq (normal E C T δ) := by
    have hcross := Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg
      (show (0 : Rat) ≤ 2 by decide) (Rat.le_of_lt hE)) hC) (normSq_nonneg (project T δ))
    have hlast := Rat.mul_nonneg (sq_nonneg C) (normSq_nonneg (combine T (project T δ)))
    unfold normal
    rw [normSq_linear, adjoint]
    change _ ≤ _ + _ * normSq (project T δ) + _
    grind
  rw [normal_residual 1 T a y k hk] at hδ
  have h := Rat.le_trans hδ hr
  simp only [δ, Rat.one_mul] at h
  apply Rat.le_of_mul_le_mul_left _ (Rat.pow_pos (n := 2) hE)
  grind

def key (E C : Rat) (T : Columns n (m + 1)) : Vec n :=
  solveNormal E C T (fun i => C * T 0 i)

def weight (row : Row) (j : Nat) : Rat := 3 * row.b j / row.W

/-- The moment uses the actual frozen codes in grid units. -/
def moment (row : Row) (A : Columns n d) (p : Codes) (hp : p.length < d) : Vec n :=
  combine (frozen A p.length hp) (fun i => (p.get i : Rat) - weight row i.val)

private theorem dot_last {a : Nat} (x y : Vec a) (h : a = m + 1) :
    dot x y = dot (fun i : Fin m => x ⟨i.val, by omega⟩) (fun i => y ⟨i.val, by omega⟩) +
      x ⟨m, by omega⟩ * y ⟨m, by omega⟩ := by
  subst a
  induction m with
  | zero =>
    change x 0 * y 0 + 0 = 0 + x 0 * y 0
    grind
  | succ m ih =>
    rw [dot, ih, ← Rat.add_assoc]
    rfl

/-- A single column update realizes the same exact moment in sample space. -/
theorem moment_append (row : Row) (A : Columns n d) (p : Codes) (q : Int)
    (hp : p.length < d) (hq : (p ++ [q]).length < d) :
    moment row A (p ++ [q]) hq = fun i =>
      moment row A p hp i + A ⟨p.length, hp⟩ i * ((q : Rat) - weight row p.length) := by
  funext i
  unfold moment combine frozen
  rw [dot_last _ _ (show (p ++ [q]).length = p.length + 1 by simp)]
  simp [List.get_eq_getElem, List.getElem_append_left, List.getElem_append_right]

theorem full_eq_moment {row : Row} {A : Columns n d} {p : Codes}
    (hE : 0 < energy A) (hW : 0 < row.W) (hp : p.length < d) :
    row.full A p = weight row p.length -
      dot (key (energy A) (c2Factor d) (free A p.length hp)) (moment row A p hp) := by
  let F := frozen A p.length hp
  let k := key (energy A) (c2Factor d) (free A p.length hp)
  have hf : (fun i => (p.get i : Rat) - weight row i.val) =
      fun i => row.W⁻¹ * row.residuals p i := by
    funext i
    have := Rat.mul_inv_cancel row.W (Rat.ne_of_gt hW)
    simp only [weight, Row.residuals, Rat.div_def]
    grind
  have hneg := scale_dot (row.residuals p) (project F k) (-1)
  simp only [Rat.neg_mul, Rat.one_mul, dot_comm (row.residuals p) (project F k)] at hneg
  rw [full_eq_affine row A hE, Row.affine, slopes, dite_eq_left hp, moment, hf, adjoint, scale_dot]
  change (3 * row.b p.length + dot (fun i => -project F k i) (row.residuals p)) / row.W = _
  rw [dot_comm, hneg]
  simp only [weight, Rat.div_def]
  grind

theorem dot_bounds {x y : Vec n} {r : Rat}
    (hr : 0 ≤ r) (h : normSq x * normSq y ≤ r ^ 2) :
    -r ≤ dot x y ∧ dot x y ≤ r := by
  have hd := Rat.le_trans (cauchy_schwarz x y) h
  constructor
  · rw [← Rat.not_lt]
    intro hlt
    have := Rat.mul_pos (show 0 < -dot x y - r by grind) (show 0 < -dot x y + r by grind)
    grind
  · rw [← Rat.not_lt]
    intro hlt
    have := Rat.mul_pos (show 0 < dot x y - r by grind) (show 0 < dot x y + r by grind)
    grind

theorem dot_sub (x y z : Vec n) :
    dot x (fun i => y i - z i) = dot x y - dot x z := by
  simpa only [Rat.one_mul] using dot_sub_mul y z x 1

/-- Trial key y, accumulated moment P and outward bounds for one step. -/
structure Trial (n : Nat) where
  y : Vec n
  P : Vec n
  keyError : Rat
  momentNorm : Rat
  momentErrorSq : Rat
  propagated : Rat
  arithmetic : Rat

/-- These are separate numerical obligations. In the draft's notation
the residual is By − Cxⱼ, momentErrorSq is D_P², and propagated bounds
D_P/(2√λ). The center allowance includes the normalization, dot and subtraction. -/
structure Checked (row : Row) (A : Columns n d) (p : Codes) (hp : p.length < d)
    (b : Band) (t : Trial n) : Prop where
  nonneg : 0 ≤ t.keyError ∧ 0 ≤ t.momentNorm ∧ 0 ≤ t.propagated
  keyResidual :
    let T := free A p.length hp
    normSq (residual (energy A) (c2Factor d) 1 T (T 0) t.y) ≤ (energy A * t.keyError) ^ 2
  observed : normSq t.P ≤ t.momentNorm ^ 2
  accumulation : normSq (fun i => moment row A p hp i - t.P i) ≤ t.momentErrorSq
  propagation : c2Factor d * t.momentErrorSq ≤ 4 * energy A * t.propagated ^ 2
  center : (Band.mk b.center t.arithmetic).Contains (weight row p.length - dot t.y t.P)
  budget : t.propagated + t.keyError * t.momentNorm + t.arithmetic ≤ b.radius

variable {A : Columns n d} {row : Row} {p : Codes} {hp : p.length < d}
    {b : Band} {t : Trial n}

/-- Split kᵀP_exact − yᵀP as kᵀ(P_exact − P) + (k − y)ᵀP. -/
theorem contains (hE : 0 < energy A) (hW : 0 < row.W) (h : Checked row A p hp b t) :
    b.Contains (row.full A p) := by
  let T := free A p.length hp
  let k := key (energy A) (c2Factor d) T
  have hC : 0 ≤ c2Factor d := Rat.mul_nonneg (by decide) Rat.natCast_nonneg
  have hk : ∀ i, normal (energy A) (c2Factor d) T k i = c2Factor d * T 0 i :=
    normal_solve hE hC T _
  obtain ⟨he, hn, hg⟩ := h.nonneg
  have hy := trial_bound hE hC hk h.keyResidual
  have hyP := dot_bounds (Rat.mul_nonneg he hn) (Rat.le_trans
    (Rat.mul_le_mul_of_nonneg_right hy (normSq_nonneg t.P))
    (Rat.le_trans (Rat.mul_le_mul_of_nonneg_left h.observed (sq_nonneg t.keyError)) (by grind)))
  have hkP : normSq k * normSq (fun i => moment row A p hp i - t.P i) ≤ t.propagated ^ 2 := by
    apply Rat.le_of_mul_le_mul_left _ (Rat.mul_pos (show (0 : Rat) < 4 by decide) hE)
    rw [← Rat.mul_assoc]
    exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_right (key_bound 0 hC hk) (normSq_nonneg _))
      (Rat.le_trans (Rat.mul_le_mul_of_nonneg_left h.accumulation hC) h.propagation)
  have hd := dot_bounds hg hkP
  rw [dot_comm, dot_sub, dot_comm t.P, dot_comm t.P] at hyP
  rw [dot_sub] at hd
  have hc := h.center
  have hb := h.budget
  rw [full_eq_moment hE hW hp]
  unfold Band.Contains at hc ⊢
  grind

/-- The caller supplies the numerical checks only on successful tests
reached after an already certified prefix. Failed guards may abstain. -/
def ChecksFrom (row : Row) (A : Columns n d) (start : Nat) (estimate : Sketch) : Prop :=
  ∀ p : Codes, start ≤ p.length → ∀ hp : p.length < d,
    p = dense (row.full A) p.length →
    (∀ j, start ≤ j → j < p.length → (estimate (dense (row.full A) j)).StrictMargin) →
    (estimate p).StrictMargin → ∃ t, Checked row A p hp (estimate p) t

/-- Continue from any exact prefix. On a shared stop, even the rows
which got farther may be discarded at the common cut and resumed. -/
def SuffixChallenge : Prop :=
  ∀ {n d : Nat} (row : Row) (A : Columns n d) (p : Codes) (estimate : Sketch),
    0 < energy A → 0 < row.W → p.length ≤ d → p = dense (row.full A) p.length →
    ChecksFrom row A p.length estimate →
    let q := screenFrom estimate p (d - p.length)
    p.length ≤ q.length ∧ q.length ≤ d ∧ q = dense (row.full A) q.length ∧
      (q.length < d → ¬ (estimate q).StrictMargin) ∧
      ∀ k, k ≤ q.length → resume (row.full A) (q.take k) (d - k) = dense (row.full A) d

private theorem run {start k : Nat} {estimate : Sketch}
    (hE : 0 < energy A) (hW : 0 < row.W) (hc : ChecksFrom row A start estimate)
    (fuel : Nat) (hs : start ≤ k) (hd : k + fuel = d)
    (hpass : ∀ j, start ≤ j → j < k → (estimate (dense (row.full A) j)).StrictMargin) :
    let q := screenFrom estimate (dense (row.full A) k) fuel
    k ≤ q.length ∧ q.length ≤ d ∧ q = dense (row.full A) q.length ∧
      (q.length < d → ¬ (estimate q).StrictMargin) := by
  induction fuel generalizing k with
  | zero =>
    simp only [screenFrom, dense_length]
    exact ⟨by omega, by omega, trivial, by omega⟩
  | succ fuel ih =>
    rw [screenFrom]
    split
    · rename_i hm
      obtain ⟨t, ht⟩ := hc (dense (row.full A) k) (by rwa [dense_length])
        (by rw [dense_length]; omega) (by rw [dense_length]) (by rwa [dense_length]) hm
      rw [← code_eq_of_strictMargin (contains hE hW ht) hm]
      have hnext := ih (k := k + 1) (by omega) (by omega) (by
        intro j hj hjk
        rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hjk) with hlt | rfl
        · exact hpass j hj hlt
        · exact hm)
      exact ⟨Nat.le_trans (Nat.le_succ k) hnext.1, hnext.2⟩
    · rename_i hm
      simp only [dense_length]
      exact ⟨by omega, by omega, trivial, fun _ => hm⟩

theorem suffix_certified : SuffixChallenge := by
  intro n d row A p estimate hE hW hd hp hc q
  have h := run hE hW hc (d - p.length) (Nat.le_refl _) (Nat.add_sub_of_le hd)
    (by intro j hj hjp; omega)
  rw [← hp] at h
  obtain ⟨hl, hu, he, hs⟩ := h
  refine ⟨hl, hu, he, hs, ?_⟩
  intro k hk
  have ht : q.take k = dense (row.full A) k :=
    (congrArg (List.take k) he).trans (take_dense _ hk)
  rw [ht, resume_dense, Nat.add_sub_of_le (Nat.le_trans hk hu)]

/-- For A = (10,7,1), λ = 1. At the last column the bound is tight.
Dropping that column from its own normal operator would violate it. -/
theorem sharp_example :
    let A : Columns 1 3 := fun j _ => if j = 0 then 10 else if j = 1 then 7 else 1
    let T := free A 2 (by decide)
    let k := key (energy A) (c2Factor 3) T
    let z := solveNormal (energy A) (c2Factor 3) (dropFirst T) (fun i => c2Factor 3 * T 0 i)
    4 * energy A * normSq k = c2Factor 3 ∧ c2Factor 3 < 4 * energy A * normSq z := by
  decide +kernel

open Fixture in
/-- The exact second scalar is 189/304. Perturb both key and moment,
round the center to 5/8, then enlarge the radius until it touches 1/2. -/
theorem moment_example :
    let b := Band.mk (5 / 8) (1 / 16)
    let t : Trial 1 := ⟨fun _ => 63 / 64, fun _ => -255 / 1024,
      3 / 16, 1 / 4, 1 / 1024 ^ 2, 5 / 1024, 1 / 128⟩
    Checked Fixture.row activations [0] (by decide) b t ∧
      b.Contains (Fixture.row.full activations [0]) ∧ code (Fixture.row.full activations [0]) = 1 ∧
      ¬ (Band.mk b.center (1 / 8)).StrictMargin := by
  intro b t
  have h : Checked Fixture.row activations [0] (by decide) b t := by
    constructor <;> try unfold Band.Contains
    all_goals decide +kernel +revert
  have hb := contains (by decide +kernel) (by decide +kernel) h
  refine ⟨h, hb, (code_eq_of_strictMargin hb ?_).trans ?_, ?_⟩ <;> unfold b <;> decide +kernel

end DecisionCertificates.Prefix.Coefficients.Moments
