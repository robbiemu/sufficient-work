module

public import DecisionCertificates.Prefix.Coefficients

/-! Sufficient checks for each record of the integer packed table.
No error estimate for the proposal solver is required. The caller supplies
the exact normal-equation witnesses and the squared integer inequalities
checked by make_summary. We do not verify its ceiling routine or any
floating-point implementation of the verifier. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients

variable {n j m : Nat}

/-! ## Weight-independent integer verifier

F and T list activation columns before and from the current position.
`project A x` is Aᵀx, while `combine A z` is Az. In the script E is the
total activation energy, C = 50d, and a is the first column of T. -/

abbrev Columns (n m : Nat) := Fin m → Vec n

def project (A : Columns n m) (x : Vec n) : Vec m := fun i => dot (A i) x

def combine (A : Columns n m) (z : Vec m) : Vec n := fun i => dot (fun k => A k i) z

def energy : {m : Nat} → Columns n m → Rat
  | 0, _ => 0
  | _ + 1, A => normSq (A 0) + energy (fun k => A k.succ)

private theorem dot_zero (x : Vec n) : dot x (fun _ => 0) = 0 := by
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear 0 0 x x x

private theorem dot_scale (a : Rat) (x y : Vec n) :
    dot x (fun i => a * y i) = a * dot x y := by
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear a 0 y y x

private theorem dot_add (x y z : Vec n) :
    dot x (fun i => y i + z i) = dot x y + dot x z := by
  simpa only [Rat.one_mul] using dot_linear 1 1 y z x

theorem adjoint (A : Columns n m) (x : Vec n) (z : Vec m) :
    dot x (combine A z) = dot (project A x) z := by
  induction m with
  | zero => exact dot_zero x
  | succ m ih =>
    have h := dot_linear (z 0) 1 (A 0)
      (combine (fun k : Fin m => A k.succ) (fun k => z k.succ)) x
    simp only [Rat.one_mul, Rat.mul_comm (z 0), dot_comm x (A 0), ih] at h
    exact h

theorem projection_bound (F : Columns n j) (x : Vec n) :
    normSq (project F x) ≤ energy F * normSq x := by
  induction j with
  | zero => rw [energy, Rat.zero_mul]; exact Rat.le_refl
  | succ j ih =>
    have htail := ih (fun k => F k.succ)
    have hhead := cauchy_schwarz (F 0) x
    unfold project at htail ⊢
    simp only [energy, normSq, dot] at htail hhead ⊢
    grind

/-- The normal operator B = E I + C T Tᵀ and the residual Bh − CDa. -/
def normal (E C : Rat) (T : Columns n m) (x : Vec n) : Vec n :=
  fun i => E * x i + C * combine T (project T x) i

def residual (E C D : Rat) (T : Columns n m) (a h : Vec n) : Vec n :=
  fun i => E * h i + C * (combine T (project T h) i - D * a i)

/-- u is the suffix correction in units of 1/W. With frozen residual
numerators f, it solves (E I + C Tᵀ T)u = −C Tᵀ F f. -/
def FeatureSolution (E C : Rat) (F : Columns n j) (T : Columns n m)
    (f : Vec j) (u : Vec m) : Prop :=
  let v := fun i => combine F f i + combine T u i
  ∀ k, E * u k + C * project T v k = 0

/-- The damped quadratic after clearing denominators and omitting the
constant penalty on the frozen prefix. Here f and u are scaled by W. -/
def objective (E C : Rat) (F : Columns n j) (T : Columns n m) (f : Vec j) (u : Vec m) : Rat :=
  E * normSq u + C * normSq (fun i => combine F f i + combine T u i)

private theorem normSq_add (x y : Vec n) :
    normSq (fun i => x i + y i) = normSq x + 2 * dot x y + normSq y := by
  have h := normSq_linear 1 1 x y
  simp only [Rat.one_mul] at h
  rw [h]
  grind

/-- The cross terms vanish by the suffix normal equations. -/
theorem objective_gap {E C : Rat} {F : Columns n j} {T : Columns n m} {f : Vec j} {u : Vec m}
    (hs : FeatureSolution E C F T f u) (w : Vec m) :
    let δ := fun k => w k - u k
    objective E C F T f w =
      objective E C F T f u + E * normSq δ + C * normSq (combine T δ) := by
  intro δ
  let v := fun i => combine F f i + combine T u i
  have hcross : E * dot u δ + C * dot v (combine T δ) = 0 := by
    have hvec : (fun k => E * u k + C * project T v k) = fun _ => 0 := funext hs
    rw [adjoint, dot_comm u δ, dot_comm (project T v) δ, ← dot_linear, hvec, dot_zero]
  have hw : w = fun k => u k + δ k := by funext k; dsimp [δ]; grind
  have hv : (fun i => combine F f i + combine T (fun k => u k + δ k) i) =
      fun i => v i + combine T δ i := by
    funext i
    simp only [v, combine, dot_add, Rat.add_assoc]
  rw [hw]
  unfold objective
  rw [hv, normSq_add u δ, normSq_add v]
  change _ = E * normSq u + C * normSq v + _ + _
  grind

private theorem zero_of_normSq_zero {x : Vec n} (hx : normSq x = 0) : ∀ k, x k = 0 := by
  induction n with
  | zero => intro k; exact Fin.elim0 k
  | succ n ih =>
    have hhead := sq_nonneg (x 0)
    have htail := normSq_nonneg (fun k : Fin n => x k.succ)
    change x 0 * x 0 + normSq (fun k : Fin n => x k.succ) = 0 at hx
    intro k
    cases k using Fin.cases with
    | zero =>
      have hz : x 0 * x 0 = 0 := by grind
      exact (Rat.mul_eq_zero.mp hz).elim id id
    | succ i => exact ih (x := fun k => x k.succ) (by grind) i

theorem unique_minimum {E C : Rat} {F : Columns n j} {T : Columns n m} {f : Vec j} {u : Vec m}
    (hE : 0 < E) (hC : 0 ≤ C) (hs : FeatureSolution E C F T f u) (w : Vec m) :
    objective E C F T f u ≤ objective E C F T f w ∧
      (objective E C F T f w ≤ objective E C F T f u → w = u) := by
  let δ := fun k => w k - u k
  have hg := objective_gap hs w
  have h₁ := Rat.mul_nonneg (Rat.le_of_lt hE) (normSq_nonneg δ)
  have h₂ := Rat.mul_nonneg hC (normSq_nonneg (combine T δ))
  constructor
  · grind
  intro hw
  have hz : E * normSq δ = 0 := by grind
  have hd := (Rat.mul_eq_zero.mp hz).resolve_left (Rat.ne_of_gt hE)
  funext k
  have := zero_of_normSq_zero hd k
  dsimp [δ] at this
  grind

/-- Pair the key equation with v = Ff + Tu, and the suffix equations
with Tᵀy. The terms involving Tu cancel, leaving the first correction.
We assume the two exact solves exist and obey their displayed equations. -/
theorem affine_of_normal_equations {E C : Rat} (F : Columns n j) (T : Columns n (m + 1))
    (f : Vec j) (u : Vec (m + 1)) (y : Vec n) (hE : 0 < E)
    (hkey : ∀ i, normal E C T y i = C * T 0 i) (hsolve : FeatureSolution E C F T f u) :
    dot (fun k => -project F y k) f = u 0 := by
  let v := fun i => combine F f i + combine T u i
  have hsum : dot y v = dot (project F y) f + dot (project T y) u := by
    rw [dot_add, adjoint, adjoint]
  have hvec : (fun k => E * u k + C * project T v k) = fun _ => 0 := funext hsolve
  have hs := dot_linear E C u (project T v) (project T y)
  rw [hvec, dot_zero] at hs
  have hy : (fun i => E * y i + C * combine T (project T y) i) =
      fun i => C * T 0 i := funext hkey
  have hk := dot_linear E C y (combine T (project T y)) v
  rw [hy, dot_scale, adjoint, dot_comm v y, hsum, dot_comm v (T 0),
      dot_comm (project T v)] at hk
  have hfirst : E * u 0 + C * dot (T 0) v = 0 := hsolve 0
  have heq : E * (u 0 + dot (project F y) f) = 0 := by grind
  have h := (Rat.mul_eq_zero.mp heq).resolve_left (Rat.ne_of_gt hE)
  have hneg := dot_scale (-1) f (project F y)
  simp only [Rat.neg_mul, Rat.one_mul, dot_comm f (project F y)] at hneg
  rw [dot_comm, hneg]
  grind

theorem normal_residual {E C : Rat} (D : Rat) (T : Columns n m) (a h y : Vec n)
    (hkey : ∀ i, normal E C T y i = C * a i) :
    normal E C T (fun i => h i - D * y i) = residual E C D T a h := by
  funext i
  have hi := hkey i
  have hproj : project T (fun k => h k - D * y k) =
      fun k => project T h k - D * project T y k := by
    funext k
    exact dot_sub_mul h y (T k) D
  simp only [normal, residual, combine, hproj, dot_sub_mul] at hi ⊢
  grind

/-- In ‖Bx‖², the cross term is 2EC‖Tᵀx‖². Dropping it and the last
square leaves E²‖x‖², enough to control the projection onto F. -/
private theorem normal_bound {E C : Rat} (F : Columns n j) (T : Columns n m) (x : Vec n)
    (hE : 0 ≤ E) (hC : 0 ≤ C) (hF : energy F ≤ E) :
    E * normSq (project F x) ≤ normSq (normal E C T x) := by
  have hproj := Rat.le_trans (projection_bound F x)
    (Rat.mul_le_mul_of_nonneg_right hF (normSq_nonneg x))
  have hscaled := Rat.mul_le_mul_of_nonneg_left hproj hE
  have hcross := Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg
    (show (0 : Rat) ≤ 2 by decide) hE) hC) (normSq_nonneg (project T x))
  have hlast := Rat.mul_nonneg (sq_nonneg C) (normSq_nonneg (combine T (project T x)))
  unfold normal
  rw [normSq_linear, adjoint]
  change _ ≤ _ + _ * normSq (project T x) + _
  grind

/-- The two nonnegative root ceilings in make_summary need only satisfy
their squared upper bounds. The proposal h/D and rounded coefficients t
may be arbitrary. The exact key y must solve By = Ca. -/
theorem valid_of_residual {r : Entry j} {E C D U α β : Rat}
    (F : Columns n j) (T : Columns n m) (a h y : Vec n)
    (hE : 0 < E) (hC : 0 ≤ C) (hF : energy F ≤ E) (hD : 0 < D)
    (hkey : ∀ i, normal E C T y i = C * a i)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (he : r.e = α + β)
    (hround : normSq (fun i => D * r.t i + U * project F h i) ≤ (D * α) ^ 2)
    (hres : U ^ 2 * normSq (residual E C D T a h) ≤ E * (D * β) ^ 2) :
    r.Valid U (fun i => -project F y i) := by
  let δ := fun i => h i - D * y i
  have hδ := normal_bound F T δ (Rat.le_of_lt hE) hC hF
  rw [normal_residual D T a h y hkey] at hδ
  have htrial : normSq (fun i => U * project F δ i) ≤ (D * β) ^ 2 := by
    rw [normSq_scale]
    apply Rat.le_of_mul_le_mul_left _ hE
    rw [← Rat.mul_assoc, Rat.mul_comm E, Rat.mul_assoc]
    exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_left hδ (sq_nonneg U)) hres
  have hdiff := normSq_sub_le (Rat.mul_nonneg (Rat.le_of_lt hD) hα)
    (Rat.mul_nonneg (Rat.le_of_lt hD) hβ) hround htrial
  have hvec : (fun i => D * r.t i + U * project F h i - U * project F δ i) =
      fun i => D * (r.t i - U * (-project F y i)) := by
    funext i
    simp only [project, δ, dot_sub_mul]
    grind
  rw [hvec, normSq_scale] at hdiff
  unfold Entry.Valid
  apply Rat.le_of_mul_le_mul_left _ (Rat.pow_pos (n := 2) hD)
  rw [he]
  grind

/-! ## A boundary case from drafts/tc-rounding-audit.md

Take X = (1,1,0), raw weights (1/4,3/8,3), cap 2 and trial 63/64 for
the second key. Then E = 2, C = 150, and the residual is −24. At U = 8
the two allowances are 1 and 3. At U = 16 they are 1 and 5. -/

namespace Fixture

def F : Columns 1 1 := fun _ _ => 1
def T : Columns 1 2 := fun k _ => if k = 0 then 1 else 0
def y : Vec 1 := fun _ => 75 / 76
def row : Row := ⟨fun | 0 => 2 | 1 => 3 | _ => 24, 24⟩

def slopes : ∀ j, Vec j
  | 1 => fun k => -project F y k
  | _ => fun _ => 0

def packet (U e : Rat) : Table :=
  ⟨U, fun | 1 => some ⟨fun _ => -U, e⟩ | _ => none⟩

def estimate (U e : Rat) : Sketch :=
  Squared.sketch ((packet U e).center row) ((packet U e).square row)

private theorem key : ∀ i, normal 2 150 T y i = 150 * T 0 i := by decide +kernel

private theorem valid : (packet 16 6).Valid slopes 3 := by
  intro j hj hd r hr
  have : j = 1 ∨ j = 2 := by omega
  rcases this with rfl | rfl
  · change some (Entry.mk (fun _ => -16) 6) = some r at hr
    cases Option.some.inj hr
    refine valid_of_residual (D := 64) (α := 1) (β := 5) F T (T 0) (fun _ => 63) y
      ?_ ?_ ?_ ?_ key ?_ ?_ ?_ ?_ ?_ <;> decide +kernel
  · cases hr

private theorem second : row.affine slopes [0] = 189 / 304 := by
  have h := affine_of_normal_equations F T (row.residuals [0])
    (fun k => if k = 0 then 225 / 38 else 0) y (by decide) key
    (by unfold FeatureSolution; decide +kernel)
  change (3 * row.b 1 + dot (fun k => -project F y k) (row.residuals [0])) / row.W = _
  rw [h]
  decide +kernel

end Fixture

open Fixture in
/-- The coarse bound touches 1/2. The finer table passes and stops at
the cap. Even restarting one step earlier gives the full reference row. -/
theorem packed_example :
    let full := row.affine slopes
    let p := screen (1 / 4) (estimate 16 6) 3
    full [0] = 189 / 304 ∧
    (packet 8 4).read row [0] = (5 / 8, 1 / 64) ∧
    (packet 16 6).read row [0] = (5 / 8, 9 / 1024) ∧
    screen (1 / 4) (estimate 8 4) 3 = [0] ∧ p = [0, 1] ∧
    Certified full (estimate 16 6) 3 p ∧ fallback full 3 1 p = [0, 1, 3] := by
  have hp := screen_certified (row := row) (by decide +kernel) (by decide +kernel) valid
  dsimp only at hp
  rw [show 3 * row.b 0 / row.W = 1 / 4 by decide +kernel] at hp
  refine ⟨second, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel,
    hp.1, ?_⟩
  exact (hp.2 1 (by decide +kernel)).trans
    (show dense (row.affine slopes) 3 = [0, 1, 3] by decide +kernel)

end DecisionCertificates.Prefix.Coefficients
