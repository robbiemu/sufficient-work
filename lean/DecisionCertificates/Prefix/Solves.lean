module

public import DecisionCertificates.Prefix.Residual

/-! Construct the exact rational solves used in Prefix.Residual. The
Sherman–Morrison update adds one suffix column to a smaller normal
operator. It supplies mathematical witnesses independently of the
proposal algorithm used to build a packed table. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients

variable {n m j d : Nat} {E C : Rat}

def dropFirst (T : Columns n (m + 1)) : Columns n m := fun k => T k.succ

private theorem dot_smul (a : Rat) (x y : Vec n) :
    dot x (fun i => a * y i) = a * dot x y := by
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear a 0 y y x

private theorem normal_empty (E C : Rat) (T : Columns n 0) (x : Vec n) (i : Fin n) :
    normal E C T x i = E * x i := by
  change E * x i + C * 0 = _
  rw [Rat.mul_zero, Rat.add_zero]

private theorem normal_step (E C : Rat) (T : Columns n (m + 1)) (x : Vec n) (i : Fin n) :
    normal E C T x i =
      normal E C (dropFirst T) x i + C * dot (T 0) x * T 0 i := by
  change E * x i + C * (T 0 i * dot (T 0) x + combine (dropFirst T) (project (dropFirst T) x) i) = _
  unfold normal
  grind

private theorem normal_sub_mul (E C : Rat) (T : Columns n m) (u z : Vec n) (a : Rat)
    (i : Fin n) :
    normal E C T (fun k => u k - a * z k) i = normal E C T u i - a * normal E C T z i := by
  have hproj : project T (fun k => u k - a * z k) =
      fun k => project T u k - a * project T z k := by
    funext k
    exact dot_sub_mul u z (T k) a
  simp only [normal, combine, hproj, dot_sub_mul]
  grind

theorem normal_energy (E C : Rat) (T : Columns n m) (x : Vec n) :
    dot x (normal E C T x) = E * normSq x + C * normSq (project T x) := by
  induction m with
  | zero =>
    have he : normal E C T x = fun i => E * x i := funext (normal_empty E C T x)
    rw [he, dot_smul, show normSq (project T x) = 0 from rfl, Rat.mul_zero, Rat.add_zero]
    rfl
  | succ m ih =>
    have hs : normal E C T x =
        fun i => 1 * normal E C (dropFirst T) x i + C * dot (T 0) x * T 0 i := by
      funext i
      rw [normal_step, Rat.one_mul]
    have hp : normSq (project T x) =
        dot (T 0) x * dot (T 0) x + normSq (project (dropFirst T) x) := rfl
    rw [hs, dot_linear, ih, dot_comm x (T 0), hp]
    grind

/-- With Bz = v the denominator is at least one, even when v = 0. -/
theorem denominator_pos {T : Columns n m} {v z : Vec n} (hE : 0 < E) (hC : 0 ≤ C)
    (hz : ∀ i, normal E C T z i = v i) : 0 < 1 + C * dot v z := by
  have h := normal_energy E C T z
  rw [funext hz, dot_comm] at h
  have hn := Rat.add_nonneg (Rat.mul_nonneg (Rat.le_of_lt hE) (normSq_nonneg z))
    (Rat.mul_nonneg hC (normSq_nonneg (project T z)))
  rw [h]
  have := Rat.mul_nonneg hC hn
  grind

/-- Store the results of inner solves as vectors. Returning a function
alone can recompute the entire smaller solve at every coordinate. -/
structure Solver (n : Nat) where
  apply : Vec n → Vector Rat n

def unpack (v : Vector Rat n) : Vec n := fun i => v[i.val]

theorem unpack_ofFn (f : Vec n) : unpack (Vector.ofFn f) = f := by
  funext i
  simp [unpack]

/-- A solve map for each suffix. For B + Cvvᵀ, apply the shorter map to
v once, then correct each right-hand side along z = B⁻¹v. -/
def factor (E C : Rat) : {m : Nat} → Columns n m → Solver n
  | 0, _ => ⟨fun b => Vector.ofFn fun i => b i / E⟩
  | _ + 1, T =>
    let tail := factor E C (dropFirst T)
    let v := T 0
    let z := tail.apply v
    ⟨fun b =>
      let u := tail.apply b
      let a := C * dot v (unpack u) / (1 + C * dot v (unpack z))
      Vector.ofFn fun i => unpack u i - a * unpack z i⟩

def solveNormal (E C : Rat) (T : Columns n m) (b : Vec n) : Vec n :=
  unpack ((factor E C T).apply b)

theorem solve_step (E C : Rat) (T : Columns n (m + 1)) (b : Vec n) :
    solveNormal E C T b =
      let u := solveNormal E C (dropFirst T) b
      let z := solveNormal E C (dropFirst T) (T 0)
      let a := C * dot (T 0) u / (1 + C * dot (T 0) z)
      fun k => u k - a * z k := by
  unfold solveNormal
  rw [factor]
  exact unpack_ofFn _

theorem normal_solve (hE : 0 < E) (hC : 0 ≤ C) (T : Columns n m) (b : Vec n) :
    ∀ i, normal E C T (solveNormal E C T b) i = b i := by
  induction m generalizing b with
  | zero =>
    intro i
    have he : solveNormal E C T b = fun k => b k / E := by
      unfold solveNormal
      rw [factor]
      exact unpack_ofFn _
    rw [normal_empty, he, Rat.mul_comm, Rat.div_mul_cancel (Rat.ne_of_gt hE)]
  | succ m ih =>
    let u := solveNormal E C (dropFirst T) b
    let z := solveNormal E C (dropFirst T) (T 0)
    let a := C * dot (T 0) u / (1 + C * dot (T 0) z)
    have hu := ih (dropFirst T) b
    have hz := ih (dropFirst T) (T 0)
    have hd := denominator_pos hE hC hz
    have ha : a * (1 + C * dot (T 0) z) = C * dot (T 0) u :=
      Rat.div_mul_cancel (Rat.ne_of_gt hd)
    have hc : C * (dot (T 0) u - a * dot (T 0) z) = a := by grind
    intro i
    rw [solve_step]
    change normal E C T (fun k => u k - a * z k) i = b i
    rw [normal_step, normal_sub_mul, dot_sub_mul, hu, hz, hc]
    grind

/-- Solve in sample space and project back to the free columns. -/
def correction (E C : Rat) (F : Columns n j) (T : Columns n m) (f : Vec j) : Vec m :=
  let a := solveNormal E C T (combine F f)
  fun k => -C * project T a k

theorem correction_solves (hE : 0 < E) (hC : 0 ≤ C) (F : Columns n j) (T : Columns n m)
    (f : Vec j) : FeatureSolution E C F T f (correction E C F T f) := by
  let a := solveNormal E C T (combine F f)
  have hv : (fun i => combine F f i + combine T (correction E C F T f) i) =
      fun i => E * a i := by
    funext i
    change combine F f i + dot (fun k => T k i) (fun k => -C * project T a k) = _
    rw [dot_smul]
    have hi : E * a i + C * dot (fun k => T k i) (project T a) = combine F f i :=
      normal_solve hE hC T (combine F f) i
    grind
  dsimp only [FeatureSolution]
  rw [hv]
  intro k
  change E * (-C * dot (T k) a) + C * dot (T k) (fun i => E * a i) = 0
  rw [dot_smul]
  grind

theorem correction_unique_minimum (hE : 0 < E) (hC : 0 ≤ C) (F : Columns n j)
    (T : Columns n m) (f : Vec j) (w : Vec m) :
    let u := correction E C F T f
    objective E C F T f u ≤ objective E C F T f w ∧
      (objective E C F T f w ≤ objective E C F T f u → w = u) :=
  unique_minimum hE hC (correction_solves hE hC F T f) w

/-! ## A single activation matrix and the C2 damping rule

For X = A/S the ridge is E/(50d S²), where E = ‖A‖². Clearing
denominators gives the operator E I + C T Tᵀ with C = 50d.
Column j belongs to the nonempty free suffix, starting at index 0. -/

def c2Factor (d : Nat) : Rat := 50 * (d : Rat)

private theorem factor_nonneg (d : Nat) : 0 ≤ c2Factor d :=
  Rat.mul_nonneg (by decide) Rat.natCast_nonneg

def frozen (A : Columns n d) (j : Nat) (hj : j < d) : Columns n j :=
  fun k => A ⟨k.val, Nat.lt_trans k.isLt hj⟩

def free (A : Columns n d) (j : Nat) (hj : j < d) : Columns n (d - (j + 1) + 1) :=
  fun k => A ⟨j + k.val, by omega⟩

private theorem energy_nonneg (A : Columns n d) : 0 ≤ energy A := by
  induction d with
  | zero => exact Rat.le_refl
  | succ d ih => exact Rat.add_nonneg (normSq_nonneg (A 0)) (ih (dropFirst A))

theorem frozen_energy (A : Columns n d) (hj : j < d) :
    energy (frozen A j hj) ≤ energy A := by
  induction j generalizing d with
  | zero => exact energy_nonneg A
  | succ j ih =>
    cases d with
    | zero => omega
    | succ d =>
      exact Rat.add_le_add_left.mpr (ih (dropFirst A) (by omega))

/-- The exact reference defined by solving for the unique minimizing
suffix residual, using the same fixed grid as Row.residuals. -/
def Row.full (row : Row) (A : Columns n d) : Next :=
  fun p =>
    let u := if hp : p.length < d then
      correction (energy A) (c2Factor d) (frozen A p.length hp) (free A p.length hp)
        (row.residuals p) 0
    else 0
    (3 * row.b p.length + u) / row.W

/-- Solve once per column, independently of the weight row. -/
def slopes (A : Columns n d) (j : Nat) : Vec j :=
  if hj : j < d then
    let T := free A j hj
    let y := solveNormal (energy A) (c2Factor d) T (fun i => c2Factor d * T 0 i)
    fun k => -project (frozen A j hj) y k
  else fun _ => 0

theorem full_eq_affine (row : Row) (A : Columns n d) (hE : 0 < energy A) :
    row.full A = row.affine (slopes A) := by
  funext p
  dsimp only [Row.full, Row.affine, slopes]
  by_cases hp : p.length < d
  · rw [dite_eq_left hp, dite_eq_left hp]
    let F := frozen A p.length hp
    let T := free A p.length hp
    have hk := normal_solve hE (factor_nonneg d) T (fun i => c2Factor d * T 0 i)
    have hs := correction_solves hE (factor_nonneg d) F T (row.residuals p)
    rw [affine_of_normal_equations F T _ _ _ hE hk hs]
  · rw [dite_eq_right hp, dite_eq_right hp, dot_comm]
    have h := dot_smul 0 (row.residuals p) (row.residuals p)
    simp only [Rat.zero_mul] at h
    rw [h]

/-- A certificate for every stored record in range. All tests concern
the proposal, allowance and decoded inputs. No exact solve appears here. -/
def Table.Checked (table : Table) (A : Columns n d) : Prop :=
  ∀ j, 0 < j → ∀ hj : j < d, ∀ r, table.entry j = some r →
    let F := frozen A j hj
    let T := free A j hj
    ∃ h : Vec n, ∃ D α β : Rat, 0 < D ∧ 0 ≤ α ∧ 0 ≤ β ∧ r.e = α + β ∧
      normSq (fun k => D * r.t k + table.U * project F h k) ≤ (D * α) ^ 2 ∧
      table.U ^ 2 * normSq (residual (energy A) (c2Factor d) D T (T 0) h) ≤
        energy A * (D * β) ^ 2

theorem checked_valid {A : Columns n d} {table : Table} (hE : 0 < energy A)
    (ht : table.Checked A) : table.Valid (slopes A) d := by
  intro j hj hd r hr
  obtain ⟨h, D, α, β, hD, hα, hβ, he, hround, hres⟩ := ht j hj hd r hr
  let T := free A j hd
  have hk := normal_solve hE (factor_nonneg d) T (fun i => c2Factor d * T 0 i)
  rw [slopes, dite_eq_left hd]
  exact valid_of_residual (frozen A j hd) T (T 0) h _ hE (factor_nonneg d)
    (frozen_energy A hd) hD hk hα hβ he hround hres

/-- Positive energy and scales, and the squared proposal checks, suffice
for the entire prefix and exact restart against the minimizing path. -/
theorem screen_certified_of_residual {A : Columns n d} {table : Table} {row : Row}
    (hE : 0 < energy A) (hW : 0 < row.W) (hU : 0 < table.U) (ht : table.Checked A) :
    let full := row.full A
    let estimate := Squared.sketch (table.center row) (table.square row)
    let p := screen (3 * row.b 0 / row.W) estimate d
    Certified full estimate d p ∧
      ∀ k, k ≤ p.length → fallback full d k p = dense full d := by
  rw [full_eq_affine row A hE]
  exact screen_certified hW hU (checked_valid hE ht)

namespace Fixture

def activations : Columns 1 3 := fun k _ => if k = 2 then 0 else 1

private theorem certified_packet (U e : Rat) (h : U = 8 ∧ e = 4 ∨ U = 16 ∧ e = 6) :
    Certified (row.full activations) (estimate U e) 3 (screen (1 / 4) (estimate U e) 3) := by
  have ht : (packet U e).Checked activations := by
    intro j hj hd r hr
    have : j = 1 ∨ j = 2 := by omega
    rcases this with rfl | rfl
    · change some (Entry.mk (fun _ => -U) e) = some r at hr
      cases Option.some.inj hr
      refine ⟨fun _ => 63, 64, 1, e - 1, ?_⟩
      rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> decide +kernel +revert
    · cases hr
  have hU : 0 < (packet U e).U := by
    rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> decide +kernel
  rw [← show 3 * row.b 0 / row.W = 1 / 4 by decide +kernel]
  exact (screen_certified_of_residual (row := row) (by decide +kernel)
    (by decide +kernel) hU ht).1

end Fixture

open Fixture in
/-- Replay the boundary case in Prefix.Residual with the computed
minimizer. Neither packet needs a supplied key or suffix solution. -/
theorem solved_example :
    let full := row.full activations
    full [0] = 189 / 304 ∧ dense full 3 = [0, 1, 3] ∧
    Certified full (estimate 8 4) 3 [0] ∧ Certified full (estimate 16 6) 3 [0, 1] := by
  have hc := certified_packet 8 4 (by decide +kernel)
  have hf := certified_packet 16 6 (by decide +kernel)
  rw [show screen (1 / 4) (estimate 8 4) 3 = [0] by decide +kernel] at hc
  rw [show screen (1 / 4) (estimate 16 6) 3 = [0, 1] by decide +kernel] at hf
  exact ⟨by decide +kernel, by decide +kernel, hc, hf⟩

end DecisionCertificates.Prefix.Coefficients
