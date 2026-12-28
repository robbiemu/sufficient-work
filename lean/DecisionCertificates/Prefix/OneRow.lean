module

public import DecisionCertificates.Prefix.OneRow.Reader

/-! Derive the coarse squared radius (3) from (1) against the exact
C2 minimizer. Rational polarization at scale 19 replaces a spectral
norm and two square roots. No assumption on an inverse, a solver's
accuracy, or the size of the frozen residuals is needed. -/

@[expose] public section

namespace DecisionCertificates.Prefix.OneRow

open Coefficients

variable {n j m d : Nat} {ρ E C : Rat}

/-! ## Split the quadratic bound at the current position -/

private def join (hj : j < d) (f : Vec j) (u : Vec (d - (j + 1) + 1)) : Vec d :=
  fun i => if hi : i.val < j then f ⟨i.val, hi⟩ else u ⟨i.val - j, by omega⟩

private theorem front_join (hj : j < d) (f : Vec j) (u : Vec (d - (j + 1) + 1)) :
    front (join hj f u) hj = f := by
  funext i
  simp [front, join]

private theorem back_join (hj : j < d) (f : Vec j) (u : Vec (d - (j + 1) + 1)) :
    back (join hj f u) hj = u := by
  funext i
  simp [back, join] <;> omega

private theorem dot_join (hj : j < d) (x : Vec d) (f : Vec j) (u : Vec (d - (j + 1) + 1)) :
    dot x (join hj f u) = dot (front x hj) f + dot (back x hj) u := by
  rw [dot_split (show d = j + (d - (j + 1) + 1) by omega)]
  change dot (front x hj) (front (join hj f u) hj) +
    dot (back x hj) (back (join hj f u) hj) = _
  rw [front_join, back_join]

private theorem normSq_join (hj : j < d) (f : Vec j) (u : Vec (d - (j + 1) + 1)) :
    normSq (join hj f u) = normSq f + normSq u := by
  unfold normSq
  rw [dot_join, front_join, back_join]

private def mix (F : Columns n j) (T : Columns n m) (f : Vec j) (u : Vec m) : Vec n :=
  fun i => combine F f i + combine T u i

private def SplitBound (ρ : Rat) (F : Columns n j) (T : Columns n m) : Prop :=
  ∀ (f : Vec j) (u : Vec m),
    let a := normSq f + normSq u
    let b := ρ * a + normSq (mix F T f u)
    19 * a ≤ 20 * b ∧ 20 * b ≤ 21 * a

private theorem split_bound {R : Columns n d} (h : Check ρ R) (hj : j < d) :
    SplitBound ρ (frozen R j hj) (free R j hj) := by
  intro f u
  have hc : combine R (join hj f u) = mix (frozen R j hj) (free R j hj) f u :=
    funext fun i => dot_join hj (fun k => R k i) f u
  have hq := quadratic h (join hj f u)
  rw [normSq_join, hc] at hq
  exact hq

private theorem dot_zero (x : Vec n) : dot x (fun _ => 0) = 0 := by
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear 0 0 x x x

private theorem dot_scale (a : Rat) (x y : Vec n) :
    dot x (fun i => a * y i) = a * dot x y := by
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear a 0 y y x

private theorem dot_add (x y z : Vec n) :
    dot x (fun i => y i + z i) = dot x y + dot x z := by
  simpa only [Rat.one_mul] using dot_linear 1 1 y z x

private theorem mix_linear (F : Columns n j) (T : Columns n m)
    (f : Vec j) (z x : Vec m) (t : Rat) :
    mix F T f (fun i => 1 * z i + t * x i) =
      fun i => 1 * mix F T f z i + t * combine T x i := by
  funext i
  simp only [mix, combine, dot_linear]
  grind

private theorem suffix_lower {F : Columns n j} {T : Columns n m}
    (h : SplitBound ρ F T) (x : Vec m) :
    19 * normSq x ≤ 20 * (ρ * normSq x + normSq (combine T x)) := by
  have hi := (h (fun _ => 0) x).1
  have h0 : mix F T (fun _ => 0) x = combine T x := by
    funext i
    simp only [mix, combine, dot_zero, Rat.zero_add]
  simpa only [h0, show normSq (fun _ : Fin j => 0) = 0 from dot_zero _, Rat.zero_add] using hi

/-- Apply the lower bound to (f,z+19x) and the upper bound to
(f,z−19x). This controls the mixed term involving the discarded rows. -/
private theorem mixed_lower {F : Columns n j} {T : Columns n m}
    (h : SplitBound ρ F T) (f : Vec j) (z x : Vec m) :
    -(normSq f + normSq z + 19 ^ 2 * normSq x) ≤
      38 * 20 * (ρ * dot z x + dot (mix F T f z) (combine T x) - dot z x) := by
  have hl := (h f (fun i => 1 * z i + 19 * x i)).1
  have hu := (h f (fun i => 1 * z i + (-19) * x i)).2
  rw [mix_linear, normSq_linear, normSq_linear] at hl hu
  grind

/-! ## Proxy and full normal equations -/

private theorem proxy_scale (v : Rat) (y : Vec m) :
    -v / (1 + normSq y) * (1 + normSq y) = -v := by
  have hs := normSq_nonneg y
  exact Rat.div_mul_cancel (by grind)

/-- The proxy satisfies z + (v + yᵀz)y = 0. -/
private theorem proxy_normal (v : Rat) (y x : Vec m) :
    dot (proxy v y) x + (v + dot y (proxy v y)) * dot y x = 0 := by
  have hv := proxy_scale v y
  unfold proxy
  rw [dot_comm _ x, dot_scale, dot_scale, dot_comm x y]
  change (-v / (1 + normSq y)) * dot y x +
    (v + (-v / (1 + normSq y)) * normSq y) * dot y x = 0
  grind

/-- 4s ≤ (1+s)², scaled by the squared proxy coefficient. -/
private theorem proxy_size (v : Rat) (y : Vec m) :
    4 * normSq (proxy v y) ≤ v ^ 2 := by
  let a := -v / (1 + normSq y)
  have hv : (a * (1 + normSq y)) ^ 2 = v ^ 2 := by
    rw [show a * (1 + normSq y) = -v from proxy_scale v y]
    grind
  have h : ∀ t s : Rat, 4 * (t ^ 2 * s) ≤ (t * (1 + s)) ^ 2 := by
    intro t s
    have := sq_nonneg (t * (1 - s))
    grind
  unfold proxy
  rw [normSq_scale]
  rw [← hv]
  exact h a _

/-- Pair the exact suffix normal equation with any free perturbation x.
The first sample contributes (v + yᵀu)(yᵀx). The other samples make up
the final inner product. -/
private theorem full_normal {F : Columns (n + 1) j} {T : Columns (n + 1) m}
    {f : Vec j} {u : Vec m} (hc : 0 < C) (hs : FeatureSolution E C F T f u) (x : Vec m) :
    (E / C) * dot u x +
      (dot (first F) f + dot (first T) u) * dot (first T) x +
      dot (mix (rest F) (rest T) f u) (combine (rest T) x) = 0 := by
  have hmain : E * dot u x + C * dot (mix F T f u) (combine T x) = 0 := by
    have hz : (fun k => E * u k + C * project T (mix F T f u) k) = fun _ => 0 := funext hs
    rw [adjoint, dot_comm u x, dot_comm (project T _) x, ← dot_linear, hz, dot_zero]
  have he := Rat.div_mul_cancel (a := E) (Rat.ne_of_gt hc)
  rw [dot] at hmain
  change E * dot u x + C * ((dot (first F) f + dot (first T) u) * dot (first T) x +
    dot (mix (rest F) (rest T) f u) (combine (rest T) x)) = 0 at hmain
  refine (Rat.mul_eq_zero.mp ?_).resolve_left (Rat.ne_of_gt hc)
  grind

/-- Let u = z + x. Subtract the proxy equation from the exact equation.
The term from the first sample is now a square. -/
private theorem difference {F : Columns n j} {T : Columns n m}
    {f : Vec j} {v : Rat} {u z x y : Vec m} (hu : u = fun i => z i + x i)
    (hfull : ρ * dot u x + (v + dot y u) * dot y x +
      dot (mix F T f u) (combine T x) = 0)
    (hproxy : dot z x + (v + dot y z) * dot y x = 0) :
    ρ * normSq x + normSq (combine T x) + (dot y x) ^ 2 +
      (ρ * dot z x + dot (mix F T f z) (combine T x) - dot z x) = 0 := by
  have hm : mix F T f u = fun i => mix F T f z i + combine T x i := by
    rw [hu]
    simpa only [Rat.one_mul] using mix_linear F T f z x 1
  rw [hm, dot_comm _ (combine T x), dot_add, dot_comm (combine T x) (mix F T f z),
    hu, dot_comm _ x, dot_add, dot_comm x z, dot_add] at hfull
  unfold normSq
  grind

/-- The mixed lower bound controls 38·19‖x‖² from above by
‖(f,z)‖² + 19²‖x‖². After moving the last term to the left, use
the proxy size bound. -/
private theorem perturbation {F : Columns (n + 1) j} {T : Columns (n + 1) m}
    {f : Vec j} {u : Vec m} (hc : 0 < C) (hs : FeatureSolution E C F T f u)
    (hq : SplitBound (E / C) (rest F) (rest T)) :
    let v := dot (first F) f
    let z := proxy v (first T)
    4 * 19 ^ 2 * normSq (fun i => u i - z i) ≤ 4 * normSq f + v ^ 2 := by
  intro v z
  let x := fun i => u i - z i
  have hu : u = fun i => z i + x i := by funext i; dsimp [x]; grind
  have hd := difference hu (full_normal hc hs x) (proxy_normal v (first T) x)
  have h1 := suffix_lower hq x
  have h2 := mixed_lower hq f z x
  have h3 := sq_nonneg (dot (first T) x)
  have h4 : 4 * normSq z ≤ v ^ 2 := proxy_size v (first T)
  grind

private theorem first_sq (x : Vec (m + 1)) : x 0 ^ 2 ≤ normSq x := by
  have ht := normSq_nonneg (fun k : Fin m => x k.succ)
  change x 0 ^ 2 ≤ x 0 * x 0 + normSq (fun k : Fin m => x k.succ)
  grind

private theorem unscale {W u z w K : Rat} (hw : 0 < W)
    (h : 4 * 19 ^ 2 * (u - z) ^ 2 ≤ K) :
    ((w + u) / W - (w + z) / W) ^ 2 ≤ K / (4 * 19 ^ 2 * W ^ 2) := by
  let e := (w + u) / W - (w + z) / W
  have he : e * W = u - z := by
    have h1 := Rat.div_mul_cancel (a := w + u) (Rat.ne_of_gt hw)
    have h2 := Rat.div_mul_cancel (a := w + z) (Rat.ne_of_gt hw)
    unfold e
    grind
  have hd : 0 < 4 * 19 ^ 2 * W ^ 2 := Rat.mul_pos (by decide +kernel) (Rat.pow_pos hw)
  rw [← Rat.not_lt, Rat.div_lt_iff hd, Rat.not_lt]
  change e ^ 2 * (4 * 19 ^ 2 * W ^ 2) ≤ K
  rw [← he] at h
  rw [show e ^ 2 * (4 * 19 ^ 2 * W ^ 2) = 4 * 19 ^ 2 * (e * W) ^ 2 by grind]
  exact h

/-- Equation (3) applies to every prefix of in-range length, whether
reachable from the exact path or not. -/
theorem enclosure : Enclosure := by
  intro n d A row hE hW hcheck p hp
  let F := frozen A p.length hp
  let T := free A p.length hp
  let f := row.residuals p
  let u := correction (energy A) (c2Factor d) F T f
  let v := dot (first F) f
  let z := proxy v (first T)
  have hc : 0 < c2Factor d := Rat.mul_pos (by decide +kernel) (Rat.natCast_pos.mpr (by omega))
  have hs := correction_solves hE (Rat.le_of_lt hc) F T f
  have hq : SplitBound (energy A / c2Factor d) (rest F) (rest T) := split_bound hcheck hp
  have hb : 4 * 19 ^ 2 * (u 0 - z 0) ^ 2 ≤ 4 * normSq f + v ^ 2 :=
    Rat.le_trans (Rat.mul_le_mul_of_nonneg_left
      (first_sq (fun i => u i - z i)) (by decide +kernel)) (perturbation hc hs hq)
  have hok : (summarize A).ok = true := decide_eq_true hcheck
  dsimp only [Row.full, read]
  rw [hok, ite_eq_left rfl, dite_eq_left hp, dite_eq_left hp]
  rw [show (summarize A).y = first A from unpack_ofFn _]
  exact unscale (w := 3 * row.b p.length) hW hb

theorem sound (A : Columns (n + 1) d) (row : Row) (hE : 0 < energy A) (hW : 0 < row.W) :
    Squared.Sound (row.full A) (fun p => (read (summarize A) row p).1)
      (fun p => (read (summarize A) row p).2) d := by
  intro k _ hk _ p hp
  by_cases hc : Check (energy A / c2Factor d) (rest A)
  · have hlen : p.length = k := dense_length _ _
    exact enclosure A row hE hW hc p (by omega)
  · have hfail : (summarize A).ok = false := decide_eq_false hc
    simp only [read, hfail, Bool.false_eq_true, ↓reduceIte] at hp
    exact False.elim ((by decide +kernel : ¬ Squared.Passes (1 / 2) 0) hp)

/-- On a failed matrix check the direct first code is still exact.
Successful reader steps and any earlier shared restart preserve the
full path even when the true or estimated next weight is a tie. -/
theorem solve : Challenge := by
  refine ⟨enclosure, ?_⟩
  intro n d A row hE hW
  have hfirst : row.full A [] = 3 * row.b 0 / row.W := by
    rw [full_eq_affine row A hE]
    simp only [Row.affine, List.length_nil, dot, Rat.add_zero]
  exact Squared.screen_certified hfirst (sound A row hE hW)

/-- A bank may choose any common cut up to the shortest returned
prefix. The examined count is for this row, excluding that restart. -/
theorem run_certified (A : Columns (n + 1) d) (row : Row)
    (hE : 0 < energy A) (hW : 0 < row.W) :
    let S := summarize A
    let r := run S row
    Certified (row.full A) (estimate S row) d r.codes ∧
      r.examined ≤ d ∧
      ∀ k, k ≤ r.codes.length → fallback (row.full A) d k r.codes = dense (row.full A) d := by
  intro S r
  obtain ⟨he, hc⟩ := run_eq S row
  have hh : r.codes = screen (3 * row.b 0 / row.W) (estimate S row) d := he
  rw [hh]
  have hs := solve.2 A row hE hW
  exact ⟨hs.1, by change (run S row).examined ≤ d; rw [hc]; split <;> omega, hs.2⟩

/-- Only positive activation energy is assumed. The streaming setup
and raw grid are computed from the supplied data. -/
theorem raw_certified : RawChallenge := by
  intro n d A x hE
  dsimp only
  rw [build_eq A]
  exact ⟨raw_grid x, raw_units x, run_certified A (raw x) hE (raw_grid x).1⟩

namespace Fixture

/-- A dense 3×3 discarded block with diagonal 1 and off-diagonal e. -/
def matrix (a b c e : Rat) : Columns 4 3 := fun k i =>
  if i.val = 0 then
    if k.val = 0 then a else if k.val = 1 then b else c
  else if i.val = k.val + 1 then 1 else e

def weights (w x y : Rat) : Row :=
  raw (fun k : Fin 3 => if k.val = 0 then w else if k.val = 1 then x else y)

def family (a : Rat) : Columns 4 3 := matrix a 0 1 (1 / 1024)

def demo : Row := weights 5 60 8

/-- The same discarded block and adjacent column products can lead to
different final codes. Both centers pass (3) without any restart. -/
theorem signs :
    let a := build (family 1)
    let b := build (family (-1))
    (∀ k, normSq (family 1 k) = normSq (family (-1) k)) ∧
    (∀ k : Fin 2, dot (family 1 k.castSucc) (family 1 k.succ) =
      dot (family (-1) k.castSucc) (family (-1) k.succ)) ∧
    a.ok = true ∧ b.ok = true ∧
    read a demo [0, 3] = (21 / 40, 5 / 23104) ∧
    read b demo [0, 3] = (11 / 40, 5 / 23104) ∧
    (run a demo).codes = [0, 3, 1] ∧ (run b demo).codes = [0, 3, 0] ∧
    dense (demo.full (family 1)) 3 = [0, 3, 1] ∧
    dense (demo.full (family (-1))) 3 = [0, 3, 0] := by
  decide +kernel

/-- Equality at (1) is allowed. Equality at the squared cell boundary
requires stopping even with a positive margin. -/
theorem equality :
    let A := matrix 0 (3 / 2) (3 / 2) 0
    let S := build A
    let row := weights 19 19 120
    energy A / c2Factor 3 = 1 / 20 ∧ S.ok = true ∧
    read S row [0] = (19 / 40, 1 / 1600) ∧
    Squared.margin (19 / 40) ^ 2 = 1 / 1600 ∧
    (run S row).codes = [0] ∧ (run S row).examined = 2 := by
  decide +kernel

/-- Direct ties round to even. A later tie abstains, and the exact
continuation returns the even negative code. -/
theorem ties :
    let A := matrix 0 0 0 0
    let row := weights 1 (-3) 6
    let r := run (build A) row
    (build A).ok = true ∧ r.codes = [0] ∧ r.examined = 2 ∧
    row.full A [0] = -3 / 2 ∧
    fallback (row.full A) 3 1 r.codes = [0, -2, 3] ∧
    dense (row.full A) 3 = [0, -2, 3] := by
  decide +kernel

/-- Disabling the bit would certify an incorrect second code. -/
theorem missing_check :
    let A : Columns 2 2 := fun k i => if i = 0 then 0 else if k = 0 then 3 else 1
    let row := raw (fun k : Fin 2 => if k = 0 then 1 else 4)
    let S := build A
    let r := run S row
    S.ok = false ∧ r.codes = [1] ∧ r.examined = 1 ∧
    row.full A [1] = 51 / 22 ∧ dense (row.full A) 2 = [1, 2] ∧
    fallback (row.full A) 2 1 r.codes = [1, 2] ∧
    (run { S with ok := true } row).codes = [1, 3] := by
  decide +kernel

theorem zero_row :
    let x : Vec 3 := fun _ => 0
    let A := family 1
    (raw x).W = 1 ∧ gridUnit x = 1 ∧
    (run (build A) (raw x)).codes = [0, 0, 0] ∧
    dense ((raw x).full A) 3 = [0, 0, 0] := by
  decide +kernel

end Fixture

end DecisionCertificates.Prefix.OneRow
