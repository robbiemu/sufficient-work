module

public import DecisionCertificates.Prefix.Projection

/-! Two-product version of the key certificate in drafts/tc-fast-prefix.md.
The residual uses a computed tail product. Its error is a separate obligation. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients.Split

variable {n m : Nat} {E C : Rat}

/-- The full operator version of Moments.key_decomposition, with any
right-hand side T q, as needed in the older fast-prefix error analysis. -/
theorem applied_key_decomposition {T : Columns n m} {q : Vec m} {k : Vec n}
    (hk : ∀ i, normal E C T k i = C * combine T q i) :
    4 * E * normSq k + C * normSq (fun i => q i - 2 * project T k i) = C * normSq q := by
  have h := normal_energy E C T k
  have scale : dot k (fun i => C * combine T q i) = C * dot k (combine T q) := by
    simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear C 0 (combine T q) k k
  rw [funext hk, scale, adjoint, dot_comm (project T k)] at h
  have he := normSq_linear 1 (-2) q (project T k)
  simp only [Rat.one_mul, Rat.neg_mul, ← Rat.sub_eq_add_neg] at he
  rw [he]
  grind

theorem applied_key_bound (T : Columns n m) (q : Vec m) (hE : 0 < E) (hC : 0 ≤ C) :
    let k := solveNormal E C T (fun i => C * combine T q i)
    4 * E * normSq k ≤ C * normSq q := by
  intro k
  have he := applied_key_decomposition (q := q) (normal_solve hE hC T (fun i => C * combine T q i))
  have := Rat.mul_nonneg hC (normSq_nonneg (fun i => q i - 2 * project T k i))
  grind

private theorem dot_add {a : Nat} (x y z : Vec a) :
    dot x (fun i => y i + z i) = dot x y + dot x z := by
  simpa only [Rat.one_mul] using dot_linear 1 1 y z x

private theorem dot_sub {a : Nat} (x y z : Vec a) :
    dot x (fun i => y i - z i) = dot x y - dot x z := by
  simpa only [Rat.one_mul] using dot_sub_mul y z x 1

/-- For z approximating Tᵀy, isolate the dot error before applying the
residual bound. The first check uses the computed z, and the second uses
the operator bound. Here E y + C (T z − a) is −C times the draft's s. -/
theorem split_trial_bound {T : Columns n m} {a k y : Vec n} {z : Vec m}
    {rs rt : Rat} (hE : 0 < E) (hC : 0 ≤ C)
    (hk : ∀ i, normal E C T k i = C * a i)
    (hs : 0 ≤ rs) (ht : 0 ≤ rt)
    (hr : normSq (fun i => E * y i + C * (combine T z i - a i)) ≤ (E * rs) ^ 2)
    (hz : C * normSq (fun i => z i - project T y i) ≤ 4 * E * rt ^ 2) :
    normSq (fun i => y i - k i) ≤ (rs + rt) ^ 2 := by
  let δ := fun i => z i - project T y i
  let u := solveNormal E C T (fun i => C * combine T δ i)
  have hu : ∀ i, normal E C T u i = C * combine T δ i := normal_solve hE hC T _
  have hup : normSq u ≤ rt ^ 2 :=
    Rat.le_of_mul_le_mul_left (Rat.le_trans (applied_key_bound T δ hE hC) hz)
      (Rat.mul_pos (by decide) hE)
  have hr' : residual E C 1 T a (fun i => y i + u i) =
      fun i => E * y i + C * (combine T z i - a i) := by
    have hpro : project T (fun i => y i + u i) =
        fun i => project T y i + project T u i := by
      funext i
      exact dot_add (T i) y u
    funext i
    have hi := hu i
    simp only [residual, normal, hpro, combine, δ, dot_add, dot_sub, Rat.one_mul] at hi ⊢
    grind
  rw [← hr'] at hr
  have hb := Moments.trial_bound hE hC hk hr
  have hdiff := normSq_sub_le hs ht hb hup
  have hvec : (fun i => y i + u i - k i - u i) = fun i => y i - k i := by
    funext i
    grind
  rwa [hvec] at hdiff

/-- Combine the two product checks with the packed projection criterion. -/
theorem split_valid {j : Nat} {T : Columns n m} {F : Columns n j} {a k : Vec n}
    {z : Vec m} {U gain rs rt : Rat} {r : Entry j} {t : Projected.Trial n j}
    (hE : 0 < E) (hC : 0 ≤ C) (hk : ∀ i, normal E C T k i = C * a i)
    (hU : 0 < U) (hg : 0 ≤ gain) (hf : energy F ≤ gain ^ 2)
    (h : Projected.Checked F U gain r t)
    (hs : 0 ≤ rs) (ht : 0 ≤ rt) (he : t.keyError = rs + rt)
    (hr : normSq (fun i => E * t.y i + C * (combine T z i - a i)) ≤ (E * rs) ^ 2)
    (hz : C * normSq (fun i => z i - project T t.y i) ≤ 4 * E * rt ^ 2) :
    r.Valid U (fun i => -project F k i) := by
  apply Projected.valid_of_key hU hg hf h
  rw [he]
  exact split_trial_bound hE hC hk hs ht hr hz

/-- Counterexample to dropping the check on z − Tᵀy. The unverified
tail product z = (1,0) makes the other residual vanish with y = 0.
These rational trials are adversarial, not native-rounding examples. -/
theorem unchecked_tail :
    let A := Fixture.activations
    let T := free A 1 (by decide)
    let E := energy A
    let C := c2Factor 3
    let y : Vec 1 := fun _ => 0
    let z : Vec 2 := fun i => if i = 0 then 1 else 0
    let packet : Table := ⟨8, fun | 1 => some ⟨fun _ => 0, 0⟩ | _ => none⟩
    let row := Fixture.row
    let est := Squared.sketch (packet.center row) (packet.square row)
    normSq (fun i => E * y i + C * (combine T z i - T 0 i)) = 0 ∧
    normSq (fun i => z i - project T y i) = 1 ∧
    row.full A [0] = 189 / 304 ∧
    dense (row.full A) 2 = [0, 1] ∧ screen (1 / 4) est 3 = [0, 0] := by
  decide +kernel

end DecisionCertificates.Prefix.Coefficients.Split
