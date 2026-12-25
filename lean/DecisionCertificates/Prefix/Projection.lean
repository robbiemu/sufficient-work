module

public import DecisionCertificates.Prefix.Moments

/-! Project checked sample keys onto the frozen columns of a packed prefix
as in scripts/tc_projection.cpp. The numerical checks on decoded rationals
are obligations on the caller. This does not verify binary64 or byte decoding. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients.Projected

variable {n d j : Nat}

structure Trial (n j : Nat) where
  y : Vec n
  z : Vec j
  keyError : Rat
  dotError : Rat
  rounding : Rat

/-- z approximates Fᵀy. The final budget allows an outward ceiling
in units of the packet scale U. -/
structure Checked (F : Columns n j) (U gain : Rat) (r : Entry j) (t : Trial n j) : Prop where
  nonneg : 0 ≤ t.keyError ∧ 0 ≤ t.dotError ∧ 0 ≤ t.rounding
  product : normSq (fun i => project F t.y i - t.z i) ≤ t.dotError ^ 2
  rounding : normSq (fun i => r.t i + U * t.z i) ≤ t.rounding ^ 2
  budget : t.rounding + U * (t.dotError + gain * t.keyError) ≤ r.e

/-- First bound z − Fᵀk, then subtract U times this error from t + Uz. -/
theorem valid_of_key {F : Columns n j} {U gain : Rat} {r : Entry j} {t : Trial n j} {k : Vec n}
    (hU : 0 < U) (hg : 0 ≤ gain) (hf : energy F ≤ gain ^ 2) (h : Checked F U gain r t)
    (hk : normSq (fun i => t.y i - k i) ≤ t.keyError ^ 2) :
    r.Valid U (fun i => -project F k i) := by
  obtain ⟨he, hd, hr⟩ := h.nonneg
  have hp : normSq (fun i => project F t.y i - project F k i) ≤
      (gain * t.keyError) ^ 2 := by
    have hsub : (fun i => project F t.y i - project F k i) =
        project F (fun i => t.y i - k i) := by
      funext i
      simpa only [project, Rat.one_mul] using (dot_sub_mul t.y k (F i) 1).symm
    rw [hsub]
    exact Rat.le_trans (projection_bound F _) (Rat.le_trans
      (Rat.mul_le_mul_of_nonneg_right hf (normSq_nonneg _)) (Rat.le_trans
        (Rat.mul_le_mul_of_nonneg_left hk (sq_nonneg gain)) (by grind)))
  let b := t.dotError + gain * t.keyError
  have hb : 0 ≤ b := Rat.add_nonneg hd (Rat.mul_nonneg hg he)
  have hz : normSq (fun i => U * (t.z i - project F k i)) ≤ (U * b) ^ 2 := by
    have ha := normSq_sub_le (Rat.mul_nonneg hg he) hd hp h.product
    have hvec : (fun i => project F t.y i - project F k i - (project F t.y i - t.z i)) =
        fun i => t.z i - project F k i := by funext i; grind
    rw [hvec, Rat.add_comm] at ha
    rw [normSq_scale, show (U * b) ^ 2 = U ^ 2 * b ^ 2 by grind]
    exact Rat.mul_le_mul_of_nonneg_left ha (sq_nonneg U)
  have hu := Rat.mul_nonneg (Rat.le_of_lt hU) hb
  have hdiff := normSq_sub_le hr hu h.rounding hz
  have hvec : (fun i => r.t i + U * t.z i - U * (t.z i - project F k i)) =
      fun i => r.t i - U * (-project F k i) := by funext i; grind
  rw [hvec] at hdiff
  have hbudget : t.rounding + U * b ≤ r.e := h.budget
  have := Rat.mul_nonneg (show 0 ≤ r.e - (t.rounding + U * b) by grind)
    (show 0 ≤ r.e + (t.rounding + U * b) by grind)
  unfold Entry.Valid
  grind

/-- The gain computed once on the first w columns covers every stored
record through index w, including the last one. -/
theorem shared_gain {A : Columns n d} {w : Nat} {gain : Rat}
    (hw : w < d) (hj : j ≤ w) (hg : energy (frozen A w hw) ≤ gain ^ 2) :
    energy (frozen A j (Nat.lt_of_le_of_lt hj hw)) ≤ gain ^ 2 := by
  rcases Nat.lt_or_eq_of_le hj with hlt | rfl
  · exact Rat.le_trans (frozen_energy (frozen A w hw) hlt) hg
  · exact hg

/-- With packet cap w+1, use one prefix norm and the same suffix
residual checks as in Moments. No exact keys or weight rows are supplied. -/
def Checks (table : Table) (A : Columns n d) : Prop :=
  ∃ w, ∃ hw : w < d, ∃ gain : Rat, 0 ≤ gain ∧ energy (frozen A w hw) ≤ gain ^ 2 ∧
    ∀ j, 0 < j → ∀ hj : j < d, ∀ r, table.entry j = some r →
      let T := free A j hj
      j ≤ w ∧ ∃ t : Trial n j, Checked (frozen A j hj) table.U gain r t ∧
        normSq (residual (energy A) (c2Factor d) 1 T (T 0) t.y) ≤ (energy A * t.keyError) ^ 2

theorem table_valid {A : Columns n d} {table : Table}
    (hE : 0 < energy A) (hU : 0 < table.U) (ht : Checks table A) :
    table.Valid (slopes A) d := by
  obtain ⟨w, hw, gain, hg, hf, hall⟩ := ht
  intro j hj hd r hr
  obtain ⟨hjw, t, hc, hres⟩ := hall j hj hd r hr
  let T := free A j hd
  have hC : 0 ≤ c2Factor d := Rat.mul_nonneg (by decide) Rat.natCast_nonneg
  have hk := normal_solve hE hC T (fun i => c2Factor d * T 0 i)
  rw [slopes, dite_eq_left hd]
  exact valid_of_key hU hg (shared_gain hw hjw hf) hc (Moments.trial_bound hE hC hk hres)

def ProjectionChallenge : Prop :=
  ∀ {n d : Nat} (A : Columns n d) (row : Row) (table : Table),
    0 < energy A → 0 < row.W → 0 < table.U → Checks table A →
    let full := row.full A
    let estimate := Squared.sketch (table.center row) (table.square row)
    let p := screen (3 * row.b 0 / row.W) estimate d
    Certified full estimate d p ∧
      ∀ k, k ≤ p.length → fallback full d k p = dense full d

theorem projected_screen : ProjectionChallenge := by
  intro n d A row table hE hW hU ht
  rw [full_eq_affine row A hE]
  exact screen_certified hW hU (table_valid hE hU ht)

/-- An adversarial rational trial. The true key is zero, y = 1/4,
z = 7/16 and t = −4. The three costs 2, 3/2 and 1/2 all point in
the same direction. With one less unit the screen misses an even tie. -/
theorem boundary :
    let A : Columns 1 3 := fun j _ => if j = 0 then 1 else 0
    let row : Row := ⟨fun | 0 => 2 | 1 => 4 | _ => 24, 24⟩
    let packet := fun e => Table.mk 8 (fun | 1 => some ⟨fun _ => -4, e⟩ | _ => none)
    let est := fun e => Squared.sketch ((packet e).center row) ((packet e).square row)
    Checks (packet 4) A ∧ (packet 4).read row [0] = (5 / 8, 1 / 64) ∧
      row.full A [0] = 1 / 2 ∧ dense (row.full A) 2 = [0, 0] ∧
      screen (1 / 4) (est 4) 3 = [0] ∧ screen (1 / 4) (est 3) 3 = [0, 1] := by
  intro A row packet est
  refine ⟨?_, by decide +kernel +revert⟩
  refine ⟨1, by decide, 1, by decide, by decide +kernel +revert, ?_⟩
  intro j hj hd r hr
  have : j = 1 ∨ j = 2 := by omega
  rcases this with rfl | rfl
  · change some (Entry.mk (fun _ => -4) 4) = some r at hr
    cases Option.some.inj hr
    refine ⟨by decide, ⟨fun _ => 1 / 4, fun _ => 7 / 16, 1 / 4, 3 / 16, 1 / 2⟩, ?_, ?_⟩
    · constructor <;> decide +kernel +revert
    · decide +kernel +revert
  · cases hr

end DecisionCertificates.Prefix.Coefficients.Projected
