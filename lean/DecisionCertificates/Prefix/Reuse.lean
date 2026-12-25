module

public import DecisionCertificates.Prefix.Projection

/-! Reuse on fixed inputs in drafts/tc-projected-keys.md. Prove the
conversion allowance against the verified original key. Resume the
moment screen at any shared prefix cut and the exact solve at a later
or earlier cut. Conversion and propagation errors are numerical inputs. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients.Reuse

open Moments

variable {n d : Nat}

/-- Lift the per-component relative error contract to the two norm
bounds recorded by keep. Binary32 uses u = 2⁻²⁴, and L is the verified
trial norm upper bound. The local contract also fixes an exact zero. -/
theorem conversion_bounds {y z : Vec n} {u L : Rat}
    (hu : 0 ≤ u) (hL : 0 ≤ L) (hy : normSq y ≤ L ^ 2)
    (h : ∀ i, (y i - z i) ^ 2 ≤ u ^ 2 * y i ^ 2) :
    normSq (fun i => z i - y i) ≤ (u * L) ^ 2 ∧
      normSq z ≤ ((1 + u) * L) ^ 2 := by
  have hsum : ∀ {a : Nat} (v w : Vec a),
      (∀ i, (v i - w i) ^ 2 ≤ u ^ 2 * v i ^ 2) →
      normSq (fun i => v i - w i) ≤ u ^ 2 * normSq v := by
    intro a
    induction a with
    | zero => intro v w _; simp [normSq, dot, Rat.mul_zero]
    | succ a ih =>
      intro v w hw
      have hhead := hw 0
      have htail := ih (fun i : Fin a => v i.succ) (fun i => w i.succ)
        (fun i => hw i.succ)
      simp only [normSq, dot] at htail ⊢
      grind
  have hb : normSq (fun i => y i - z i) ≤ (u * L) ^ 2 := Rat.le_trans
    (hsum y z h) (Rat.le_trans (Rat.mul_le_mul_of_nonneg_left hy (sq_nonneg u)) (by grind))
  have hnorm := normSq_sub_le hL (Rat.mul_nonneg hu hL) hy hb
  have hrev : (fun i => z i - y i) = (fun i => (-1) * (y i - z i)) := by funext i; grind
  have hid : (fun i => y i - (y i - z i)) = z := by funext i; grind
  rw [hid] at hnorm
  rw [hrev, normSq_scale]
  grind

/-- y in the original trial passes the residual test. z is its stored
approximation. s bounds the conversion distance and r the enlarged key
allowance. Move the conversion term into the center error, so that the
original residual test need never be claimed for z. -/
theorem checked_of_rounding {row : Row} {A : Columns n d} {p : Codes}
    {hp : p.length < d} {b : Band} {t : Trial n} {z : Vec n} {s r : Rat}
    (hn : 0 ≤ t.keyError ∧ 0 ≤ t.momentNorm ∧ 0 ≤ t.propagated)
    (hr : let T := free A p.length hp
          normSq (residual (energy A) (c2Factor d) 1 T (T 0) t.y) ≤ (energy A * t.keyError) ^ 2)
    (hs : 0 ≤ s) (hz : normSq (fun i => z i - t.y i) ≤ s ^ 2)
    (he : t.keyError + s ≤ r)
    (ho : normSq t.P ≤ t.momentNorm ^ 2)
    (ha : normSq (fun i => moment row A p hp i - t.P i) ≤ t.momentErrorSq)
    (hg : c2Factor d * t.momentErrorSq ≤ 4 * energy A * t.propagated ^ 2)
    (hc : (Band.mk b.center t.arithmetic).Contains (weight row p.length - dot z t.P))
    (hb : t.propagated + r * t.momentNorm + t.arithmetic ≤ b.radius) :
    Checked row A p hp b { t with arithmetic := t.arithmetic + s * t.momentNorm } := by
  refine ⟨hn, hr, ho, ha, hg, ?_, ?_⟩
  · have hbnd := dot_bounds (Rat.mul_nonneg hs hn.2.1) (Rat.le_trans
      (Rat.mul_le_mul_of_nonneg_right hz (normSq_nonneg t.P)) (Rat.le_trans
        (Rat.mul_le_mul_of_nonneg_left ho (sq_nonneg s)) (by grind)))
    rw [dot_comm, Moments.dot_sub, dot_comm t.P, dot_comm t.P] at hbnd
    simp only [Band.Contains] at hc ⊢
    grind
  · have := Rat.mul_le_mul_of_nonneg_right he hn.2.1
    dsimp
    grind

/-- At the second column of X = (1,1,0) the key is 75/76. A distance
allowance after narrowing the checked trial need not bound the new residual.
The displayed numbers are exact rational inputs. The floating operations
that produce such inputs are outside this test. -/
theorem key_distance_not_residual :
    let A := Fixture.activations
    let T := free A 1 (by decide)
    let E := energy A
    let C := c2Factor 3
    let k := Moments.key E C T
    let y : Vec 1 := fun _ => 8888683475073347 / 2^53
    let z : Vec 1 := fun _ => 16556463 / 2^24
    let e : Rat := 1 / 2^38
    let s : Rat := (127 / 128) / 2^24
    let e' : Rat := 1 / 2^24
    k 0 = 75 / 76 ∧
    normSq (residual E C 1 T (T 0) y) ≤ (E * e)^2 ∧
    normSq y ≤ (127 / 128)^2 ∧
    normSq (fun i => z i - y i) ≤ s^2 ∧
    e + s ≤ e' ∧
    normSq (fun i => z i - k i) ≤ e'^2 ∧
    (E * e')^2 < normSq (residual E C 1 T (T 0) z) := by
  decide +kernel

/-- Every verified key packet prefix, cut to the common length, may
seed the checked suffix. Every earlier common cut may seed exact repair. -/
def ReuseChallenge : Prop :=
  ∀ {n d : Nat} (A : Columns n d) (row : Row) (table : Table) (est : Sketch) (cut : Nat),
    0 < energy A → 0 < row.W → 0 < table.U → Projected.Checks table A →
    ChecksFrom row A cut est →
    let p := screen (3 * row.b 0 / row.W) (Squared.sketch (table.center row) (table.square row)) d
    cut ≤ p.length →
    let q := screenFrom est (p.take cut) (d-cut)
    cut ≤ q.length ∧ q.length ≤ d ∧ q = dense (row.full A) q.length ∧
      ∀ j, j ≤ q.length → resume (row.full A) (q.take j) (d - j) = dense (row.full A) d

theorem projected_suffix : ReuseChallenge := by
  intro n d A row table est cut hE hW hU ht hCheck
  intro p hcut q
  have hp := (Projected.projected_screen A row table hE hW hU ht).1
  have hprefix : p.take cut = dense (row.full A) cut :=
    (congrArg (List.take cut) hp.agrees).trans (take_dense _ hcut)
  have hc : cut ≤ d := Nat.le_trans hcut hp.bound
  have hs := Moments.suffix_certified row A (dense (row.full A) cut) est hE hW
    (by rwa [dense_length]) (by rw [dense_length]) (by rwa [dense_length])
  dsimp only at hs
  rw [dense_length] at hs
  dsimp only [q]
  rw [hprefix]
  exact ⟨hs.1, hs.2.1, hs.2.2.1, hs.2.2.2.2⟩

theorem wrong_prefix :
    let A := Fixture.activations
    let row := Fixture.row
    let full := row.full A
    dense full 3 = [0, 1, 3] ∧ resume full [1] 2 ≠ dense full 3 ∧
    0 < energy A ∧ 0 < row.W := by
  decide +kernel

theorem ends_and_ties :
    [-20, -5/2, -3/2, -1/2, 1/2, 3/2, 5/2, 20].map code =
      [-3, -2, -2, 0, 0, 2, 2, 3] ∧
    ¬ (Band.mk (-1 / 2) 0).StrictMargin ∧ ¬ (Band.mk 0 (-1)).StrictMargin ∧
    (Band.mk (-8) 5).StrictMargin ∧ ¬ (Band.mk 8 (11/2)).StrictMargin := by
  decide +kernel

theorem changed_sign :
    let A : Columns 1 3 := fun j _ => if j = 2 then 0 else if j = 0 then 1 else -1
    let row := Fixture.row
    energy A = energy Fixture.activations ∧
    row.full A [0] = 39 / 304 ∧ row.full Fixture.activations [0] = 189 / 304 ∧
    dense (row.full A) 3 = [0, 0, 3] ∧ dense (row.full Fixture.activations) 3 = [0, 1, 3] := by
  decide +kernel

end DecisionCertificates.Prefix.Coefficients.Reuse
