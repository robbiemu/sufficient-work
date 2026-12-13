module

public import KVReads.Halfspace.Geometry.Schedule

/-! Field operations and widths for each attempted geometric publication. -/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

variable {R : Type} {d : ℕ}

/-- Every attempted plane system, all pairs against both the sample and
the original rows, and two sign scans for each constructed label. -/
def writerOps (d m s v r : ℕ) :=
  r * squareOps 0 (d+1) + (v^2 * (s+m) + m * (2*v)) * signOps d

private theorem writer_loops (m s v r : ℕ) (hm : 0 < m) :
    r + (v^2 * (s+m) + m * (2*v)) ≤ m * writerEvents s v r := by
  have hr : r ≤ m * (r+1)^2 :=
    ((Nat.le_succ _).trans (Nat.le_self_pow (by decide : 2 ≠ 0) _)).trans
      (Nat.le_mul_of_pos_left _ hm)
  have hs : s + m ≤ m * (s+1) := by
    rw [Nat.mul_succ]
    exact Nat.add_le_add_right (Nat.le_mul_of_pos_left _ hm) _
  have hp : v^2 * (s+m) ≤ m * (v^2 * (s+1)) :=
    (Nat.mul_le_mul_left _ hs).trans_eq (Nat.mul_left_comm _ _ _)
  have hl : 2*v ≤ signatureEvents v := Nat.le_add_right _ _
  rw [writerEvents, Nat.mul_add m _ (signatureEvents _),
    Nat.mul_add m _ (v^2 * (s+1)), Nat.mul_add m _ ((r+1)^2), ← add_assoc]
  exact Nat.add_le_add (Nat.add_le_add (hr.trans (Nat.le_add_left _ _)) hp)
    (Nat.mul_le_mul_left _ hl)

theorem writer_ops_le (hd : d ≤ 128) {m : ℕ} (hm : 0 < m) (s v r : ℕ) :
    writerOps d m s v r ≤ m * writerEvents s v r * eventSteps := by
  have hdim : d+1 ≤ 130 := by omega
  have hw : squareOps 0 (d+1) ≤ eventSteps :=
    (Nat.le_add_right _ _).trans ((Nat.le_add_right _ _).trans
      (simplexOps_le (Nat.zero_le 130) hdim))
  apply le_trans _ (Nat.mul_le_mul_right _ (writer_loops m s v r hm))
  rw [Nat.add_mul]
  exact Nat.add_le_add (Nat.mul_le_mul_left _ hw) (Nat.mul_le_mul_left _ (signOps_le hd))

/-- Includes intersections subsequently discarded by the cube filter.
The width parameter comes from the actual attempted header. -/
theorem writer_system_width (K : R → Key d) (rows : Finset R) (s : List (Key d))
    (hd : d ≤ 128) {f : Fin (d+1) → Plane (d+1)}
    (hf : f ∈ tuples (planes s) (d+1)) (j : Fin (d+1)) :
    Fits (solutionWidth (writerHeight K rows (publish s)))
      (solve (Plane.system f) (fun i => (f i).b) j) := by
  let H := writerHeight K rows (publish s)
  have hk : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^(H+1) :=
    fun _ h => key_of_height ((keyHeight_sample (h := publish s) h).trans (le_max_left _ _))
  have hp (i) := Plane.sized_plane hk (mem_tuples.mp hf i)
  have hb : H+1 ≤ productWidth H :=
    (Nat.le_mul_of_pos_left _ (by decide : 0 < 8)).trans (inputWidth_le H)
  exact Fits.square (by omega : d+1 ≤ 130) ((Nat.succ_pos _).trans_le hb)
    (fun i l => ((hp i).1 l).mono hb) (fun i => (hp i).2.mono hb) j

theorem writer_sign_width (K : R → Key d) (rows : Finset R) (h : Header d)
    (hd : d ≤ 128) {k : Key d} (hk : k ∈ h.sample ∨ ∃ i ∈ rows, K i = k)
    {u v : Point d} (hu : u ∈ h.vertices) (hv : v ∈ h.vertices) :
    Fits (2 * productWidth (writerHeight K rows h)) (form k u * form k v) := by
  have hb : keyHeight k ≤ writerHeight K rows h := by
    rcases hk with hmem | ⟨i, hi, rfl⟩
    · exact (keyHeight_sample hmem).trans (le_max_left _ _)
    · exact (le_sup (f := fun i => keyHeight (K i)) hi).trans
        ((le_max_right _ _).trans (le_max_right _ _))
  exact fits_signProduct hd hb
    (fits_vertex ((pointHeight_vertex hu).trans (le_max_left _ _)))
    (fits_vertex ((pointHeight_vertex hv).trans (le_max_left _ _)))

end KVReads.Halfspace.Geometry
