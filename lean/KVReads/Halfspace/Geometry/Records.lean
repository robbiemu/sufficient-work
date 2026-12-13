module

public import KVReads.Halfspace.Geometry.VertexWidth
public import KVReads.Halfspace.Geometry.Fanout

/-!
# Storage of the published geometric records

Charge the sample vectors, exact rational vertices, and both subsets in
each label. We allow a full copy of each vertex occurrence. A list uses
a unary length. A scalar uses self-delimiting magnitudes (length in unary
followed by binary digits), with a sign for a numerator. Thus one rational
of height `b` fits `4*(b+2)` bits. The outer tree pays its own addresses,
row counts, child references, sums, and the coordinate mask separately.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

variable {d t : ℕ}

def keyHeight (k : Key d) := univ.sup fun i => (k i).natAbs.log2

def pointHeight (u : Point d) := univ.sup fun i => height (u i)

def headerHeight (h : Header d) :=
  max (h.sample.toFinset.sup keyHeight) (h.vertices.toFinset.sup pointHeight)

def labelHeight (l : Label d) :=
  max (l.pos.sup pointHeight) (l.neg.sup pointHeight)

/-- Includes an upper bound on the sign, both magnitude lengths and digits. -/
def fieldBits (b : ℕ) := 4 * (b + 2)

def headerBits (h : Header d) :=
  h.sample.length + h.vertices.length + 2 +
    (h.sample.length * d + h.vertices.length * (d+1)) * fieldBits (headerHeight h)

def labelBits (l : Label d) :=
  l.pos.card + l.neg.card + 2 +
    (l.pos.card + l.neg.card) * (d+1) * fieldBits (labelHeight l)

theorem keyHeight_le {k : Key d} (hk : ∀ j, (k j).natAbs ≤ 2^t) : keyHeight k ≤ t :=
  Finset.sup_le (fun j _ => log_le (hk j))

theorem pointHeight_le {x : Point d} (hx : ∀ j, Fits t (x j)) : pointHeight x ≤ t :=
  Finset.sup_le (fun j _ => (hx j).height_le)

theorem key_of_height {k : Key d} (hk : keyHeight k ≤ t) (j : Fin d) :
    (k j).natAbs ≤ 2^(t+1) :=
  Nat.lt_log2_self.le.trans <| Nat.pow_le_pow_right (by decide)
    (Nat.add_le_add_right ((le_sup (f := fun i => (k i).natAbs.log2) (mem_univ j)).trans hk) 1)

theorem point_of_height {x : Point d} (hx : pointHeight x ≤ t) (j : Fin (d+1)) :
    Fits (t+1) (x j) :=
  (fits_height _).mono <| Nat.add_le_add_right
    ((le_sup (f := fun i => height (x i)) (mem_univ j)).trans hx) 1

theorem keyHeight_sample {h : Header d} {k : Key d} (hk : k ∈ h.sample) :
    keyHeight k ≤ headerHeight h :=
  (le_sup (f := keyHeight) (List.mem_toFinset.mpr hk)).trans (le_max_left _ _)

theorem pointHeight_vertex {h : Header d} {u : Point d} (hu : u ∈ h.vertices) :
    pointHeight u ≤ headerHeight h :=
  (le_sup (f := pointHeight) (List.mem_toFinset.mpr hu)).trans (le_max_right _ _)

theorem labelHeight_le (h : Header d) (k : Key d) :
    labelHeight (signature h k) ≤ headerHeight h := by
  apply max_le
  · exact Finset.sup_le fun _ hu => pointHeight_vertex (List.mem_toFinset.mp (mem_filter.mp hu).1)
  · exact Finset.sup_le fun _ hu => pointHeight_vertex (List.mem_toFinset.mp (mem_filter.mp hu).1)

theorem label_card_le (h : Header d) (k : Key d) :
    (signature h k).pos.card + (signature h k).neg.card ≤ 2 * h.vertices.length := by
  rw [two_mul]
  exact Nat.add_le_add ((card_filter_le _ _).trans (List.toFinset_card_le _))
    ((card_filter_le _ _).trans (List.toFinset_card_le _))

theorem headerHeight_le (s : List (Key d)) (hd : d ≤ 128)
    (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t) :
    headerHeight (publish s) ≤ vertexFactor * (t+1) := by
  apply max_le
  · apply Finset.sup_le
    intro k hk
    exact (keyHeight_le (hs k (List.mem_toFinset.mp hk))).trans
      ((Nat.le_succ t).trans (Nat.le_mul_of_pos_left _ vertexFactor_pos))
  · exact Finset.sup_le fun _ hu => pointHeight_le (vertex_width s hd hs (List.mem_toFinset.mp hu))

def sampleCap : ℕ := 2^27
def vertexCap : ℕ := 2^3612

theorem vertexCap_pos : 0 < vertexCap := by
  unfold vertexCap
  generalize 3612 = n
  exact Nat.pow_pos (by decide)

theorem publish_cap (s : List (Key d)) (hd : d ≤ 128) (hlen : s.length ≤ 2^27) :
    (publish s).vertices.length ≤ vertexCap := by
  unfold vertexCap
  exact vertex_bound s hd hlen

/-- Both header and label have at most this many vectors. -/
def recordCap : ℕ := sampleCap + 2 * vertexCap

def storageConstant : ℕ :=
  recordCap + 2 + recordCap * 129 * (4 * (vertexFactor + 2))

private theorem storage_bound {v b coords : ℕ} (hv : v ≤ recordCap)
    (hb : b ≤ vertexFactor * (t+1)) (hc : coords ≤ v * 129) :
    v + 2 + coords * fieldBits b ≤ storageConstant * (t+1) := by
  have hlen : v + 2 ≤ (recordCap + 2) * (t+1) :=
    (Nat.add_le_add_right hv _).trans (Nat.le_mul_of_pos_right _ (Nat.succ_pos _))
  have hbits : fieldBits b ≤ 4 * (vertexFactor + 2) * (t+1) := by
    rw [fieldBits, Nat.mul_assoc 4, Nat.add_mul]
    exact Nat.mul_le_mul_left _ (Nat.add_le_add hb (Nat.le_mul_of_pos_right _ (Nat.succ_pos _)))
  rw [storageConstant, Nat.add_mul, Nat.mul_assoc (recordCap * 129)]
  exact Nat.add_le_add hlen (Nat.mul_le_mul (hc.trans (Nat.mul_le_mul_right _ hv)) hbits)

theorem headerBits_le (s : List (Key d)) (hd : d ≤ 128) (hlen : s.length ≤ 2^27)
    (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t) :
    headerBits (publish s) ≤ storageConstant * (t+1) := by
  apply storage_bound _ (headerHeight_le s hd hs)
  · rw [Nat.add_mul]
    exact Nat.add_le_add (Nat.mul_le_mul_left _ (by omega)) (Nat.mul_le_mul_left _ (by omega))
  · exact Nat.add_le_add hlen
      ((publish_cap s hd hlen).trans (Nat.le_mul_of_pos_left _ (by decide : 0 < 2)))

theorem labelBits_le (s : List (Key d)) (k : Key d) (hd : d ≤ 128) (hlen : s.length ≤ 2^27)
    (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t) :
    labelBits (signature (publish s) k) ≤ storageConstant * (t+1) := by
  apply storage_bound _ ((labelHeight_le _ k).trans (headerHeight_le s hd hs))
  · exact Nat.mul_le_mul_left _ (by omega)
  · exact (label_card_le _ k).trans ((Nat.mul_le_mul_left _ (publish_cap s hd hlen)).trans
      (Nat.le_add_left _ _))

end KVReads.Halfspace.Geometry
