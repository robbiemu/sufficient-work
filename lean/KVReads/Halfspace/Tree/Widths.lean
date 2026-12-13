module

public import KVReads.Halfspace.Tree.Inventory

/-!
# Stored and live widths

Tree construction computes the integer log of the largest key
magnitude bottom up while packing leaf keys. This supplies a bound
for every page of that tree. The range charge combines it with the
prefix length, query and threshold. Values use the native BF16 integer
magnitude cap. Their signed sums need only the additional length bits.
-/

@[expose] public section

namespace KVReads.Halfspace

open Finset

variable {n d m w B : ℕ} {K V : Fin n → Fin d → ℤ}
  {rows : Finset (Fin n)} {H L : Type}

theorem Plan.Checked.key_bits {p : Plan n H L} {check : LocalCheck n H L}
    (checked : p.Checked K check rows) (V : Fin n → Fin d → ℤ) :
    (p.write K V rows).keyBits = rows.sup fun i => Geometry.keyHeight (K i) := by
  induction checked with
  | leaf mem constant =>
    simp only [Plan.write, lookup_ofFn_eq]
    exact le_antisymm (le_sup (f := fun i => Geometry.keyHeight (K i)) mem)
      (Finset.sup_le fun i hi => by rw [constant i hi])
  | branch split _ _ ih =>
    simp only [Plan.write, lookup_ofFn_eq, ih]
    rw [← split.cover, Finset.sup_biUnion]

theorem Block.key_bits (b : Block K V rows) :
    b.inventory.keyBits = rows.sup fun i => Geometry.keyHeight (K i) := by
  obtain ⟨_, checked, written⟩ := b.written
  rw [written, checked.key_bits]

theorem Block.key_bits_le (b : Block K V rows) (hk : ∀ i j, (K i j).natAbs ≤ 2^B) :
    b.inventory.keyBits ≤ B := by
  rw [b.key_bits]
  exact Finset.sup_le fun i _ => Geometry.keyHeight_le (hk i)

theorem Block.key_fits (b : Block K V rows) (i : Fin n) (hi : i ∈ rows) (j : Fin d) :
    (K i j).natAbs ≤ 2^(b.inventory.keyBits + 1) := by
  rw [b.key_bits]
  exact Geometry.key_of_height (le_sup (f := fun i => Geometry.keyHeight (K i)) hi) j

namespace Forest

variable {e : ℕ}

def keyBits : {e m : ℕ} → Forest K V e m → ℕ
  | _, _, .empty => 0
  | _, _, .skip _ older => older.keyBits
  | _, _, .slot _ older b => max b.inventory.keyBits older.keyBits

theorem key_bits (f : Forest K V e m) :
    f.keyBits = (intervalRows n 0 m).sup fun i => Geometry.keyHeight (K i) := by
  induction f with
  | empty =>
    have zero : intervalRows n 0 0 = ∅ := by ext; simp
    simp [keyBits, zero]
  | skip _ _ ih => exact ih
  | @slot e m _ _ b ih =>
    have union : intervalRows n 0 (m + 2 ^ e) =
        intervalRows n m (2 ^ e) ∪ intervalRows n 0 m := by
      ext i
      simp only [mem_intervalRows, mem_union]
      have : 0 < 2 ^ e := Nat.pow_pos (by decide)
      omega
    rw [keyBits, b.key_bits, ih, union, sup_union]

/-- Accounting width shared by all directory slots and blocks. A small
root can be next to an arbitrarily wide one. The directory reserves
enough space for the largest width and for addresses across both. -/
def backingWidth (f : Forest K V e m) : ℕ := max m.log2 f.keyBits

theorem backingWidth_le (f : Forest K V e m) (hm : m ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) : f.backingWidth ≤ B := by
  rw [backingWidth, key_bits]
  exact max_le (Geometry.log_le hm) (Finset.sup_le fun i _ => Geometry.keyHeight_le (hk i))

end Forest

namespace Wire

def queryWidth (m : ℕ) (Q : Fin d → ℤ) (T : ℤ) : ℕ :=
  max m.log2 (max (Geometry.keyHeight Q) T.natAbs.log2)

theorem queryWidth_le {Q : Fin d → ℤ} {T : ℤ} (hm : m ≤ 2^B)
    (hq : ∀ j, (Q j).natAbs ≤ 2^B) (ht : T.natAbs ≤ 2^B) :
    queryWidth m Q T ≤ B :=
  max_le (Geometry.log_le hm) (max_le (Geometry.keyHeight_le hq) (Geometry.log_le ht))

theorem size_of_width (h : m.log2 ≤ w) : m ≤ 2^(w+1) :=
  Nat.lt_log2_self.le.trans (Nat.pow_le_pow_right (by decide) (Nat.add_le_add_right h 1))

theorem query_fits {Q : Fin d → ℤ} {T : ℤ} (h : queryWidth m Q T ≤ w) :
    m ≤ 2^(w+1) ∧ (∀ j, (Q j).natAbs ≤ 2^(w+1)) ∧ T.natAbs ≤ 2^(w+1) := by
  simp only [queryWidth, max_le_iff] at h
  exact ⟨size_of_width h.1, Geometry.key_of_height h.2.1, size_of_width h.2.2⟩

/-- Every signed subtotal of a subset, including any partial sum of
disjoint child aggregates, fits the same magnitude bound. -/
theorem signed_sum (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (size : rows.card ≤ 2^(w+1)) (j : Fin d) :
    (∑ i ∈ rows, V i j).natAbs ≤ 2^(w+262) := by
  have scalar : 255 * 2^253 ≤ (2 : ℕ)^261 := by
    rw [show 261 = 8 + 253 by rfl, pow_add]
    exact Nat.mul_le_mul_right _ (by decide : 255 ≤ 2 ^ 8)
  calc
    _ ≤ ∑ i ∈ rows, (V i j).natAbs := Int.natAbs_sum_le _ _
    _ ≤ ∑ _ ∈ rows, 2^261 := sum_le_sum fun i _ => (hv i j).trans scalar
    _ = rows.card * 2^261 := sum_const_nat fun _ _ => rfl
    _ ≤ 2^(w+1) * 2^261 := Nat.mul_le_mul_right _ size
    _ = _ := by rw [← Nat.pow_add]

theorem aggregate_fits (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (size : rows.card ≤ 2^(w+1)) :
    (aggregate V rows).count ≤ 2^(w+1) ∧
      ∀ j, (lookup (aggregate V rows).sum j).natAbs ≤ 2^(w+262) := by
  simp only [aggregate, packedSum_eq]
  exact ⟨size, signed_sum hv size⟩

/-- Magnitude of any dot product at the paid width, after the full
vector dot or after removing a set of coordinates. -/
theorem dot_fits {Q key : Fin d → ℤ} (hd : d ≤ 128)
    (hq : ∀ j, (Q j).natAbs ≤ 2^(w+1)) (hk : ∀ j, (key j).natAbs ≤ 2^(w+1)) :
    (dot Q key).natAbs ≤ 2^(w+w+9) := by
  calc
    _ ≤ ∑ j, (Q j * key j).natAbs := Int.natAbs_sum_le _ _
    _ ≤ ∑ _ : Fin d, 2^(w+1) * 2^(w+1) := by
      apply sum_le_sum
      intro j _
      rw [Int.natAbs_mul]
      exact Nat.mul_le_mul (hq j) (hk j)
    _ = d * (2^(w+1) * 2^(w+1)) := by simp
    _ ≤ 2^7 * (2^(w+1) * 2^(w+1)) := Nat.mul_le_mul_right _ hd
    _ = _ := by rw [← pow_add, ← pow_add, show 7 + (w + 1 + (w + 1)) = w + w + 9 by omega]

end Wire

end KVReads.Halfspace
