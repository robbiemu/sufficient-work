module

public import WalshSigns.Scan.Packing.Division
public import Mathlib.Data.Nat.GCD.BigOperators
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
# The upward pass

A dyadic tree stores the product and number of leaves of each subtree. We
extend the row order to the next power of two with factors of one. An unpaired
product is thereby carried unchanged. Positions are ordinary array indices.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

inductive Tree where
  | leaf (q : ℕ)
  | fork (width root : ℕ) (left right : Tree)

namespace Tree

def width : Tree → ℕ
  | leaf _ => 1
  | fork w _ _ _ => w

def root : Tree → ℕ
  | leaf q => q
  | fork _ N _ _ => N

/-- The two halves share a read-only input array through shifted indexing.
Four operations at each leaf and sixteen at each fork include the index
arithmetic, reads of the child fields, product, and writes of the new node.
Shifts in the right input view cost one addition per right leaf. -/
def build : ℕ → (ℕ → ℕ) → Run Tree
  | 0, q => ⟨leaf (q 0), 4, q 0⟩
  | h+1, q =>
    let l := build h q
    let r := build h (fun i => q (l.out.width + i))
    let N := l.out.root * r.out.root
    ⟨fork (l.out.width + r.out.width) N l.out r.out,
      l.work + r.work + r.out.width + 16, max N (max l.peak r.peak)⟩

@[simp] theorem build_width (h : ℕ) (q : ℕ → ℕ) : (build h q).out.width = 2^h := by
  induction h generalizing q with
  | zero => rfl
  | succ h ih =>
    rw [build, width]
    simp only [ih, pow_succ, Nat.mul_two]

theorem build_root (h : ℕ) (q : ℕ → ℕ) :
    (build h q).out.root = ∏ i ∈ Finset.range (2^h), q i := by
  induction h generalizing q with
  | zero => simp [build, root]
  | succ h ih =>
    rw [build, root]
    simp only [build_width, ih, pow_succ, Nat.mul_two, Finset.prod_range_add]

/-- None of the products at height `h` can exceed this power of two. -/
def bits (b h : ℕ) : ℕ := 2^h * b

theorem bits_succ (b h : ℕ) : bits b (h+1) = bits b h + bits b h := by
  rw [bits, bits, pow_succ, Nat.mul_two, Nat.add_mul]

variable {q : ℕ → ℕ} {b : ℕ}

def Small (q : ℕ → ℕ) (b : ℕ) : Prop := ∀ i, 0 < q i ∧ q i ≤ 2^b

theorem Small.shift (s : Small q b) (n : ℕ) : Small (fun i => q (n+i)) b :=
  fun i => s (n+i)

structure Built (t : Run Tree) (b h : ℕ) : Prop where
  pos : 0 < t.out.root
  root : t.out.root ≤ 2^bits b h
  work : t.work + 16 ≤ (20+h) * 2^h
  peak : t.peak ≤ t.out.root

theorem build_spec (s : Small q b) (h : ℕ) : Built (build h q) b h := by
  induction h generalizing q with
  | zero => exact ⟨(s 0).1, by simpa [bits, build, root] using (s 0).2, by simp [build], le_rfl⟩
  | succ h ih =>
    let l := build h q
    let r := build h (fun i => q (l.out.width+i))
    have hl : Built l b h := ih s
    have hr : Built r b h := ih (s.shift _)
    refine ⟨Nat.mul_pos hl.pos hr.pos, ?_, ?_, ?_⟩
    · rw [bits_succ, pow_add]
      exact Nat.mul_le_mul hl.root hr.root
    · change l.work + r.work + r.out.width + 16 + 16 ≤ _
      have hw : r.out.width = 2^h := build_width ..
      rw [show 20 + (h+1) = 20 + h + 1 by omega, Nat.add_mul, one_mul, pow_succ, ← mul_assoc]
      have h₁ := hl.work
      have h₂ := hr.work
      omega
    · exact max_le le_rfl (max_le (hl.peak.trans (Nat.le_mul_of_pos_right _ hr.pos))
        (hr.peak.trans (Nat.le_mul_of_pos_left _ hl.pos)))

/-- A cell in either downward pass. During code generation it holds the full
cofactor and one small residue. During decoding the cofactor field stays one. -/
structure Cell where
  c : ℕ
  w : ℕ

/-- A sibling multiplies the incoming value only in the cofactor pass. -/
def factor (cof : Bool) (G : ℕ) : ℕ := if cof then G else 1

structure Cell.Valid (s : Cell) (cof : Bool) (Z : ℤ) (Q N : ℕ) : Prop where
  product : s.c * factor cof N = factor cof Q
  lt : s.w < N
  residue : (s.w : ℤ) ≡ Z * s.c [ZMOD N]

variable {s : Cell} {cof : Bool} {Z : ℤ} {Q F G : ℕ}

/-- `f` is a shared bound for the division depth at both children. -/
def child (cof : Bool) (f F G : ℕ) (s : Cell) : Run Cell :=
  let g := factor cof G
  let d := divide f (s.w * g) F
  let c := s.c * g
  ⟨⟨c, d.out.rem⟩, d.work + 10, max c d.peak⟩

theorem factor_mul (cof : Bool) (F G : ℕ) :
    factor cof (F*G) = factor cof F * factor cof G := by cases cof <;> simp [factor]

theorem Cell.Valid.c_le (h : s.Valid cof Z Q F) (hQ : 0 < Q) : s.c ≤ Q := by
  have hp : 0 < F := (Nat.zero_le _).trans_lt h.lt
  have e := h.product
  cases cof
  · simp [factor] at e
    exact e.le.trans hQ
  · simp [factor] at e
    exact (Nat.le_mul_of_pos_right _ hp).trans_eq e

theorem child_input (h : s.Valid cof Z Q (F*G)) (hf : 0 < F) (hg : 0 < G) :
    s.w * factor cof G ≤ (F*G) * (F*G) := by
  have he : factor cof G ≤ G := by cases cof <;> simp [factor]; exact hg
  exact Nat.mul_le_mul h.lt.le (he.trans (Nat.le_mul_of_pos_left _ hf))

/-- The induction step uses only divisibility by the parent modulus. -/
theorem child_valid {e : ℕ} (h : s.Valid cof Z Q (F*G)) (hf : 0 < F) (hg : 0 < G)
    (he : F*G ≤ 2^e) : (child cof (e+e+1) F G s).out.Valid cof Z Q F := by
  have hsize := (child_input h hf hg).trans (Nat.mul_le_mul he he)
  rw [← pow_add] at hsize
  have hd := divide_spec _ _ _ (fuel_ok hsize hf)
  refine ⟨?_, hd.lt, ?_⟩
  · change s.c * factor cof G * factor cof F = _
    rw [mul_assoc, mul_comm (factor cof G), ← factor_mul, h.product]
  · have hm := (h.residue.of_dvd
      (show (F : ℤ) ∣ ((F*G : ℕ) : ℤ) by rw [Int.natCast_mul]; exact dvd_mul_right ..)).mul_right
        (factor cof G : ℤ)
    change ((divide (e+e+1) (s.w * factor cof G) F).out.rem : ℤ) ≡
      Z * ((s.c * factor cof G : ℕ) : ℤ) [ZMOD F]
    rw [hd.mod, Int.natCast_mul s.c, ← mul_assoc]
    refine Int.ModEq.trans ?_ hm
    rw [Int.natCast_mod, Int.natCast_mul]
    exact Int.mod_modEq _ _

theorem child_within {e : ℕ} (h : s.Valid cof Z Q (F*G)) (hf : 0 < F) (hg : 0 < G)
    (he : F*G ≤ 2^e) (hQ : 0 < Q) (hb : F*G ≤ Q) :
    (child cof (e+e+1) F G s).Within (32*e+30) (2*(Q*Q)) := by
  have hi := child_input h hf hg
  have hsize := hi.trans (Nat.mul_le_mul he he)
  rw [← pow_add] at hsize
  obtain ⟨hw,hp⟩ := divide_within _ _ _ (fuel_ok hsize hf)
  have h1 := (child_valid h hf hg he).c_le hQ
  have h2 := (Nat.le_mul_of_pos_right F hg).trans hb
  have h3 := hi.trans (Nat.mul_le_mul hb hb)
  have h4 := Nat.le_mul_of_pos_right Q hQ
  refine ⟨?_, max_le (h1.trans (by omega)) (hp.trans (by omega))⟩
  change (divide (e+e+1) (s.w * factor cof G) F).work + 10 ≤ _
  omega

end Tree
end WalshSigns.Scan.Packing
