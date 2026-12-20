module

public import WalshSigns.Scan.Packing.Pass
public import WalshSigns.Scan.Packing.Inverse
public import WalshSigns.Scan.Packing.Moduli
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise

/-! # From tree leaves to the CRT equations

The upward tree is stored in the prepared result and reused for every output
column. Each cofactor residue is inverted just once, on the small modulus.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {a Λ b h : ℕ} {q : Fin a → ℕ}

def extend (q : Fin a → ℕ) (j : ℕ) : ℕ := if hj : j < a then q ⟨j,hj⟩ else 1

@[simp] theorem extend_fin (q : Fin a → ℕ) (i : Fin a) : extend q i.val = q i := by
  simp [extend]

theorem Moduli.positive (hq : Moduli q Λ b) (i : Fin a) : 0 < q i :=
  (Nat.zero_le _).trans_lt (hq.large i)

theorem Moduli.padded (hq : Moduli q Λ b) : Tree.Small (extend q) b := by
  intro i
  unfold extend
  split
  · exact ⟨hq.positive _, hq.small _⟩
  · exact ⟨by decide, Nat.two_pow_pos _⟩

/-- A correct cofactor leaf. Values equal to one outside the active range
do not affect the product or its coprimality. -/
structure Leaf (q : Fin a → ℕ) (Q : ℕ) (i : Fin a) (s : Tree.Cell) : Prop where
  valid : s.Valid true 1 Q (q i)
  coprime : (q i).Coprime s.w
  off : ∀ j, i ≠ j → q j ∣ s.c

theorem cofactor_leaf (ha : a ≤ 2^h) (hq : Moduli q Λ b) (i : Fin a) :
    let t := (Tree.build h (extend q)).out
    Leaf q t.root i ((Tree.cofactor b t).out i.val) := by
  let t := (Tree.build h (extend q)).out
  let s := (Tree.cofactor b t).out i.val
  let u := (Finset.range (2^h)).erase i.val
  have hi := i.isLt.trans_le ha
  have hv : s.Valid true 1 t.root (q i) := by
    simpa only [extend_fin] using (Tree.cofactor_spec h hq.padded).1 i.val hi
  have hc : s.c = ∏ j ∈ u, extend q j := by
    apply Nat.eq_of_mul_eq_mul_right (hq.positive i)
    have he : s.c * q i = t.root := hv.product
    have hprod := Finset.prod_erase_mul (Finset.range (2^h)) (extend q) (Finset.mem_range.mpr hi)
    rw [extend_fin] at hprod
    exact he.trans ((Tree.build_root h (extend q)).trans hprod.symm)
  refine ⟨hv, ?_, ?_⟩
  · have hw : s.w = s.c % q i := by
      have e := hv.residue
      rw [one_mul, Int.natCast_modEq_iff] at e
      exact (Nat.mod_eq_of_lt hv.lt).symm.trans e
    rw [hw, Nat.Coprime, Nat.gcd_comm, ← Nat.gcd_rec, hc]
    apply Nat.Coprime.prod_right
    intro j hj
    have hne := (Finset.mem_erase.mp hj).1
    unfold extend
    split
    next hja =>
      exact hq.coprime i ⟨j,hja⟩ (fun e => hne (congrArg Fin.val e.symm))
    next => exact Nat.coprime_one_right _
  · intro j hij
    have hj : j.val ∈ u := Finset.mem_erase.mpr
      ⟨fun e => hij (Fin.ext e.symm), Finset.mem_range.mpr (j.isLt.trans_le ha)⟩
    rw [hc]
    simpa only [extend_fin] using Finset.dvd_prod_of_mem (extend q) hj

variable {Q : ℕ} {i : Fin a} {s : Tree.Cell}

/-- The address follows at most `h` branches. Seven operations per branch
cover a comparison, pointer and width reads, subtraction and loop control. -/
def selector (b h m : ℕ) (s : Tree.Cell) : Run ℕ :=
  let u := inverse b m s.w
  let e := u.out * s.c
  ⟨e, u.work + 7*h + 12, max u.peak e⟩

def selectWork (b h : ℕ) : ℕ := b * (32*(b+1)+44) + 16*(b+1)+19 + 7*h + 12

theorem selector_spec (hq : Moduli q Λ b) (hs : Leaf q Q i s) (hQ : 0 < Q) :
    let r := selector b h (q i) s
    (r.out : ℤ) ≡ 1 [ZMOD q i] ∧
    (∀ j, i ≠ j → (r.out : ℤ) ≡ 0 [ZMOD q j]) ∧
    r.out ≤ Q ∧ r.Within (selectWork b h) (2*Q) := by
  obtain ⟨hl, he, hw, hp⟩ := inverse_spec hs.valid.lt (hq.small i) hs.coprime
  let v := (inverse b (q i) s.w).out
  have hc : s.c * q i = Q := hs.valid.product
  have hp' : 0 < s.c := by
    apply Nat.pos_of_ne_zero
    intro e
    rw [e, zero_mul] at hc
    omega
  have hm := (Nat.le_mul_of_pos_left (q i) hp').trans_eq hc
  have hu : v * s.c ≤ Q :=
    (Nat.mul_le_mul_right _ hl.le).trans_eq ((Nat.mul_comm ..).trans hc)
  refine ⟨?_, ?_, hu, ⟨Nat.add_le_add_right (Nat.add_le_add_right hw _) _,
    max_le (hp.trans (Nat.mul_le_mul_left _ hm)) (hu.trans (by omega))⟩⟩
  · change ((v * s.c : ℕ) : ℤ) ≡ 1 [ZMOD q i]
    have hr := hs.valid.residue
    rw [one_mul] at hr
    rw [Int.natCast_mul]
    exact (hr.symm.mul_left (v : ℤ)).trans he
  · intro j hij
    change ((v * s.c : ℕ) : ℤ) ≡ 0 [ZMOD q j]
    rw [Int.modEq_zero_iff_dvd]
    exact_mod_cast dvd_mul_of_dvd_right (hs.off j hij) v

structure Prepared (a : ℕ) where
  tree : Tree
  codes : Codes (Fin a)

def prepare (b h : ℕ) (q : Fin a → ℕ) : Run (Prepared a) :=
  let t := Tree.build h (extend q)
  let r := Tree.cofactor b t.out
  let e := batch fun i => selector b h (q i) (r.out i.val)
  ⟨⟨t.out, ⟨q, e.out⟩⟩, t.work + r.work + e.work + 8,
   max t.peak (max r.peak e.peak)⟩

def prepareWork (a b h : ℕ) : ℕ :=
  (20+h) * 2^h + (Tree.passWork b h + 4) + (4 + a*(selectWork b h + 6)) + 8

structure Ready (p : Prepared a) (b h Λ : ℕ) : Prop where
  covers : a ≤ 2^h
  stored : p.tree = (Tree.build h (extend p.codes.q)).out
  moduli : Moduli p.codes.q Λ b
  legal : p.codes.Legal Λ
  small : ∀ i, p.codes.e i ≤ p.tree.root

theorem prepare_spec (ha : a ≤ 2^h) (hq : Moduli q Λ b) :
    let p := prepare b h q
    Ready p.out b h Λ ∧ p.Within (prepareWork a b h) (2*(p.out.tree.root * p.out.tree.root)) := by
  let t := Tree.build h (extend q)
  have ht := Tree.build_spec hq.padded h
  have hr := (Tree.cofactor_spec h hq.padded).2
  have he (i : Fin a) := selector_spec (h := h) hq (cofactor_leaf ha hq i) ht.pos
  have hw := batch_within fun i => (he i).2.2.2
  have hh := Nat.le_mul_of_pos_right t.out.root ht.pos
  refine ⟨⟨ha, rfl, hq, ⟨hq.large, ?_, ?_⟩, ?_⟩,
    ⟨Nat.add_le_add_right (Nat.add_le_add (Nat.add_le_add
      ((Nat.le_add_right ..).trans ht.work) hr.work) hw.work) _,
      max_le (ht.peak.trans (hh.trans (Nat.le_mul_of_pos_left _ (by decide : 0 < 2))))
        (max_le hr.peak (hw.peak.trans (Nat.mul_le_mul_left _ hh)))⟩⟩
  · intro i
    simpa only [prepare, batch_out] using (he i).1
  · intro i j hij
    simpa only [prepare, batch_out] using (he j).2.1 i hij
  · intro i
    simpa only [prepare, batch_out] using (he i).2.2.1

end WalshSigns.Scan.Packing
