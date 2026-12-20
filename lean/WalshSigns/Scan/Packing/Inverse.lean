module

public import WalshSigns.Scan.Packing.Division
public import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Tactic.Ring

/-!
# Small inverses

Only the coefficient of the initial residue is needed. The inequality
`r * |v| + s * |u| ≤ q` suffices to control both coefficients and the
intermediate quotient product. Every two divisions at least halve `s`.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

structure Euclid where
  r : ℕ
  s : ℕ
  u : ℤ
  v : ℤ

namespace Euclid

variable {q a b : ℕ} {z : Euclid}

structure Valid (z : Euclid) (q a : ℕ) : Prop where
  bounded : z.r ≤ q
  order : z.s < z.r
  coprime : Nat.Coprime z.r z.s
  coeff : z.u.natAbs ≤ q
  size : z.r * z.v.natAbs + z.s * z.u.natAbs ≤ q
  first : (z.r : ℤ) ≡ z.u * a [ZMOD q]
  second : (z.s : ℤ) ≡ z.v * a [ZMOD q]

theorem initial (ha : a < q) (hc : Nat.Coprime q a) : (Euclid.mk q a 0 1).Valid q a := by
  refine ⟨le_rfl, ha, hc, by simp, by simp, ?_, ?_⟩
  · simp [Int.ModEq]
  · simp [Int.ModEq]

def advance (z : Euclid) (d : QR) : Euclid where
  r := z.s
  s := d.rem
  u := z.v
  v := z.u - (d.quot : ℤ) * z.v

theorem Valid.v_le (hz : z.Valid q a) : z.v.natAbs ≤ q := by
  have hr : 0 < z.r := (Nat.zero_le _).trans_lt hz.order
  exact (Nat.le_mul_of_pos_left _ hr).trans ((Nat.le_add_right ..).trans hz.size)

theorem Valid.advance {d : QR} (hz : z.Valid q a) (hd : d.Spec z.r z.s) :
    (z.advance d).Valid q a := by
  refine ⟨hz.order.le.trans hz.bounded, hd.lt, ?_, hz.v_le, ?_, hz.second, ?_⟩
  · change z.s.gcd d.rem = 1
    rw [hd.mod, Nat.gcd_comm, ← Nat.gcd_rec, Nat.gcd_comm]
    exact hz.coprime
  · have hu : (z.u - (d.quot : ℤ) * z.v).natAbs ≤ z.u.natAbs + d.quot * z.v.natAbs := by
      rw [sub_eq_add_neg]
      apply (Int.natAbs_add_le ..).trans
      rw [Int.natAbs_neg, Int.natAbs_mul, Int.natAbs_natCast]
    show z.s * (z.u - (d.quot : ℤ) * z.v).natAbs + d.rem * z.v.natAbs ≤ q
    apply (Nat.add_le_add_right (Nat.mul_le_mul_left _ hu) _).trans
    apply le_trans _ hz.size
    rw [hd.eqn]
    exact le_of_eq (by ring)
  · have e : (d.rem : ℤ) = z.r - (d.quot : ℤ) * z.s := by
      rw [eq_sub_iff_add_eq]
      exact_mod_cast hd.eqn.symm
    change (d.rem : ℤ) ≡ (z.u - (d.quot : ℤ) * z.v) * a [ZMOD q]
    rw [e, sub_mul, mul_assoc]
    exact hz.first.sub ((Int.ModEq.refl _).mul hz.second)

/-- The division is charged separately. Each step additionally pays the stop
test, coefficient update and accesses to the four fields and two results. -/
def step (b : ℕ) (z : Euclid) : Run Euclid :=
  if z.s = 0 then ⟨z, 2, z.r⟩ else
    let d := divide (b+1) z.r z.s
    let t := z.advance d.out
    ⟨t, d.work + 16, max d.peak (max t.v.natAbs (d.out.quot * z.v.natAbs))⟩

theorem Valid.step (hz : z.Valid q a) (hq : q ≤ 2^b) : (z.step b).out.Valid q a := by
  rw [Euclid.step]
  split
  · exact hz
  next hs =>
    exact hz.advance (divide_spec _ _ _ (fuel_ok (hz.bounded.trans hq) (Nat.pos_of_ne_zero hs)))

theorem Valid.within (hz : z.Valid q a) (hq : q ≤ 2^b) :
    (z.step b).Within (16*(b+1)+20) (2*q) := by
  rw [Euclid.step]
  split
  · exact ⟨by dsimp; omega, hz.bounded.trans (by omega)⟩
  next hs =>
    have h := fuel_ok (hz.bounded.trans hq) (Nat.pos_of_ne_zero hs)
    let d := (divide (b+1) z.r z.s).out
    have hd : d.Spec z.r z.s := divide_spec _ _ _ h
    obtain ⟨hw,hp⟩ := divide_within _ _ _ h
    have ht : d.quot * z.v.natAbs ≤ q :=
      (Nat.mul_le_mul_right _ hd.quot_le).trans ((Nat.le_add_right ..).trans hz.size)
    have hn := (hz.advance hd).v_le
    have hr := hz.bounded
    have hsr := hz.order
    refine ⟨Nat.add_le_add_right hw 16, max_le (hp.trans (by omega))
      (max_le (hn.trans (by omega)) (ht.trans (by omega)))⟩

theorem Valid.half (hz : z.Valid q a) (hq : q ≤ 2^b) :
    2 * (z.step b).out.s ≤ z.r := by
  rw [Euclid.step]
  split
  next h => simp [h]
  next h =>
    let d := (divide (b+1) z.r z.s).out
    have hd : d.Spec z.r z.s :=
      divide_spec _ _ _ (fuel_ok (hz.bounded.trans hq) (Nat.pos_of_ne_zero h))
    show 2 * d.rem ≤ z.r
    have hdq : 0 < d.quot := by
      by_contra he
      have eq := hd.eqn
      rw [show d.quot = 0 by omega, zero_mul] at eq
      have hs := hz.order
      have hr := hd.lt
      omega
    have hs := Nat.le_mul_of_pos_left z.s hdq
    have he := hd.eqn
    have hr := hd.lt
    omega

theorem Valid.two (hz : z.Valid q a) (hq : q ≤ 2^b) :
    2 * ((z.step b).out.step b).out.s ≤ z.s := by
  by_cases hs : z.s = 0
  · simp [Euclid.step, hs]
  · have h := (hz.step hq).half hq
    have hr : (z.step b).out.r = z.s := by simp [Euclid.step, hs, Euclid.advance]
    exact h.trans_eq hr

/-- `n` pairs of steps, including terminal tests if the algorithm finished
early. The idle steps keep the coefficient unchanged. -/
def walk (b : ℕ) : ℕ → Euclid → Run Euclid
  | 0, z => ⟨z, 1, z.r⟩
  | n+1, z =>
    let s := z.step b
    let t := s.out.step b
    let w := walk b n t.out
    ⟨w.out, s.work + t.work + w.work + 4, max s.peak (max t.peak w.peak)⟩

theorem walk_spec (n : ℕ) (hz : z.Valid q a) (hq : q ≤ 2^b) (h : z.s < 2^n) :
    (walk b n z).out.Valid q a ∧ (walk b n z).out.s = 0 ∧
    (walk b n z).Within (n * (32*(b+1)+44) + 1) (2*q) := by
  induction n generalizing z with
  | zero =>
    rw [pow_zero] at h
    exact ⟨hz, by simpa [walk] using h, ⟨by simp [walk], hz.bounded.trans (by omega)⟩⟩
  | succ n ih =>
    have hs := hz.step hq
    have ht := hs.step hq
    have hl := hz.two hq
    rw [pow_succ] at h
    obtain ⟨hv, he, hw, hp⟩ := ih ht (by omega)
    obtain ⟨hsw, hsp⟩ := hz.within hq
    obtain ⟨htw, htp⟩ := hs.within hq
    refine ⟨hv, he, ⟨?_, max_le hsp (max_le htp hp)⟩⟩
    rw [walk, Nat.succ_mul]
    dsimp only
    omega

theorem Valid.final {t : Euclid} (ht : t.Valid q a) (hs : t.s = 0) :
    t.u * (a : ℤ) ≡ 1 [ZMOD q] := by
  have e : t.r = 1 := by simpa [Nat.Coprime, hs] using ht.coprime
  simpa [e] using ht.first.symm

end Euclid

def inverse (b q a : ℕ) : Run ℕ :=
  let t := Euclid.walk b b ⟨q, a, 0, 1⟩
  let u := residue (b+1) t.out.u q
  ⟨u.out, t.work + u.work + 8, max t.peak u.peak⟩

theorem inverse_spec {b q a : ℕ} (ha : a < q) (hq : q ≤ 2^b) (hc : Nat.Coprime q a) :
    (inverse b q a).out < q ∧
    ((inverse b q a).out : ℤ) * a ≡ 1 [ZMOD q] ∧
    (inverse b q a).Within (b * (32*(b+1)+44) + 16*(b+1)+19) (2*q) := by
  let t := Euclid.walk b b ⟨q, a, 0, 1⟩
  obtain ⟨ht, hs, hw, hp⟩ :=
    Euclid.walk_spec b (Euclid.initial ha hc) hq (ha.trans_le hq)
  have hpos : 0 < q := (Nat.zero_le a).trans_lt ha
  have hf : t.out.u.natAbs < q * 2^(b+1) := fuel_ok (ht.coeff.trans hq) hpos
  have hr := residue_spec hf
  refine ⟨?_, ?_, ?_⟩
  · have hl := Int.emod_lt_of_pos t.out.u (show 0 < (q : ℤ) by omega)
    change (residue (b+1) t.out.u q).out < q
    omega
  · have he : ((residue (b+1) t.out.u q).out : ℤ) ≡ t.out.u [ZMOD q] := by
      rw [hr]
      exact Int.mod_modEq _ _
    exact (he.mul (Int.ModEq.refl _)).trans (ht.final hs)
  · obtain ⟨hu,hv⟩ := residue_within hf
    have hu' : t.out.u.natAbs ≤ q := ht.coeff
    refine ⟨?_, max_le hp (hv.trans (by omega))⟩
    change t.work + (residue (b+1) t.out.u q).work + 8 ≤ _
    change t.work ≤ _ at hw
    omega

end WalshSigns.Scan.Packing
