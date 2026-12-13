module

public import KVReads.Li.Cost.Output

/-! # From the recorded operations to one scalar bound

All the dependence on the random addresses, including repeated local
window tests, is absorbed by the block receipts. The independent work
of the index and the explicitly addressed window remains visible. -/

@[expose] public section

namespace KVReads.Li.Cost

open Finset
open Halfspace.Wire (fixedCost)

variable {B m H b : ℕ} [NeZero B] [NeZero m]
  {db : Cache b B m} {Q : Queries H} {f : Policy H} {p : Plan B m H}
  {z : Seeds B m} {r : Reports B m H}

private theorem visits_le (hr : Matched (scores (source db) Q) p.summary p.grid z r)
    (R : Window B m) (V : Values B m) (w : ℕ) :
    let a := issue (scores (source db) Q) p.summary p.grid R V w r
    let u := B + (addresses R).card + 1 + samplingFee r
    evaluationCount R a ≤ 257 * H * u := by
  let u := B + (addresses R).card + 1 + samplingFee r
  have hh (h : Fin H) : (addresses R).card + (hits R r h).card ≤ u := by
    have := (hr.hit_count R h).trans hr.proposal_fee
    unfold u
    omega
  have he := sum_le_sum (s := univ) fun h _ => hh h
  simp only [sum_const, card_univ, Fintype.card_fin, smul_eq_mul] at he
  dsimp only [evaluationCount, outputVisits]
  rw [issued_lists]
  calc
    _ ≤ u*H + 256*(H*u) :=
      Nat.add_le_add (Nat.mul_le_mul_right _ (by unfold u; omega)) (Nat.mul_le_mul_left _ he)
    _ = _ := by unfold u; ring

private theorem summary {a e u p A w t : ℕ}
    (ht : 0 < t) (hx : w ≤ t)
    (ha : a ≤ 64*(H+1)*u) (he : e ≤ 257*H*u) (hp : p ≤ 209920*H*u*t)
    (hA : A ≤ u) :
    a*w + e*t + p + A ≤ 1048576*(H+1)^2*t*u := by
  have hd : A ≤ u*t := hA.trans (Nat.le_mul_of_pos_right _ ht)
  apply le_trans (Nat.add_le_add (Nat.add_le_add
    (Nat.add_le_add (Nat.mul_le_mul ha hx) (Nat.mul_le_mul_right t he)) hp) hd)
  ring_nf
  omega

theorem charged (hp : Ready db Q f p) (hr : Matched (scores (source db) Q) p.summary p.grid z r)
    (R : Window B m) (V : Values B m) :
    let w := tariffBits B m H b f.bits
    let u := B + (addresses R).card + 1 + samplingFee r
    let result := finish (scores (source db) Q) R V w p r
    outsideWork w R result ≤ overhead H w * u := by
  let w := tariffBits B m H b f.bits
  have hw := minimum_tariff B m H b f.bits
  have hx : fixedCost w ≤ w^degree :=
    (Nat.le_mul_of_pos_left _ (by decide : 0 < 8)).trans (packets_le hw)
  apply summary (Nat.pow_pos (by unfold w; omega)) hx _
    (visits_le hr R V w) (reductions_le hp hr R V) (Nat.le_add_left ..)
  have h := hr.charged
  unfold administration
  dsimp only [finish]
  exact Nat.mul_le_mul_left _ (by omega)

end KVReads.Li.Cost
