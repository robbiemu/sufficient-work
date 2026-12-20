module

public import WalshSigns.Scan.Packing.Selectors
public import WalshSigns.Scan.Packing.Columns

/-! # Signed recovery and the prepared query

Each unpacked row gets a single root division. The balanced answers are
materialized at the end of the downward pass.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {a b d n U V Q Λ m h w k : ℕ} {t : Prepared a}
  {C : Rows (Fin a) (Fin d)} {D : Rows (Fin b) (Fin d)}
  {s : Blocks (Fin d) (Fin n)}

theorem Ready.root (ht : Ready t m h Λ) : 0 < t.tree.root ∧ t.tree.root ≤ 2^Tree.bits m h := by
  rw [ht.stored]
  have he := Tree.build_spec ht.moduli.padded h
  exact ⟨he.pos, he.root⟩

theorem Ready.modulus (ht : Ready t m h Λ) (i : Fin a) : t.codes.q i ≤ t.tree.root := by
  rw [ht.stored, Tree.build_root]
  have hi := i.isLt.trans_le ht.covers
  have hd := Finset.dvd_prod_of_mem (extend t.codes.q) (Finset.mem_range.mpr hi)
  rw [extend_fin] at hd
  have hp := ht.root.1
  rw [ht.stored, Tree.build_root] at hp
  exact Nat.le_of_dvd hp hd

/-- The comparison doubles a residue, which is below its row modulus. The
work includes `h` branching steps to reach that leaf and the final write. -/
def finish (h q r : ℕ) : Run ℤ :=
  let z := balance q r
  ⟨z, 7*h+10, max (2*r) z.natAbs⟩

theorem finish_within {q r : ℕ} (hr : r < q) (hq : q ≤ Q) :
    (finish h q r).Within (7*h+10) (2*Q) := by
  refine ⟨le_rfl, ?_⟩
  simp only [finish, balance]
  split <;> omega

def recover (m h w : ℕ) (t : Prepared a) (Z : ℤ) : Run (Fin a → ℤ) :=
  let r := Tree.decode m w t.tree Z
  let v := batch fun i : Fin a => finish h (t.codes.q i) (r.out i.val).w
  ⟨v.out, r.work + v.work, max r.peak v.peak⟩

def recoverWork (a m h w : ℕ) : ℕ :=
  16*(w+1) + 14 + Tree.passWork m h + a*(7*h+16) + 4

def recoverPeak (w Q : ℕ) : ℕ := max (2*2^w) (2*(Q*Q))

theorem recover_spec {Z : ℤ} (ht : Ready t m h Λ) (hz : Z.natAbs ≤ 2^w) :
    (∀ i, (recover m h w t Z).out i = balance (t.codes.q i) (Z % t.codes.q i)) ∧
    (recover m h w t Z).Within (recoverWork a m h w) (recoverPeak w t.tree.root) := by
  obtain ⟨he, hw, hp⟩ := Tree.decode_spec h ht.moduli.padded hz
  rw [← ht.stored] at he hw hp
  have hv (i : Fin a) :
      ((Tree.decode m w t.tree Z).out i.val).w < t.codes.q i := by
    have hi := he i.val (i.isLt.trans_le ht.covers)
    rw [extend_fin] at hi
    have hm : (0 : ℤ) < t.codes.q i := by exact_mod_cast ht.moduli.positive i
    have := Int.emod_lt_of_pos Z hm
    omega
  obtain ⟨hw', hp'⟩ := batch_within fun i => finish_within (h := h) (hv i) (ht.modulus i)
  refine ⟨?_, ⟨(Nat.add_le_add hw hw').trans_eq ?_,
    max_le (hp.trans (max_le_max (Nat.mul_le_mul_left _ hz) le_rfl))
      (hp'.trans ((Nat.mul_le_mul_left _ (Nat.le_mul_of_pos_right _ ht.root.1)).trans
        (le_max_right ..)))⟩⟩
  · intro i
    have hi := he i.val (i.isLt.trans_le ht.covers)
    rw [extend_fin] at hi
    simp only [recover, batch_out, finish, hi]
  · rw [recoverWork, Nat.add_comm 4 (a * _), ← Nat.add_assoc]

def answerLimit (d n U V k : ℕ) : ℕ := n * (d * (2*(U*V)))^k

def rowLimit (a Q U V : ℕ) : ℕ := 2 * ((a * (Q*U)) * V)

def rowRun (m h w k : ℕ) (t : Prepared a) (x : Fin d → ℤ × ℤ)
    (D : Rows (Fin b) (Fin d)) (s : Blocks (Fin d) (Fin n)) (l : Fin b) :
    Run (Fin a → ℤ) :=
  let Z := scan x D l s k
  let z := recover m h w t Z.out
  ⟨z.out, Z.work + z.work + 4, max Z.peak z.peak⟩

theorem rowRun_spec (ht : Ready t m h (answerLimit d n U V k))
    (hC : C.Bounded U) (hD : D.Bounded V) (hs : s.Valid)
    (hw : scanPeak d n k (rowLimit a t.tree.root U V) ≤ 2^w) (l : Fin b) :
    let r := rowRun m h w k t (encode t.codes C).out D s l
    (∀ i, r.out i = s.power (C.entry D i l) k) ∧
    r.Within (scanWork d n k + recoverWork a m h w + 4) (recoverPeak w t.tree.root) := by
  obtain ⟨hx, _⟩ := encode_spec ht.small hC
  obtain ⟨hz, hscan⟩ := scan_spec hx hD hs l k
  have hw' := hz.trans ((le_max_right ..).trans
    ((le_max_right ..).trans ((le_max_right ..).trans hw)))
  obtain ⟨he, hr⟩ := recover_spec ht hw'
  refine ⟨?_, ⟨Nat.add_le_add_right (Nat.add_le_add hscan.work hr.work) _,
    max_le (hscan.peak.trans (hw.trans ((Nat.le_mul_of_pos_left _
      (by decide : 0 < 2)).trans (le_max_left ..)))) hr.peak⟩⟩
  intro i
  have hc : t.codes.Legal (Fintype.card (Fin n) *
      (Fintype.card (Fin d) * (2 * (U*V)))^k) := by
    simpa only [Fintype.card_fin, answerLimit] using ht.legal
  change (recover m h w t (scan (encode t.codes C).out D l s k).out).out i = _
  rw [he, scan_eq]
  exact hc.recover hC hD hs i l

def queries (m h w k : ℕ) (t : Prepared a) (encoder : Encoder a d)
    (D : Rows (Fin b) (Fin d)) (s : Blocks (Fin d) (Fin n)) :
    Run (Fin a → Fin b → ℤ) :=
  let x := encoder t.codes
  let rows := batch (rowRun m h w k t x.out D s)
  ⟨fun i l => rows.out l i, x.work + rows.work + 4, max x.peak rows.peak⟩

def queriesWork (a b d n m h w k e : ℕ) : ℕ :=
  e + (4+b*(scanWork d n k + recoverWork a m h w + 4 + 6)) + 4

theorem queries_spec {e : ℕ} {encoder : Encoder a d} (ht : Ready t m h (answerLimit d n U V k))
    (hC : C.Bounded U) (hD : D.Bounded V) (hs : s.Valid)
    (hw : scanPeak d n k (rowLimit a t.tree.root U V) ≤ 2^w)
    (hx : a*(t.tree.root*U) ≤ 2^w) (encoder_spec : Encodes C U e encoder) :
    let r := queries m h w k t encoder D s
    (∀ i l, r.out i l = s.power (C.entry D i l) k) ∧
    r.Within (queriesWork a b d n m h w k e) (recoverPeak w t.tree.root) := by
  have hr := rowRun_spec ht hC hD hs hw
  obtain ⟨eqn, enc⟩ := encoder_spec _ _ ht.small
  rw [← eqn] at hr
  have hb := batch_within fun l => (hr l).2
  refine ⟨?_, ⟨Nat.add_le_add_right (Nat.add_le_add enc.work hb.work) _,
    max_le (enc.peak.trans (hx.trans ((Nat.le_mul_of_pos_left _
      (by decide : 0 < 2)).trans (le_max_left ..)))) hb.peak⟩⟩
  intro i l
  simpa only [queries, batch_out] using (hr l).1 i

end WalshSigns.Scan.Packing
