module

public import WalshCover.Binary
public import WalshCover.Pairs

/-!
# The first 1,609 left labels suffice

Restrict the two axes of the binary test matrices together. No edges of
the observation graph are deleted, even when the right labels are longer.
-/

public section

namespace WalshCover

/-- For a prefix of size `k`, just the left labels have to fit in `a` bits. -/
theorem Hits.prefix_bound {n k a : ℕ} {N : Fin n → Finset (Fin n)}
    (hit : Hits (minor n) N) (hdeg : ∀ x, (N x).card ≤ 2)
    (hk : k ≤ n) (hbits : k ≤ 2 ^ a) :
    k ≤ 2 * (1 + a) * (1 + a + Nat.choose a 2) := by
  let label (y : Fin n) (i : Fin a) := bit y.val i.val
  let embed := Fin.castLE hk
  have short (x : Fin k) : (embed x).val < 2 ^ a := x.isLt.trans_le hbits
  rw [← Fintype.card_fin k]
  apply twoSignBound (label ∘ embed) label (N ∘ embed)
    (fun x => hit.nonempty (embed x)) (fun x => hdeg (embed x))
  intro x z hxz
  exact hit.both_signs (embed x) (embed z) (short x) (short z)
    ((Fin.castLE_injective hk).ne hxz)

/-- The exact cost of the two rank terms at eleven bits. -/
theorem eleven_bits : 2 * (1 + 11) * (1 + 11 + Nat.choose 11 2) = 1608 := by decide

/-- Every graph of this degree misses some nonzero input and its image. -/
theorem no_hits {n : ℕ} (hn : 1609 ≤ n) {N : Fin n → Finset (Fin n)}
    (hdeg : ∀ x, (N x).card ≤ 2) : ¬ Hits (minor n) N := by
  intro hit
  have h := hit.prefix_bound hdeg hn (by decide : 1609 ≤ 2 ^ 11)
  rw [eleven_bits] at h
  exact (by decide : ¬ 1609 ≤ 1608) h

end WalshCover
