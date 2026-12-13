module

public import KVReads.Li.Index.Writer

/-!
# Buying an original maximizer in each rational block

Section “Buying an original maximizer” of *Certified candidate generation
for Li's sparse attention sample*. The writer's input is independent of
the future queries. Every writer tape produces a valid publication.

The integer comparison preserves strict order by `rounded_strict` and
`tagged_strict`. The witness for `certified` is `read`, using the low
digit of the paid integer peak to fetch exactly one original row per
head. The certificate records this address, its integer and rational
dots, the upper bound on every original row, and the work and transfers
of that same call.
-/

@[expose] public section

namespace KVReads.Li.Index

variable {m H b : ℕ}

theorem certified (K : Fin m → Fin 128 → ℚ) (Q : Fin H → Fin 128 → ℚ)
    (s : Halfspace.Tree.Tapes m) (hm : 0 < m)
    (hk : ∀ i, Fits b (K i)) (hq : ∀ h, Fits b (Q h)) :
    Certified (block b K s) Q (read (block b K s) Q hm) :=
  checked_read (block b K s) Q hm hk hq

/-- An append-only publication and the subsequent answer for any batch.
Only the build charge is averaged over tapes. -/
theorem paid_maximum (K : Fin m → Fin 128 → ℚ) (hm : 0 < m) (hk : ∀ i, Fits b (K i)) :
    Maintained b K ∧
      ∀ (s : Halfspace.Tree.Tapes m) (H : ℕ) (Q : Fin H → Fin 128 → ℚ),
        (∀ h, Fits b (Q h)) →
        let db := block b K s
        Certified db Q (read db Q hm) :=
  ⟨maintained K hm hk, fun s _ Q hq => certified K Q s hm hk hq⟩

end KVReads.Li.Index
