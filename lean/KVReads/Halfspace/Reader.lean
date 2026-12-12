module

public import KVReads.Halfspace.Reader.Inputs
public import KVReads.Halfspace.Tree.ForestCost

/-!
# The executable attention reader

Both public entry points consume the actual chronological forest. The
growing-precision version buys the writer's bit-length field. Native BF16
uses its fixed 529-bit bound and therefore exactly 530 maximum probes.
-/

@[expose] public section

namespace KVReads.Halfspace

open Moments.Parity (FiniteBF16)

variable {n d : ℕ} {K V : Fin n → Fin d → ℤ}

def forestHead (f : Forest K V 0 n) (Q : Fin d → ℤ) (b : ℕ) : Receipt d :=
  issue (fun t => f.read Q t) n b

theorem forest_issued (f : Forest K V 0 n) (Q : Fin d → ℤ) (hn : 0 < n)
    {b : ℕ} (hr : InRange (fun i => dot Q (K i)) b)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    Issued (fun i => dot Q (K i)) V b (Forest.forestConstant * (n:ℝ)^alpha)
      (forestHead f Q b) := by
  apply paid_reduction _ _ hn hr hv
  · exact ⟨f.read_count Q, f.read_sum Q⟩
  · intro t
    exact ⟨by simpa only [Tally.one, Nat.cast_one, one_mul] using f.visits Q t,
      f.inspections Q t⟩

/-- The width is stored once. Querying a directory never computes a max
over keys. The incremental writer updates one scalar per new row. -/
structure Directory (K V : Fin n → Fin d → ℤ) where
  forest : Forest K V 0 n
  bits : ℕ
  published : bits = keyWidth K

def query (db : Directory K V) (Q : Fin d → ℤ) : Receipt d :=
  forestHead db.forest Q (7 + db.bits + width Q)

variable {keys vals : Fin n → Fin 128 → FiniteBF16}

/-- The native call has no access to the original arrays through the erased
indices of the forest type. Only the query words are decoded on entry. -/
def nativeHead (f : Forest (rows keys) (rows vals) 0 n) (q : Fin 128 → FiniteBF16) :
    Receipt 128 := forestHead f (toUnits q) 529

end KVReads.Halfspace
