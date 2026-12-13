module

public import KVReads.Halfspace.Reader
public import KVReads.Halfspace.Tree.Compiler

/-!
# Maintaining the reader's width field

An append updates the running maximum of the key lengths and runs the
actual binary carry. The value supplied to the maximum search is a single
stored number. The equality with the maximum over the full source array
is a proof, erased before a query.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d m B : ℕ} {K V : Fin n → Fin d → ℤ}

/-- One in-progress writer. The source has room for `n` rows and exactly
the first `m` are visible. -/
structure History (K V : Fin n → Fin d → ℤ) (m : ℕ) where
  blocks : Forest.Built K V 0 m
  bits : ℕ
  headerWork : ℕ
  covers : ∀ i : Fin n, i.val < m → width (K i) ≤ bits
  least : ∀ w, (∀ i : Fin n, i.val < m → width (K i) ≤ w) → bits ≤ w

namespace History

def empty (K V : Fin n → Fin d → ℤ) : History K V 0 :=
  ⟨⟨.empty, .zero⟩, 0, 0, fun _ h => (Nat.not_lt_zero _ h).elim, fun _ _ => Nat.zero_le _⟩

/-- One extra fixed packet pays for reading the new key, comparing the
lengths and writing the new width, even if no tree rebuild needs it. -/
def append (make : Forest.Builder K V) (x : History K V m) (room : m+1 ≤ n) :
    History K V (m+1) :=
  let i : Fin n := ⟨m, room⟩
  let bits := max x.bits (width (K i))
  ⟨Forest.append make x.blocks room, bits,
    x.headerWork + Wire.fixedCost (max (m+1).size bits),
    by
      intro j hj
      rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hj) with h | h
      · exact le_max_of_le_left (x.covers j h)
      · rw [show j = i from Fin.ext h]
        exact le_max_right ..,
    fun w hw => max_le (x.least w (fun j hj => hw j (Nat.lt_succ_of_lt hj)))
      (hw i (Nat.lt_succ_self _))⟩

def grow (make : Forest.Builder K V) : (m : ℕ) → m ≤ n → History K V m
  | 0, _ => empty K V
  | m+1, room => append make (grow make m (by omega)) room

theorem blocks_eq (make : Forest.Builder K V) (m : ℕ) (room : m ≤ n) :
    (grow make m room).blocks = Forest.grow make m room := by
  induction m with
  | zero => rfl
  | succ m ih => simp only [grow, append, Forest.grow, ih]

theorem bits_le (x : History K V m) : x.bits ≤ keyWidth K :=
  x.least _ (fun i _ => width_le_keyWidth K i)

theorem bits_eq (x : History K V n) : x.bits = keyWidth K :=
  le_antisymm x.bits_le (Finset.sup_le fun i _ => x.covers i i.isLt)

def publish (x : History K V n) : Directory K V := ⟨x.blocks.state, x.bits, x.bits_eq⟩

theorem header_bound (make : Forest.Builder K V) (m : ℕ) (room : m ≤ n)
    (hn : n.size ≤ B) (hk : keyWidth K ≤ B) :
    (grow make m room).headerWork ≤ m * (Wire.fixedConstant * (B+1)^3) := by
  induction m with
  | zero => exact Nat.zero_le _
  | succ m ih =>
    have hb := (grow make (m+1) room).bits_le.trans hk
    have hw := Wire.fixedCost_le (max_le ((Nat.size_le_size room).trans hn) hb)
    rw [grow, Nat.succ_mul]
    exact Nat.add_le_add (ih (by omega)) hw

end History

/-- The public writer takes the source and the fresh tape family. No
planes, successful samples or query-time witnesses are inputs. -/
def construct (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tree.Tapes n) :
    History K V n :=
  History.grow (Tree.builder K V hd Tree.rates (geometryFees d) s) n le_rfl

theorem construct_blocks (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tree.Tapes n) :
    (construct K V hd s).blocks = Tree.build K V hd s :=
  History.blocks_eq _ _ _

theorem construct_published (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tree.Tapes n) :
    (construct K V hd s).publish.forest.Published := by
  rw [History.publish, construct_blocks]
  exact Tree.build_published K V hd s

end KVReads.Halfspace
