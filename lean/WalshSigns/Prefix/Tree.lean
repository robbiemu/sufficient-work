module

public import WalshSigns.Definitions

/-! A complete binary tree stores every prefix-cell mean once. Its index counts the
bits still available below its root. -/

@[expose] public section

namespace WalshSigns.Prefix

inductive MeanTree (K : Type*) : ℕ → Type _
  | leaf (value : K) : MeanTree K 0
  | branch {k : ℕ} (mean : K) (left right : MeanTree K k) : MeanTree K (k + 1)

namespace MeanTree

variable {K : Type*}

/-- Read the cached root in constant time. -/
def root : {k : ℕ} → MeanTree K k → K
  | _, .leaf x => x
  | _, .branch μ _ _ => μ

def child {k : ℕ} (tree : MeanTree K (k + 1)) (b : ZMod 2) : MeanTree K k :=
  match tree with
  | .branch _ left right => if b = 0 then left else right

/-- Read the leaf whose path consists of the bits of `t`, in order. -/
def value : {k : ℕ} → MeanTree K k → Bits k → K
  | _, .leaf x, _ => x
  | _, .branch _ left right, t =>
    if t 0 = 0 then value left (Fin.tail t) else value right (Fin.tail t)

theorem value_cons {k : ℕ} (tree : MeanTree K (k + 1)) (b : ZMod 2) (t : Bits k) :
    tree.value (bitsCons b t) = (tree.child b).value t := by
  cases tree
  by_cases hb : b = 0 <;> simp [value, child, bitsCons, hb]

section Field

variable [Field K]

/-- Build once from the leaves upwards. Each internal node uses only the two stored
child roots. The same constructor is used on reals and in exact rational replay. -/
def tabulate : (k : ℕ) → (Bits k → K) → MeanTree K k
  | 0, f => .leaf (f 0)
  | k + 1, f =>
    let left := tabulate k (fun t => f (bitsCons 0 t))
    let right := tabulate k (fun t => f (bitsCons 1 t))
    .branch ((left.root + right.root) / 2) left right

/-- Each internal cache contains the mean of its two child caches. -/
def Valid : {k : ℕ} → MeanTree K k → Prop
  | _, .leaf _ => True
  | _, .branch μ left right =>
    μ = (left.root + right.root) / 2 ∧ Valid left ∧ Valid right

theorem valid_tabulate (k : ℕ) (f : Bits k → K) : (tabulate k f).Valid := by
  induction k with
  | zero => trivial
  | succ k ih => exact ⟨rfl, ih _, ih _⟩

theorem Valid.child {k : ℕ} {tree : MeanTree K (k + 1)} (ht : tree.Valid)
    (b : ZMod 2) : (tree.child b).Valid := by
  cases tree with
  | branch μ left right =>
    by_cases hb : b = 0
    · simpa [MeanTree.child, hb] using ht.2.1
    · simpa [MeanTree.child, hb] using ht.2.2

theorem child_tabulate (k : ℕ) (f : Bits (k + 1) → K) (b : ZMod 2) :
    (tabulate (k + 1) f).child b = tabulate k (fun t => f (bitsCons b t)) := by
  rcases bit_eq_zero_or_one b with rfl | rfl <;> simp [tabulate, child]

theorem value_tabulate (k : ℕ) (f : Bits k → K) (t : Bits k) :
    (tabulate k f).value t = f t := by
  induction k with
  | zero => exact congrArg f (Subsingleton.elim 0 t)
  | succ k ih =>
    calc
      _ = (tabulate _ f).value (bitsCons (t 0) (Fin.tail t)) :=
        congrArg (tabulate _ f).value (bitsCons_head_tail t).symm
      _ = f (bitsCons (t 0) (Fin.tail t)) := by rw [value_cons, child_tabulate, ih]
      _ = f t := congrArg f (bitsCons_head_tail t)

end Field

theorem root_tabulate (k : ℕ) (f : Bits k → ℝ) : (tabulate k f).root = avg f := by
  induction k with
  | zero => exact (avgBitsZero f).symm
  | succ k ih =>
    rw [avgBitsSucc]
    change ((tabulate k _).root + (tabulate k _).root) / 2 = _
    rw [ih, ih]

/-- Count allocated nodes, including the leaves. -/
def nodes : {k : ℕ} → MeanTree K k → ℕ
  | _, .leaf _ => 1
  | _, .branch _ left right => 1 + left.nodes + right.nodes

theorem nodes_add_one {k : ℕ} (tree : MeanTree K k) : tree.nodes + 1 = 2 * 2 ^ k := by
  induction tree with
  | leaf => rfl
  | branch μ left right ihl ihr =>
    simp only [nodes, pow_succ]
    omega

/-- Count the internal nodes for which `tabulate` computes a new mean. -/
def internalNodes : {k : ℕ} → MeanTree K k → ℕ
  | _, .leaf _ => 0
  | _, .branch _ left right => 1 + left.internalNodes + right.internalNodes

theorem internalNodes_add_one {k : ℕ} (tree : MeanTree K k) :
    tree.internalNodes + 1 = 2 ^ k := by
  induction tree with
  | leaf => rfl
  | branch μ left right ihl ihr =>
    simp only [internalNodes, pow_succ]
    omega

theorem leaf_count {k : ℕ} (tree : MeanTree K k) :
    tree.nodes - tree.internalNodes = 2 ^ k := by
  have hall := tree.nodes_add_one
  have hint := tree.internalNodes_add_one
  omega

end MeanTree
end WalshSigns.Prefix
