module

public import WalshSigns.Definitions

/-! Materialized, lexicographically ordered tables on a binary cube. -/

@[expose] public section

namespace WalshSigns

/-- A table with one stored value per index, ordered by its leading bit. -/
inductive CubeTable (α : Type*) : ℕ → Type _
  | leaf (value : α) : CubeTable α 0
  | branch {k : ℕ} (left right : CubeTable α k) : CubeTable α (k + 1)

namespace CubeTable

def ofFn {α : Type*} : (k : ℕ) → (Bits k → α) → CubeTable α k
  | 0, f => .leaf (f 0)
  | k + 1, f => .branch (ofFn k (fun t => f (bitsCons 0 t)))
      (ofFn k (fun t => f (bitsCons 1 t)))

def get {α : Type*} : {k : ℕ} → CubeTable α k → Bits k → α
  | _, .leaf x, _ => x
  | _, .branch l r, t => if t 0 = 0 then get l (Fin.tail t) else get r (Fin.tail t)

@[simp] theorem get_leaf {α : Type*} (x : α) (t : Bits 0) : get (.leaf x) t = x := rfl

@[simp] theorem get_branch_zero {α : Type*} {k : ℕ} (l r : CubeTable α k) (t : Bits k) :
    get (.branch l r) (bitsCons 0 t) = get l t := by simp [get]

@[simp] theorem get_branch_one {α : Type*} {k : ℕ} (l r : CubeTable α k) (t : Bits k) :
    get (.branch l r) (bitsCons 1 t) = get r t := by simp [get]

@[simp] theorem get_ofFn {α : Type*} {k : ℕ} (f : Bits k → α) (t : Bits k) :
    get (ofFn k f) t = f t := by
  induction k with
  | zero => rw [bitsZero_unique t]; rfl
  | succ k ih =>
    rw [← bitsCons_head_tail t]
    rcases bit_eq_zero_or_one (t 0) with h | h <;> simp [h, ofFn, ih]

def map {α β : Type*} (f : α → β) : {k : ℕ} → CubeTable α k → CubeTable β k
  | _, .leaf x => .leaf (f x)
  | _, .branch l r => .branch (map f l) (map f r)

@[simp] theorem get_map {α β : Type*} {k : ℕ} (f : α → β) (data : CubeTable α k) (t : Bits k) :
    get (map f data) t = f (get data t) := by
  induction data with
  | leaf x => rfl
  | branch l r il ir =>
    rw [← bitsCons_head_tail t]
    rcases bit_eq_zero_or_one (t 0) with h | h <;> simp [map, h, il, ir]

def zipWith {α β γ : Type*} (f : α → β → γ) : {k : ℕ} →
    CubeTable α k → CubeTable β k → CubeTable γ k
  | 0, .leaf x, .leaf y => .leaf (f x y)
  | _ + 1, .branch l r, .branch l' r' => .branch (zipWith f l l') (zipWith f r r')

@[simp] theorem get_zipWith {α β γ : Type*} {k : ℕ} (f : α → β → γ)
    (a : CubeTable α k) (b : CubeTable β k) (t : Bits k) :
    get (zipWith f a b) t = f (get a t) (get b t) := by
  induction a with
  | leaf x => cases b; rfl
  | branch l r il ir =>
    cases b with
    | branch l' r' =>
      rw [← bitsCons_head_tail t]
      rcases bit_eq_zero_or_one (t 0) with h | h <;> simp [zipWith, h, il, ir]

def fold {α β : Type*} (atLeaf : α → β) (join : β → β → β) : {k : ℕ} → CubeTable α k → β
  | _, .leaf x => atLeaf x
  | _, .branch l r => join (fold atLeaf join l) (fold atLeaf join r)

theorem fold_sum {α M : Type*} [AddCommMonoid M] (f : α → M) {k : ℕ} (a : CubeTable α k) :
    fold f (· + ·) a = ∑ t, f (get a t) := by
  induction a with
  | leaf x => simp [fold]
  | branch l r il ir => simp [fold, bitsSumSucc, il, ir]

noncomputable section

theorem fold_avg {α : Type*} (f : α → ℝ) {k : ℕ} (a : CubeTable α k) :
    fold f (fun x y => (x + y) / 2) a = avg (fun t => f (get a t)) := by
  induction a with
  | leaf x => simp [fold, avgBitsZero]
  | branch l r il ir => simp only [fold, avgBitsSucc, get_branch_zero, get_branch_one, il, ir]

end

/-- The binary translation acts by swapping subtrees, with no arithmetic on entries. -/
def translate {α : Type*} : {k : ℕ} → CubeTable α k → Bits k → CubeTable α k
  | _, .leaf x, _ => .leaf x
  | _, .branch l r, b =>
    let left := translate l (Fin.tail b)
    let right := translate r (Fin.tail b)
    if b 0 = 0 then .branch left right else .branch right left

theorem get_translate {α : Type*} {k : ℕ} (a : CubeTable α k) (b t : Bits k) :
    get (translate a b) t = get a (t + b) := by
  induction a with
  | leaf x => rfl
  | branch l r il ir =>
    rw [← bitsCons_head_tail t, ← bitsCons_head_tail b, bitsCons_add]
    rcases bit_eq_zero_or_one (t 0) with ht | ht <;>
      rcases bit_eq_zero_or_one (b 0) with hb | hb <;>
      simp [translate, ht, hb, il, ir, bit_add_self]

/-- Construct the dot-product bits of a character by extending the previous table. -/
def parityTable : (k : ℕ) → Bits k → CubeTable (ZMod 2) k
  | 0, _ => .leaf 0
  | k + 1, b =>
    let tail := parityTable k (Fin.tail b)
    .branch tail (tail.map (fun bit => bit + b 0))

theorem get_parityTable {k : ℕ} (b t : Bits k) : get (parityTable k b) t = dot b t := by
  induction k with
  | zero => simp [parityTable, dot]
  | succ k ih =>
    rw [← bitsCons_head_tail t, ← bitsCons_head_tail b, dot_cons]
    rcases bit_eq_zero_or_one (t 0) with ht | ht <;>
      simp [parityTable, ht, ih, add_comm]

end CubeTable

end WalshSigns
