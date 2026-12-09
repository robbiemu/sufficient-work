module

public import KVReads.SharedMarks.ChargedMarkProjection

/-! Sparse paid storage. Only a cache miss invokes the supplied source. A
sparse copy holds the actual BF16 coordinates, and a dense fallback can copy
the full arrays by direct finite indexing. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedScores ChargedBF16Call ChargedReader ChargedSeedCall
open KVReads.Moments.Parity (FiniteBF16)

abbrev Bank (α X : Type*) := List (α × X)

def lookup {α X : Type*} [DecidableEq α] : Bank α X → α → Option X
  | [], _ => none
  | (a,x)::xs, b => if b=a then some x else lookup xs b

def Sound {α X : Type*} [DecidableEq α] (source : α → X) (xs : Bank α X) : Prop :=
  ∀ a x, lookup xs a = some x → x = source a

@[simp] theorem sound_nil {α X : Type*} [DecidableEq α] (source : α → X) :
    Sound source [] := by simp [Sound,lookup]

theorem sound_insert {α X : Type*} [DecidableEq α] (source : α → X) (xs : Bank α X)
    (a : α) (hs : Sound source xs) : Sound source ((a,source a)::xs) := by
  intro b x hb
  by_cases he : b=a
  · subst b
    simpa [lookup] using hb.symm
  · exact hs b x (by simpa [lookup,he] using hb)

/-- The miss list is in execution order. The source only occurs in the
missing-address branch. -/
def fill {α X : Type*} [DecidableEq α] (source : α → X) :
    List α → Bank α X → Bank α X × List α
  | [], xs => (xs,[])
  | a::as, xs =>
    match lookup xs a with
    | some _ => fill source as xs
    | none =>
      let rest := fill source as ((a,source a)::xs)
      (rest.1,a::rest.2)

theorem fill_spec {α X : Type*} [DecidableEq α] (source : α → X) (qs : List α) (xs : Bank α X)
    (hs : Sound source xs) :
    (∀ a, lookup (fill source qs xs).1 a = if a ∈ qs then some (source a) else lookup xs a) ∧
    (∀ a, a ∈ (fill source qs xs).2 ↔ a ∈ qs ∧ lookup xs a = none) ∧
    (fill source qs xs).2.Nodup ∧
    (fill source qs xs).1.length = xs.length + (fill source qs xs).2.length := by
  induction qs generalizing xs with
  | nil => simp [fill]
  | cons q qs ih =>
    cases hq : lookup xs q with
    | some x =>
      obtain ⟨hv,hm,hn,hl⟩ := ih xs hs
      simp only [fill,hq]
      refine ⟨?_,?_,hn,hl⟩
      · intro a
        rw [hv]
        by_cases he : a=q
        · subst a
          simp [hq,hs q x hq]
        · simp [he]
      · intro a
        rw [hm]
        by_cases he : a=q
        · subst a
          simp [hq]
        · simp [he]
    | none =>
      obtain ⟨hv,hm,hn,hl⟩ := ih ((q,source q)::xs) (sound_insert source xs q hs)
      simp only [fill,hq]
      refine ⟨?_,?_,List.nodup_cons.mpr ⟨?_,hn⟩,?_⟩
      · intro a
        rw [hv]
        by_cases he : a=q
        · subst a
          simp [lookup]
        · simp [he,lookup]
      · intro a
        simp only [List.mem_cons,hm]
        by_cases he : a=q
        · subst a
          simp [hq]
        · simp [lookup,he]
      · intro hg
        have ha := (hm q).mp hg
        simp [lookup] at ha
      · simp only [List.length_cons] at hl ⊢
        omega

theorem sound_fill {α X : Type*} [DecidableEq α] (source : α → X) (qs : List α) (xs : Bank α X)
    (hs : Sound source xs) : Sound source (fill source qs xs).1 := by
  intro a x hx
  rw [(fill_spec source qs xs hs).1 a] at hx
  split at hx
  · exact Option.some.inj hx.symm
  · exact hs a x hx

theorem no_repeat {α X : Type*} [DecidableEq α] (source : α → X) (qs next : List α) (xs : Bank α X)
    (hs : Sound source xs) {a : α} (hm : a ∈ (fill source qs xs).2) :
    a ∉ (fill source next (fill source qs xs).1).2 := by
  rintro h
  obtain ⟨hqs,_⟩ := ((fill_spec source qs xs hs).2.1 a).mp hm
  obtain ⟨_,hl⟩ := ((fill_spec source next _ (sound_fill source qs xs hs)).2.1 a).mp h
  simp [(fill_spec source qs xs hs).1 a,hqs] at hl

/-- Realized BF16 lanes. The table's underlying array is built strictly before
the caller receives a read-only accessor. -/
abbrev Payload (width : ℕ) := Vector FiniteBF16 width

def copyRow {width : ℕ} (source : Fin width → FiniteBF16) : Payload width := Vector.ofFn source

@[simp] theorem copyRow_get {width : ℕ} (source : Fin width → FiniteBF16) (i : Fin width) :
    (copyRow source)[i] = source i := by simp [copyRow]

def zeroWord : FiniteBF16 := ⟨false,0,0⟩

def held {α : Type*} [DecidableEq α] {width : ℕ} (xs : Bank α (Payload width)) (a : α) :
    Fin width → FiniteBF16 :=
  match lookup xs a with
  | some words => fun i => words[i]
  | none => fun _ => zeroWord

theorem held_after_fill {α : Type*} [DecidableEq α] {width : ℕ} (source : α → Fin width → FiniteBF16)
    (qs : List α) (xs : Bank α (Payload width)) (hs : Sound (fun a => copyRow (source a)) xs)
    (a : α) (ha : a ∈ qs) :
    held (fill (fun a => copyRow (source a)) qs xs).1 a = source a := by
  funext i
  rw [held,(fill_spec _ qs xs hs).1 a,ite_eq_left ha]
  exact copyRow_get _ _

structure Store (n d V : ℕ) where
  keys : Bank (Fin n) (Payload d)
  values : Bank (Fin n) (Payload V)
  refKey : Payload d
  refValue : Payload V

def boot {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) : Store n d V :=
  ⟨[],[],copyRow input.refKey,copyRow (input.value none)⟩

def buyKeys {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) (qs : List (Fin n))
    (b : Store n d V) : Store n d V × List (Fin n) :=
  let out := fill (fun i => copyRow (input.poolKey i)) qs b.keys
  ({b with keys := out.1},out.2)

def buyValues {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) (qs : List (Fin n))
    (b : Store n d V) : Store n d V × List (Fin n) :=
  let out := fill (fun i => copyRow (input.value (some i))) qs b.values
  ({b with values := out.1},out.2)

def valueView {n d V : ℕ} (b : Store n d V) : Option (Fin n) → Fin V → FiniteBF16
  | none => fun i => b.refValue[i]
  | some i => held b.values i

def inputView {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) (b : Store n d V) :
    Data H (Fin V) n d :=
  {input with refKey := fun i => b.refKey[i], poolKey := held b.keys, value := valueView b}

def Store.Valid {H : Type*} {n d V : ℕ} (b : Store n d V) (input : Data H (Fin V) n d) : Prop :=
  Sound (fun i => copyRow (input.poolKey i)) b.keys ∧
    Sound (fun i => copyRow (input.value (some i))) b.values ∧
    b.refKey = copyRow input.refKey ∧ b.refValue = copyRow (input.value none)

theorem boot_valid {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) : (boot input).Valid input := by
  simp [boot,Store.Valid]

theorem buyKeys_valid {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) (qs : List (Fin n))
    (b : Store n d V) (hb : b.Valid input) : (buyKeys input qs b).1.Valid input :=
  ⟨sound_fill _ _ _ hb.1,hb.2⟩

theorem buyValues_valid {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) (qs : List (Fin n))
    (b : Store n d V) (hb : b.Valid input) : (buyValues input qs b).1.Valid input :=
  ⟨hb.1,sound_fill _ _ _ hb.2.1,hb.2.2⟩

theorem serveRowMetered_view {H : Type*} [Fintype H] {n d V k : ℕ}
    (input : Data H (Fin V) n d) (p : Parameters H) (bits : Fin (k+1) → Fin n → ℕ → Bool)
    (R : ℕ) (st : OnlineState H n k) (j : Fin (k+1)) (heads : List H) (i : Fin n)
    (qs : List (Fin n)) (b : Store n d V) (hb : b.Valid input) (hi : i ∈ qs) :
    serveRowMetered (inputView input (buyKeys input qs b).1) p bits R st j heads i =
      serveRowMetered input p bits R st j heads i := by
  have hk := held_after_fill input.poolKey qs b.keys hb.1 i hi
  have hr : (fun x : Fin d => b.refKey[x]) = input.refKey := by
    funext x
    rw [hb.2.2.1]
    simp [copyRow]
  simp only [serveRowMetered,askPaidRowMetered,inputView,buyKeys,hk,hr]

theorem valueView_paid {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d)
    (qs : List (Fin n)) (b : Store n d V) (hb : b.Valid input) (i : Option (Fin n))
    (hi : ∀ a ∈ i, a ∈ qs) : valueView (buyValues input qs b).1 i = input.value i := by
  cases i with
  | none =>
    funext e
    simp [valueView,buyValues,hb.2.2.2,copyRow]
  | some a =>
    exact held_after_fill (fun v => input.value (some v)) qs b.values hb.2.1 a (hi a rfl)

/-- A dense pass materializes once by direct row indexing. It need never build
a length-n association list or sort the entire original address space. -/
def denseView {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) (b : Store n d V) :
    Data H (Fin V) n d :=
  let keys : Vector (Payload d) n := Vector.ofFn fun i => copyRow (input.poolKey i)
  let vals : Vector (Payload V) n := Vector.ofFn fun i => copyRow (input.value (some i))
  {input with
   refKey := fun e => b.refKey[e]
   poolKey := fun i e => keys[i][e]
   value := fun i => match i with | none => fun e => b.refValue[e] | some a => fun e => vals[a][e]}

theorem denseView_eq {H : Type*} {n d V : ℕ} (input : Data H (Fin V) n d) (b : Store n d V)
    (hb : b.Valid input) : denseView input b = input := by
  cases input
  simp [denseView,Store.Valid,copyRow] at hb ⊢
  obtain ⟨_,_,hr,hv⟩ := hb
  simp [hr,hv]
  funext i
  cases i <;> rfl

end KVReads.SharedMarks.ChargedPayloadCache

