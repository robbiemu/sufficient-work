module

public import WalshSigns.Scan.Circuit.Run

/-!
# The substitution invariant

Pair the forward values of the occupied cells with their reverse weights.
Eliminating the last cell leaves this pairing unchanged. The large sums
and unit vectors used to identify the linear map occur only in the proof.
-/

@[expose] public section

namespace WalshSigns.Scan.Circuit

variable {K : Type} {d n N : ℕ}

theorem read_ofFn (x : Fin n → K) : read le_rfl (Vector.ofFn x) = x := by
  funext i
  simp [read]

variable [CommSemiring K]

def pairing (h : n ≤ N) (v w : Vector K N) : K :=
  ∑ i, read h v i * read h w i

theorem read_addAt (h : n ≤ N) (w : Vector K N) (j : Fin n) (a : K) (i : Fin n) :
    read h (addAt h w j a) i = read h w i + if j = i then a else 0 := by
  simp only [addAt, read, Vector.getElem_set, Fin.ext_iff]
  split <;> simp_all

theorem pairing_addAt (h : n ≤ N) (v w : Vector K N) (j : Fin n) (a : K) :
    pairing h v (addAt h w j a) = pairing h v w + read h v j * a := by
  simp [pairing, read_addAt, mul_add, Finset.sum_add_distrib]

theorem pairing_gate (h : n+1 ≤ N) (v w : Vector K N) (a : K) :
    pairing h (v.set n a h) w = pairing (Nat.le_of_lt h) v w + a * w[n] := by
  have hne (i : Fin n) : n ≠ i.val := Nat.ne_of_gt i.isLt
  simp [pairing, Fin.sum_univ_castSucc, read, Vector.getElem_set, hne]

/-- Each edge substitutes its own contribution. No distinctness is needed. -/
theorem pairing_scatter (h : n ≤ N) (v w : Vector K N) (t : K) (es : List (Edge K n)) :
    pairing h v (scatter h w t es).out = pairing h v w + (gather h v es).out * t := by
  induction es with
  | nil => simp [scatter, gather]
  | cons e es ih =>
    simp only [scatter, gather, pairing_addAt, ih, add_mul, add_assoc, mul_assoc]
    rw [mul_left_comm e.coeff]

/-- After all substitutions the only active signals are the inputs. -/
theorem Gates.substitute (g : Gates K d n) (x : Fin d → K) (h : n ≤ N) (w : Vector K N) :
    pairing h (g.eval x h).out w =
      ∑ j, x j * read (g.input_le.trans h) (g.back h w).out j := by
  induction g generalizing w with
  | inputs => simp [Gates.eval, Gates.back, pairing, read]
  | gate prev edges ih =>
    simp only [Gates.eval, Gates.back, pairing_gate]
    rw [← pairing_scatter]
    exact ih _ _

theorem pairing_seed (output : Vector (Fin n) d) (w : Fin d → K) (ks : List (Fin d))
    (v : Vector K n) :
    pairing le_rfl v (seed output w ks).out =
      (ks.map fun k => read le_rfl v output[k.val] * w k).sum := by
  induction ks with
  | nil => simp [seed, pairing, read]
  | cons k ks ih =>
    simp only [seed, pairing_addAt, ih, List.map_cons, List.sum_cons]
    rw [add_comm]

theorem duality (c : ProgramData K d) (x w : Fin d → K) :
    (∑ k, forward c x k * w k) = ∑ j, x j * transpose c w j := by
  have h := pairing_seed c.output w (List.finRange d) (c.gates.eval x le_rfl).out
  rw [← List.ofFn_eq_map, Fin.sum_ofFn] at h
  simp only [forward, transpose, forwardRun, transposeRun, read_ofFn]
  exact h.symm.trans (c.gates.substitute x le_rfl _)

def Computes (c : ProgramData K d) (A : Fin d → Fin d → K) : Prop :=
  ∀ (x : Fin d → K) (k : Fin d), forward c x k = ∑ j, A k j * x j

/-- Matrix entries for the specification. Evaluation never builds this table. -/
def entry (c : ProgramData K d) (k j : Fin d) : K :=
  forward c (fun i => if i = j then 1 else 0) k

theorem transpose_entry (c : ProgramData K d) (w : Fin d → K) (j : Fin d) :
    transpose c w j = ∑ k, entry c k j * w k := by
  simpa [entry] using (duality c (fun i => if i = j then 1 else 0) w).symm

/-- Every such program implements its matrix of forward responses to unit inputs. -/
theorem computes_entry (c : ProgramData K d) : Computes c (entry c) := by
  intro x k
  have h := duality c x (fun i => if i = k then 1 else 0)
  simp only [transpose_entry] at h
  simpa [mul_comm] using h

/-- Forward agreement on arbitrary inputs suffices to identify the actual
reverse run, without a symmetry assumption on the supplied matrix. -/
theorem transpose_spec {c : ProgramData K d} {A : Fin d → Fin d → K} (hc : Computes c A)
    (w : Fin d → K) (j : Fin d) : transpose c w j = ∑ k, A k j * w k := by
  have he (k : Fin d) : entry c k j = A k j := by
    rw [entry, hc]
    simp
  simp only [transpose_entry, he]

end WalshSigns.Scan.Circuit
