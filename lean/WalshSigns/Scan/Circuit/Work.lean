module

public import WalshSigns.Scan.Circuit.Run

/-! Exact charges for the traversals, followed by linear bounds in the
description size. The formulas include every edge even if its coefficient
or the weight of its target gate happens to be zero. -/

@[expose] public section

namespace WalshSigns.Scan.Circuit

variable {K : Type} {d n N : ℕ}

theorem loadEdges_work (es : List (Edge K n)) :
    (loadEdges es).work = 2 + 10 * es.length := by
  induction es <;> simp only [loadEdges, List.length_cons, List.length_nil, *]
  omega

theorem Gates.load_work (g : Gates K d n) :
    g.load.work = 4 + 4*d + 12*g.count + 10*g.incidences := by
  induction g <;>
    simp only [Gates.load, Gates.count, Gates.incidences, loadEdges_work, *] <;> omega

theorem setupWork_eq (c : ProgramData K d) :
    setupWork c = 8 + 10*d + 12*c.gates.count + 10*c.gates.incidences := by
  simp only [setupWork, prepare, Gates.load_work]
  omega

theorem setupWork_le (c : ProgramData K d) : setupWork c ≤ 32 * size c := by
  rw [setupWork_eq, size]
  omega

theorem gather_work [Zero K] [Add K] [Mul K] (h : n ≤ N) (v : Vector K N)
    (es : List (Edge K n)) : (gather h v es).work = 2 + 10 * es.length := by
  induction es <;> simp only [gather, List.length_cons, List.length_nil, *]
  omega

theorem Gates.eval_work [Zero K] [Add K] [Mul K] (g : Gates K d n) (x : Fin d → K)
    (h : n ≤ N) : (g.eval x h).work = 4 + 6*N + 12*g.count + 10*g.incidences := by
  induction g <;>
    simp only [Gates.eval, Gates.count, Gates.incidences, gather_work, *] <;> omega

theorem seed_work [Zero K] [Add K] (output : Vector (Fin n) d) (w : Fin d → K)
    (ks : List (Fin d)) : (seed output w ks).work = 4 + 4*n + 14 * ks.length := by
  induction ks <;> simp only [seed, List.length_cons, List.length_nil, *] <;> omega

theorem scatter_work [Add K] [Mul K] (h : n ≤ N) (v : Vector K N) (t : K)
    (es : List (Edge K n)) : (scatter h v t es).work = 2 + 12 * es.length := by
  induction es <;> simp only [scatter, List.length_cons, List.length_nil, *]
  omega

theorem Gates.back_work [Add K] [Mul K] (g : Gates K d n) (h : n ≤ N) (w : Vector K N) :
    (g.back h w).work = 2 + 12*g.count + 12*g.incidences := by
  induction g generalizing w <;>
    simp only [Gates.back, Gates.count, Gates.incidences, scatter_work, *]
  omega

variable [Zero K] [Add K] [Mul K]

theorem forwardWork_eq (c : ProgramData K d) (x : Fin d → K) :
    forwardWork c x = 8 + 12*d + 18*c.gates.count + 10*c.gates.incidences := by
  simp only [forwardWork, forwardRun, Gates.eval_work]
  have := c.gates.signals_eq
  omega

theorem transposeWork_eq (c : ProgramData K d) (w : Fin d → K) :
    transposeWork c w = 10 + 24*d + 16*c.gates.count + 12*c.gates.incidences := by
  simp only [transposeWork, transposeRun, seed_work, List.length_finRange, Gates.back_work]
  have := c.gates.signals_eq
  omega

theorem forwardWork_le (c : ProgramData K d) (x : Fin d → K) :
    forwardWork c x ≤ 32 * size c := by
  rw [forwardWork_eq, size]
  omega

theorem transposeWork_le (c : ProgramData K d) (w : Fin d → K) :
    transposeWork c w ≤ 32 * size c := by
  rw [transposeWork_eq, size]
  omega

end WalshSigns.Scan.Circuit
