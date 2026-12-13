module

public import KVReads.Halfspace.Geometry.Operands

/-!
# Bit tariff for the local geometric algorithm

This is a random-access bit model. The units below are an explicit
upper tariff, independent of elapsed time, compiler sharing and staging.
The outer traversal separately charges directory and page addressing,
lookups of original row IDs, masks, and aggregate arithmetic.

* A local event is a record operation, a pair of sign evaluations, a
  comparison of vector records, or a tuple construction and system test.
  The tariff reserves the largest of these workloads for every event.
* A system event allows a dense Gram product, a right-hand side and a
  verification product, and a Cramer solve. There are at most 130 rows
  and columns. A solve uses at most 131 determinants. A determinant is
  the permutation sum of `Matrix.det_apply'`. The tariff reserves a
  quadratic scan of the permutation list and quintic work per pair for
  permutation signs, tuple lookup and recomputation of matrix products.
* Each scalar operation or local address step costs `128 * w^3`: a
  schoolbook tariff for signed integer arithmetic, comparisons, long
  division and Euclidean normalization on w-bit fields. A rational
  operation allows two cross products and the extra carry before
  normalization. `localBits` includes offsets into local work arrays.
  The integer primitive tariff is the cost model. We do not identify
  its constants with an implementation of Lean's integer primitives.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

/-- Normalization and materialization, two record scans with duplicate
checks, the full cell test, and all generated candidate tuples. -/
def nodeEvents (sample vertices systems : ℕ) :=
  1 + (1 + sample + vertices)^2 + sample * vertices + systems

/-- Two disjointness tests by direct comparison. `copies` counts both
signed subsets. The query support is a subset of the stored vertices. -/
def labelEvents (vertices copies : ℕ) := (1 + vertices + copies)^2

/-- Construct both signed subsets, allowing comparison with another
realized label by full vertex values. -/
def signatureEvents (vertices : ℕ) :=
  2 * vertices + labelEvents vertices (4 * vertices)

/-- Per input row. Charge the entire plane enumeration, all attempted
intersections and their duplicate checks, every ordered pair of vertices,
the sample check on each pair and a full signature classification. Even
failed attempts are charged this allowance. A sample read starts from
an already selected row ID. -/
def writerEvents (sample vertices systems : ℕ) :=
  nodeEvents sample vertices 0 + (systems+1)^2 +
    vertices^2 * (sample+1) + signatureEvents vertices

def eventCap : ℕ :=
  nodeEvents sampleCap vertexCap candidateCap +
  labelEvents vertexCap (2 * vertexCap) +
  signatureEvents vertexCap +
  writerEvents sampleCap vertexCap vertexCap

def determinantSteps : ℕ := 32 * 131^5 * (Nat.factorial 130 + 1)^2
def squareSteps : ℕ := 4 * 131 * (determinantSteps + 131^3)
def eventSteps : ℕ := 64 * 131^3 * (squareSteps + 131^4)

/-- One scratch slot per allowed local step would suffice. The per-row
writer repeats the same local algorithm and reuses the scratch slots. -/
def localBits : ℕ := 1048576

def bitWidth (b : ℕ) := 4 * checkWidth b + localBits + 8

def eventFee (b : ℕ) := eventSteps * (128 * bitWidth b ^ 3)

def charge (bits events b : ℕ) := bits + events * eventFee b

variable {d : ℕ} {R : Type}

def nodePrice (h : Header d) (Q : Key d) (T : ℤ) :=
  charge (headerBits h) (nodeEvents h.sample.length h.vertices.length (querySystems h Q T))
    (queryHeight h Q T)

def labelPrice (h : Header d) (l : Label d) :=
  charge (labelBits l) (labelEvents h.vertices.length (l.pos.card + l.neg.card))
    (max (headerHeight h) (labelHeight l))

def signaturePrice (h : Header d) (k : Key d) :=
  charge (labelBits (signature h k)) (signatureEvents h.vertices.length)
    (max (headerHeight h) (keyHeight k))

def writerHeight (K : R → Key d) (rows : Finset R) (h : Header d) :=
  max (headerHeight h) (max rows.card.log2 (rows.sup fun i => keyHeight (K i)))

def writerPrice (K : R → Key d) (rows : Finset R) (s : List (Key d)) :=
  let h := publish s
  max 1 rows.card * charge (headerBits h)
    (writerEvents s.length h.vertices.length (planeSystems s)) (writerHeight K rows h)

/-- The arithmetic and geometry factors depend only on the dimension cap. -/
def widthConstant : ℕ :=
  4 * (dotFactor 130 * (solveFactor 130 * (dotFactor 130 * 8))) + localBits + 8

def costExponent : ℕ := 3

def costConstant : ℕ :=
  storageConstant + eventCap *
    (eventSteps * (128 * (widthConstant * (vertexFactor+1))^3))

end KVReads.Halfspace.Geometry
