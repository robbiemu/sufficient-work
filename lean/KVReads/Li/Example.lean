import KVReads.Li
open KVReads.Li
variable {B m H b : Nat} [NeZero B] [NeZero m] [NeZero H]
example (K : Keys B m) (hk : forall a, Index.Fits b (K a)) (x : Writer B m)
    (Q : Queries H) (R : Window B m) (V : Values B m)
    (hq : forall h, Index.Fits b (Q h)) :
    law B m (failure (publish b K x) Q R V) <= ENNReal.ofReal (401 / 8192) := by
  simpa [risk] using ((paid_start K hk).2 x Q R V hq).2.1.accuracy
