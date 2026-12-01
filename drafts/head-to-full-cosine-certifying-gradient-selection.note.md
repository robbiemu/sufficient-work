# From the head-to-full and cosine drafts to the joined T paper

The [cohort-Gram draft](head-to-full-gradient-topk.pdf) studied whether head selection survives an unknown relative gradient orientation. The [cosine screening draft](certifying-cosine-topk-without-candidate-grams.pdf) took the validation direction as known and bounded the unread candidate gradients one row at a time. The joining sprint found a sharp cutoff test that combines projected directions with sparse residual correlations, and showed how to bound update alignment conditional on the set that can actually win. Those results give [the joined T paper](certifying-gradient-selection.pdf) a common question about what partial gradient observations can certify.

The earlier drafts are the versions cited by the historical research records and reviews.
