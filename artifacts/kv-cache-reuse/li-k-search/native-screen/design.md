# A separate native decoder screen

This design is written before loading model weights, capturing decoder queries,
or evaluating a gate. It is an additional experiment for the broadened search.
It cannot replace the original SmolLM3 archives or repair the still-unmeasured
packed-versus-packed comparison in PR 18.

## Frozen inputs and selection

Use the public `Qwen/Qwen3-0.6B` model at revision
`c1899de289a04d12100db370d81485cdf75e47ca`, without remote model code. Its native
head dimension is 128 and its grouped-query ratio is two, not four. Capture the
first KV group and both of its query heads at layers 0, 13 and 27. No head or
layer is selected using a gate outcome.

Use the plain text of *Alice's Adventures in Wonderland*, Project Gutenberg
ebook 11, from `https://www.gutenberg.org/ebooks/11.txt.utf-8`. Preserve the
downloaded source hash and exact input token IDs. Use the first 16,386 token IDs,
without a chat template. If the document is shorter, stop and record the failed
input requirement instead of repeating text or selecting another document.

Run the model on CPU with native BF16 weights and activations, evaluation mode,
and SDPA attention. Pin and record the library versions and model files. Prefill
in chunks of at most 1,024 tokens. After consuming 4,096 and 16,384 input tokens,
run the next two input tokens as separate, teacher-forced decoder steps. The
four retained query positions are therefore 4,096, 4,097, 16,384 and 16,385,
with cache lengths one greater than those zero-based positions. Generation
quality is not the purpose of this teacher-forced capture.

Capture the actual post-normalization, post-rotary Q and K tensors and the
actual V projections used by those layers. Preserve their uint16 BF16 words.
Do not recompute the queries or round a float32 model to manufacture native
BF16 inputs. Assert that the captured K tensors agree with the model's cache.
The published source and source-word hashes identify this specific CPU run;
other backends may produce different words.

## Frozen comparisons

Evaluate the already specified single-order reader and the original exact-order
gate on every selected head. Keep rejected queries and all dense fallbacks.
Charge the shared source and index meters across each native two-head group.
Report the native group size prominently beside all byte totals. This is a
coverage and accounting screen, not a four-head replay or latency benchmark.

The projection diagnostic fits its basis to keys only. For each selected
prefix, examine ranks 1, 2, 4, 8, 16, 32, 64, 96 and 127, using deterministic
SVD with its implementation and rounding recorded. Report both a paid box
envelope and the actual residual-score oscillation computed by an explicitly
dense observer. The latter is a diagnostic and is never treated as free query
metadata. The one-dimensional published projection reader uses its fixed
axis; an SVD fit is a separate diagnostic, not an unreported change to that
reader.

Do not retune the algorithms or select an easier layer after seeing this
screen. A failed condition is informative: report whether the condition fails
because of actual residual scores or because the envelope is conservative.
The current synthetic witnesses and their fixed query populations remain
separate. Store capture and observer scripts, exact manifests and all selected
results so that a fresh reviewer can check the screen.

## Scope

One small model, one text and four teacher-forced steps cannot establish typical
decoder coverage or speed. A successful certificate on these exact native words
has its stated mathematical meaning. A failed sufficient condition is not a
lower bound against other indices. Claims about the original pinned SmolLM3
traces remain unchanged.
