# Fixed-point Tensor Core arithmetic for the ReKV guard

## What PTX guarantees

CUDA 13.0 PTX specifies `D=A B+C` for integer `mma.sync.aligned`, with signed 32-bit accumulators and either wrapping or optional saturation on overflow. The `.m16n8k32` form accepts `.u8` or `.s8` multiplicands on `sm_80` and later. An accumulation starting at zero with (nle256) signed byte terms has sum of absolute products at most (256cdot128^2=2^{22}). Unsigned byte products give at most (256cdot255^2=16{,}646{,}400<2^{24}). Either choice excludes overflow for every summation order. Sign unpacking and warp-uniform execution must match the PTX instruction contract. The same bounded integer sums also have an exact scalar implementation on platforms without this MMA instruction. [NVIDIA CUDA 13.0 PTX ISA on matrix multiply-accumulate](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#warp-level-matrix-instructions-mma)

The measured BF16 Tensor Core path has an implementation-dependent score and value-dot allowance. The portable argument below applies once the reader or a verifier evaluates both relevant dot products using fixed-point integers and bounded rescaling. [NVIDIA CUDA 13.0 PTX ISA on BF16 multiplication and accumulation](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#warp-level-matrix-instructions-mma)

## Exact dyadic baseline

A finite BF16 number (x) is (2^{-133}I_x) for a signed integer (I_x). Write each (I_x) in balanced radix 256 as (sum_r 256^r x_r), with (x_rin[-128,127]). Each plane-pair dot (D_{rt}=sum_i x_{ir}y_{it}) is an exact INT8-to-I32 dot under the range bound. The complete dot is (sum_{rt}D_{rt}2^{-266+8(r+t)}). Each scaled term is individually exact in binary64 under the operand range here, while their signed sum can be enclosed by directed binary64 addition. A tighter common power of two per block is valid when its exact integer factorization is verified.

At the present (|q|,|k|,|v|le2^{16}) input cap, 19 signed byte planes suffice for arbitrary operands and 17 suffice for weights in ([0,1]). The general construction can therefore take up to 361 score plane-pair products and 323 value plane-pair products. These are worst-case arithmetic counts, with no claim of throughput. A single signed INT8 plane generally cannot hold a BF16 significand exactly, and independently varying per-element scaling factors cannot be moved outside a matrix dot.

## Affine packed candidate

The packed keys offer a smaller integer dot. Define the real affine candidate for a page by (	ilde k_{ij}=lambda_j+s_j c_{ij}), where page endpoints and steps are stored dyadics, (c_{ij}in[0,1023]) is the stored code, and (s_j) is the represented step. Define (a_j=q_j s_j), (b_q=sum_jq_j(lambda_j+512s_j)), and (d_{ij}=c_{ij}-512). Then
[
q^T 	ilde k_i=b_q+sum_j a_jd_{ij}.
]
Use a common dyadic scale (Delta) per head and page, and replace (a_j) by (Delta z_j) with an explicit residual bound. The candidate dot (sum_jz_jd_{ij}) uses bounded I32 matrix products. The centered ten-bit codes fit two signed byte planes. The integer width for (z_j) can be chosen from a measured or directed residual limit. Bound the dropped term by (|a-Delta z|_2|d_i|_2), or by a weighted element box. Evaluate (b_q), power-of-two rescaling, (1/sqrt{128}) and their combination with supported directed arithmetic. The page geometry must enclose residuals against the chosen affine representation. The BF16 reconstruction in the measured prototype is a different proxy because it rounds each affine reconstruction before the matrix product.

The 4-bit value codes likewise permit factoring. For dyadic weights (hat b_i=Delta_b B_i) and values (	ilde v_{ij}=mu_j+t_j c_{ij}),
[
sum_ihat b_i	ilde v_{ij}
 =Delta_bleft(mu_jsum_i B_i+t_jsum_i B_i c_{ij}ight).
]
For example, (Delta_b=2^{-15}) represents unit weight with (B_i=32768) and uses two unsigned byte planes for (B_i). The code (c_{ij}) widens from four to eight bits. Ordinary exact integer addition handles (sum_i B_i), and overflow-free INT8-to-I32 products handle each code plane. Power-of-two scaling and outward affine recombination cover the real result. The weight enclosure includes explicit grid rounding and exponential error. Raw suffix and reopened pages can use the full dyadic method, a bounded fixed-point approximation with its own radii, or bounded scalar floating-point dot products.

## Remaining proof obligations

The integer dots give exact arithmetic for their chosen integers. The end-to-end proof must propagate operand residuals, affine rebasing, exponent intervals, merge scaling, numerator and denominator enclosure, and the actual returned BF16 word through the sufficient inequality. PTX specifies a finite error bound for `ex2.approx.f32`, and a directed software exponential supplies another supported route. An implementation must bind its overflow checks, digit representation and selected instructions to the build it measures. Pass rate and latency for the integer candidate remain unmeasured. [NVIDIA CUDA 13.0 PTX ISA on base-2 exponential](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#floating-point-instructions-ex2)
