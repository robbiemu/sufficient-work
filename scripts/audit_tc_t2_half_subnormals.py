#!/usr/bin/env python3
"""Check FP16 subnormal operands with the measured FP32-output head GEMM."""
import json

import torch


def main():
    device = torch.device("cuda")
    backend = torch.backends.cuda.matmul
    for name in ("allow_fp16_reduced_precision_reduction", "allow_fp16_accumulation"):
        if hasattr(backend, name):
            setattr(backend, name, False)
    shapes = ((1152, 151936, 896), (576, 50257, 768))
    for rows, classes, width in shapes:
        x = torch.zeros(rows, width, device=device, dtype=torch.float16)
        w = torch.zeros(classes, width, device=device, dtype=torch.float16)
        x[:, 0] = 2.0 ** -24
        x[1::2, 0] = -(2.0 ** -24)
        for rhs in (1.0, 2.0 ** -24):
            w[:, 0] = rhs
            observed = torch.mm(x, w.T, out_dtype=torch.float32)
            expected = x[:, 0].float()[:, None] * rhs
            matches = bool((observed == expected).all())
            print(json.dumps({"rows": rows, "classes": classes, "width": width, "half_rhs": rhs,
                              "first": float(observed[0, 0]), "second": float(observed[1, 0]),
                              "all_match": matches, "torch": torch.__version__}), flush=True)
            if not matches:
                raise AssertionError("The FP32-output matmul changed a half-subnormal operand")
            del observed


if __name__ == "__main__":
    main()
