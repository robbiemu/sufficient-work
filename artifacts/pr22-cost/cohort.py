"""Projection census shared by acquisition, measurement and audit."""
from pathlib import Path

LAYOUT = {
    "qwen": (24, "model.layers", {
        "q_proj": ("self_attn", "qkv", 896, 896),
        "k_proj": ("self_attn", "qkv", 128, 896),
        "v_proj": ("self_attn", "qkv", 128, 896),
        "o_proj": ("self_attn", "o", 896, 896),
        "gate_proj": ("mlp", "gate_up", 4864, 896),
        "up_proj": ("mlp", "gate_up", 4864, 896),
        "down_proj": ("mlp", "down", 896, 4864),
    }),
    "pythia": (12, "gpt_neox.layers", {
        "query_key_value": ("attention", "qkv", 2304, 768),
        "dense": ("attention", "o", 768, 768),
        "dense_h_to_4h": ("mlp", "up", 3072, 768),
        "dense_4h_to_h": ("mlp", "down", 768, 3072),
    }),
}

PAIRS = ("prior", "refresh")
PERCENT = (101,) + ((100, 105, 95, 110, 90, 102, 99, 101) * 8)[:63]
HERE = Path(__file__).resolve().parent


def order(model):
    n = LAYOUT[model][0]
    dev = (0, n//2)
    return (*dev, *(i for i in range(n) if i not in dev))


def key(layer, group):
    return f"b{layer:02}_{group}"


def budgets(floor):
    return [floor * p // 100 for p in PERCENT]


def checkpoint(model):
    import os
    if model == "qwen":
        return Path(os.environ["INPUT"]) / "checkpoint"
    assert model == "pythia"
    return Path("inputs/pythia")
