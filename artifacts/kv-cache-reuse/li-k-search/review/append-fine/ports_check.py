"""Reopen an independent fine archive and causal original-row files for every frozen numerical call."""
import argparse
import gc
from hashlib import sha256
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

import streams
import wire
from streams import HERE, LAYERS, POSITIONS, PREVIOUS, SEARCH, read, reader_files, write
from arithmetic import decode, grid, ids_digest

sys.path.insert(0, str(SEARCH/"small-scratch"))
import screen
from moment import Wire as Spectrum
import adaptive_closure as eager

KINDS = ("mass_1_over_40", "RMS_value")
METHODS = ("cap", "chord", "quadratic", "fine_eager")


class Closed:
    def __getattr__(self, name):
        raise AssertionError("access to an unfunded side channel: "+name)

    def __len__(self):
        raise AssertionError("length of an unfunded side channel")


class Rows:
    def __init__(self, path, rows, label, chronology):
        assert path.stat().st_size == 256*rows
        self.file = path.open("rb", buffering=0)
        self.rows = rows
        self.label = label
        self.chronology = chronology
        self.cache = {}
        self.read_B = self.gather_peak = 0

    def __len__(self):
        return self.rows

    def __array__(self, *args, **kwargs):
        raise AssertionError("wholesale original-row conversion")

    def __array_function__(self, func, types, args, kwargs):
        assert func is np.empty_like and args == (self,) and not kwargs
        return np.empty((self.rows, 128), dtype="<u2")

    def __getitem__(self, key):
        scalar = isinstance(key, (int, np.integer))
        if scalar:
            ids = [int(key)]
        elif isinstance(key, slice):
            ids = range(*key.indices(self.rows))
        else:
            a = np.asarray(key)
            assert a.ndim == 1
            if a.dtype == bool:
                assert len(a) == self.rows
                ids = np.flatnonzero(a)
            else:
                assert a.dtype.kind in "ui"
                ids = a
        self.gather_peak = max(self.gather_peak, 256*len(ids))
        values = []
        for addr in ids:
            j = int(addr)
            assert 0 <= j < self.rows
            if j not in self.cache:
                data = wire.exact_read(self.file, 256*j, 256)
                self.read_B += len(data)
                self.cache[j] = data
                self.chronology.append((self.label, j))
            values.append(self.cache[j])
        out = np.frombuffer(b"".join(values), "<u2").reshape(-1, 128)
        return out[0] if scalar else out


class SpectralReader:
    def __init__(self, path, count):
        self.path, self.count = path, count
        self.opened = 0
        self.size = 0

    def decode(self):
        payload = self.path.read_bytes()
        self.opened += 1
        self.size += len(payload)
        assert payload[:128] == streams.spectrum(self.count)
        end = 128 + self.count*256
        return Spectrum(payload[:128], payload[128:end], payload[end:]).decode()


def check_gate(criterion, a, u, rounding, s, s2, rs, us):
    assert a > 0 and min(u, rounding, s, s2, rs, us) >= 0
    if criterion == KINDS[0]:
        return 39*u <= a
    loss = u + rounding
    return (u == 0 and 512*loss <= a) or (
        loss <= a and s2 > 0 and (500*129*(a*(us+rs) + loss*s))**2 <= (23*128)**2 * a**3 * s2)


def run_call(work, layer, pos, query, arm, kind, kernel):
    n = pos+1
    g = (n-64)//128
    events = []
    keys, values = [Rows(work/f"query_{port}", n, port, events) for port in ("K","V")]
    norm = (work/f"norms-{g}").read_bytes() if kind == KINDS[1] else Closed()
    spectrum = SpectralReader(work/f"spectral-{g}",g) if arm in ("chord","quadratic") else Closed()
    readouts = []

    def open_fine(count_hint, layout_hint):
        view, paid = wire.read_paths(reader_files(work, g), g)
        readouts.append(paid)
        return view, paid["cold_B"], paid["wire_sha256"], "AFF1"

    try:
        if arm == "fine_eager":
            view, size, _, _ = open_fine(None, None)
            raw = 128+8704*g
            eager_layout = {"occupied_index_B":raw, "best_global_full_index_B":size}
            qg = grid(query)
            paid_norms = [norm] if kind == KINDS[1] else []
            answers, info, _, _ = eager.execute(kind, True, view, eager_layout, raw, keys, values,
                decode(query, qg), grid(keys[128*g:n]), qg, paid_norms)
            orders = [(a,b) for a,b,_ in answers]
            heads = info["heads"]
            cold = info["best_global_eager_index_and_KV_B"]
            output = {"max_search":info["initial_max_steps"],"initial_K":info["original_keys_after_max"]}
            assert info["source_key_ID_sha256"] == ids_digest(sorted(keys.cache))
            assert info["source_value_ID_sha256"] == ids_digest(sorted(values.cache))
            for h in heads:
                assert check_gate(kind,h["retained_weight_floor_ticks"],h["sound_unopened_mass_upper_ticks"],
                    h["retained_rounding_error_upper_ticks"],h.get("retained_lower_norm_product",0),
                    h.get("retained_lower_squared_norm_product",0),h.get("retained_error_norm_product_upper",0),
                    h.get("unopened_cap_norm_product_upper",0))
        else:
            old = screen.p.global_eager
            try:
                screen.p.global_eager = open_fine
                hint = SimpleNamespace(blocks=range(g))
                info, orders, _ = screen.cold(arm, kind, hint, Closed(), spectrum, keys, values, query,
                                              norm, layer, n, kernel, False)
            finally:
                screen.p.global_eager = old
            heads = info["head_results"]
            cold = info["cold_source_index_B"]
            opening = dict(info["opening"])
            for field in ("base_code_B","base_wire_sha256","base_layout","frozen_firstlevel_source_index_B"):
                opening.pop(field)
            output = {"opening":opening,"initial_bounds":info["initial_unopened_bounds_by_head"],
                      "norm_divisor":info["norm_common_divisor"],"common_scratch":info["common_scratch"],
                      "private_scratch":info["compact_private_scratch"],
                      "paid_K_words_sha256":info["postdecision_original_K_words_in_ID_order_sha256"],
                      "paid_V_words_sha256":info["postdecision_original_V_words_in_ID_order_sha256"]}
            assert info["bought_K_ID_sha256"] == ids_digest(sorted(keys.cache))
            assert info["retained_ID_union_sha256"] == ids_digest(sorted(values.cache))
            first_pool_value = next((i for i,(name,addr) in enumerate(events) if name=="V" and addr < 128*g), len(events))
            assert {addr for name,addr in events[:first_pool_value] if name=="V"} == set(range(128*g,n))
            assert all(name!="K" for name,_ in events[first_pool_value:])
            for h in heads:
                assert check_gate(kind,h["retained_lower_ticks"],h["unopened_upper_ticks"],
                    h["retained_rounding_allowance_ticks"],h["retained_lower_weight_times_norm"],
                    h["retained_lower_weight_times_squared_norm"],h["retained_rounding_times_norm"],
                    h["unopened_upper_weight_times_norm"])
    finally:
        keys.file.close()
        values.file.close()
    assert len(readouts) == 1
    spec_B = 0
    if arm in ("chord","quadratic"):
        assert spectrum.opened == 1
        spec_B = spectrum.size
    bill = {**readouts[0]["sources"], "original_K_B":keys.read_B, "original_V_B":values.read_B,
            "spectral_B":spec_B, "norm_B":len(norm) if kind == KINDS[1] else 0, "tape_B":0}
    assert cold == sum(bill.values())
    assert keys.read_B == 256*len(keys.cache) and values.read_B == 256*len(values.cache)
    assert set(int(i) for ids,_ in orders for i in ids) == set(values.cache)
    for h,(ids,words) in zip(heads, orders, strict=True):
        order = "retained_order_sha256" if arm == "fine_eager" else "retained_ID_order_sha256"
        assert h[order] == ids_digest(ids) and h["FP32_sha256"] == wire.sha(words.tobytes())
    trace = sha256()
    for label, addr in events:
        trace.update(label.encode()+wire.uint(addr,4))
    return {"position":pos, "arm":arm, "criterion":kind, "bill":bill, "total_B":cold,
            "cold_view":readouts[0], "paid_K":ids_digest(sorted(keys.cache)), "paid_V":ids_digest(sorted(values.cache)),
            "trace_sha256":trace.hexdigest(), "combined_port_cache_B":keys.read_B+values.read_B,
            "max_K_gather_B":keys.gather_peak, "max_V_gather_B":values.gather_peak, "details":output, "heads":heads,
            "output_words":[w.tobytes().hex() for _,w in orders]}


def check_prior(row, independent, historical):
    kind, arm = row["criterion"], row["arm"]
    if arm == "fine_eager":
        got = independent["controls"][kind]["eager"]
        ex = historical["controls"][kind]["eager"]
        assert (row["paid_K"],row["paid_V"]) == (got["K_IDs"],got["V_IDs"])
        assert (row["bill"]["original_K_B"],row["bill"]["original_V_B"]) == (got["K_B"],got["V_B"])
        assert row["details"]["max_search"] == ex["initial_max_steps"] and row["details"]["initial_K"] == ex["original_keys_after_max"]
        for h,words,old,other in zip(row["heads"],row["output_words"],ex["heads"],got["heads"],strict=True):
            assert all(old[k]==v for k,v in h.items())
            assert h["retained_order_sha256"] == other["order"] and h["FP32_sha256"] == other["FP32_sha256"]
            assert wire.sha(bytes.fromhex(words)) == other["FP32_sha256"]
            assert other["dense_omitted"] <= other["unopened_upper"]
            assert kind != KINDS[0] or 39*other["dense_omitted"] <= other["retained_floor"]
            assert kind != KINDS[1] or other["dense_RMS_upper_x1e8"] <= 5_000_000
    else:
        old = next(x for x in historical["compact"] if (x["arm"],x["criterion"]) == (arm,kind))
        got = next(x for x in independent["compact"] if (x["arm"],x["criterion"]) == (arm,kind))
        assert (row["paid_K"],row["paid_V"]) == (got["bought_K_ID_sha256"],got["retained_ID_union_sha256"])
        assert (row["bill"]["original_K_B"],row["bill"]["original_V_B"]) == (256*got["bought_original_K_rows"],256*got["bought_original_V_rows"])
        det = row["details"]
        assert det["initial_bounds"] == got["initial_unopened_bounds_by_head"] and det["norm_divisor"] == got["norm_common_divisor"]
        assert all(old["opening"][k]==v for k,v in det["opening"].items())
        assert det["common_scratch"] == old["common_scratch"] and det["private_scratch"] == old["compact_private_scratch"]
        assert det["paid_K_words_sha256"] == got["postdecision_original_K_words_in_ID_order_sha256"]
        assert det["paid_V_words_sha256"] == got["postdecision_original_V_words_in_ID_order_sha256"]
        for h,words,prev,answer,err in zip(row["heads"],row["output_words"],old["head_results"],got["head_results"],
                                           got["independent_dense_RMS_upper_x1e8"],strict=True):
            assert all(prev[k] == v for k,v in h.items())
            assert all(h[k]==v for k,v in answer.items() if k in h)
            assert words == prev["FP32_words_little_endian_hex"] == h["FP32_words_little_endian_hex"]
            assert wire.sha(bytes.fromhex(words)) == answer["FP32_sha256"]
            assert answer["dense_omitted_upper_ticks"] <= answer["unopened_upper_ticks"]
            assert kind != KINDS[0] or 39*answer["dense_omitted_upper_ticks"] <= answer["retained_lower_ticks"]
            assert kind != KINDS[1] or err <= 5_000_000
    assert row["cold_view"]["blocks"]*128 == independent["pool"]


def run(layer):
    old = read(PREVIOUS/f"decisions-{layer:02}.json")
    history = read(SEARCH/"decode-workload"/"results"/f"receipt-{layer:02}.json")
    checks = []
    with tempfile.TemporaryDirectory() as temp:
        home = Path(temp)
        src, new = streams.build(home, layer)
        kernel = screen.Kernel()
        for i,pos in enumerate(POSITIONS):
            n = pos+1
            for field,label in (("key_words","K"),("value_words","V")):
                (home/f"query_{label}").write_bytes(src[field][:n].tobytes())
            query = src["query_words"][i].copy()
            for criterion in KINDS:
                for arm in METHODS:
                    result = run_call(home, layer, pos, query, arm, criterion, kernel)
                    check_prior(result, old["calls"][i], history["calls"][i])
                    result["matches_independent_old_issuer_and_native_gates"] = True
                    checks.append(result)
            gc.collect()
            print(f"Completed the eight fresh decisions at layer {layer}, position {pos}", flush=True)
    return {"layer":layer,"capture":streams.CAP_DIGEST,"calls":checks}, new


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer", type=int, choices=LAYERS)
    p.add_argument("--output-dir", type=Path, required=True)
    a = p.parse_args()
    decisions, build = run(a.layer)
    write(a.output_dir/f"ports-{a.layer:02}.json", decisions)
    write(a.output_dir/f"streams-{a.layer:02}.json", build)
