"""The fixed RULER-only conditional + packed reader on the later PG-19 G0 panel."""
import argparse
import ctypes
from fractions import Fraction
import hashlib
import importlib.util
import json
from pathlib import Path
import struct
import sys
from types import ModuleType
from unittest.mock import patch

import numpy as np


SCHEDULE = (0, 1, 16, 48, 80, 112, 126, 127, 128, 144, 176, 208, 240, 254,
            255, 256, 272, 304, 336, 368, 382, 383)
PHASES = (65088, 65471)
SEALS = {0: 65024, 127: 65152, 255: 65280, 383: 65408}
IDENTITY = ("smollm3", "pg19-later-window-100000", 65536, 17, 0)
RAW_BYTES = 256
TRAIN = {
    "ruler-16384": "937c9bf77544fbbd658f314103d1cd216d7003a4c1ce18d3aa36eaa9de37f6cc",
    "ruler-32768": "31f6248249811817bfcd342e438f491677380859ca9c4d0178796d819c3f9837",
    "ruler-65536": "82b2999e4d8a90a185d43b64b00a66ec1f066a25eb498e7dd5f0ffb5b7df076f",
}
ORIGINAL = {
    "regional-hull/packed-backing/paid_hull.py": "411ff76caf1c9afd900a50fe2eba75d05333792eb8378d6e374fd147216bb9ea",
    "regional-hull/packed-backing/packed_backing.py": "fb87ed74095c5846ec2f94abef9fd2540a2c468a8f27f6b3b65a5ce41eb12e5b",
    "regional-hull/packed-backing/replay_backing.py": "c181b36ccf127798f2f2c4e7b5bf0ea6437377795caf6d66cda81b49c828be25",
    "regional-hull/review/packed/audit_conditional.py": "76bebfe42cac1b3fccf9a4995cd55ac954cf453e4279c62477cc4ef17fe6a08d",
    "bound-slack/ladder/hierarchical_grant.py": "ef419c95c6b4c78fbfd61423a06023e3c080ca2309dff2ce5f5feb6a1e1e09a5",
}


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def imported(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def edited_load(path, name, source):
    module = ModuleType(name)
    module.__file__ = str(path)
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


def replace_once(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new)


def isolate_paid_issuer(source):
    source = replace_once(source, "ref,directed,nominal,mode,vmax,packed=None",
                          "ref,seed,nominal,mode,vmax,packed=None,capture=None")
    source = replace_once(source, "    seed=p.ref.seed_for(('smollm3','pg19',nominal,17,0,n-1),0)\n", "")
    source = replace_once(source, "        # All subsequently used dense operands are verifier-only reads.\n"
                          "        reference=dict(shared_mark_sha256=ref['shared_mark_sha256'],stops=ref['stops'],transcript=ref['transcript'])\n", "")
    start = source.index("        walker.validate(stages,proof,")
    end = source.index("        stages['fallback_K_B']", start)
    source = source[:start] + "        capture.update(reader=reader,proof=proof,words=proof[2])\n" + source[end:]
    source = replace_once(source, "        out,ratio=completion.dense_words(q,key,value,iv,gate)\n",
                          "        out,ratio=completion.dense_words(q,key,value,iv,gate)\n"
                          "        capture.update(words=out)\n")
    source = replace_once(source, "    stages.update(pool=m,offset=off,visible=n,nominal=nominal,mode=mode,matched_split_K_B=ref['split']['query_K_B'],\n"
                          "                  matched_signed_K_B=ref['signed']['query_K_B'],full_BF16_K_B=n*256)",
                          "    stages.update(pool=m,offset=off,visible=n,nominal=nominal,mode=mode,full_BF16_K_B=n*256)")
    return source


def prepare(repo, config, library_path, output):
    packet = repo / "artifacts/kv-cache-reuse/rolling-pilots"
    for path, expected in ORIGINAL.items():
        assert digest(packet / path) == expected, path
    hull_path = packet / "regional-hull/packed-backing/paid_hull.py"
    derived = isolate_paid_issuer(hull_path.read_text())
    (output / "isolated_paid_hull.py").write_text(derived)
    hull = edited_load(hull_path, "paid_hull", derived)
    hull.configure(repo, config)
    sys.modules["paid_hull"] = sys.modules["conditional_hull"] = hull
    sys.path.insert(0, str(hull_path.parent))
    backing = imported(hull_path.with_name("replay_backing.py"), "replay_backing")
    ordinary = imported(packet / "regional-hull/conditional/ordinary_conditional.py", "ordinary")
    audit_path = packet / "regional-hull/review/packed/audit_conditional.py"
    source = replace_once(audit_path.read_text(),
                         "def independent_marks(nominal, pool, visible):\n"
                         "    tags = ['smollm3', 'pg19', nominal, 17, 0, visible-1, 0]",
                         "def independent_marks(identity, pool):\n    tags = [*identity, 0]")
    source = replace_once(source, "        assert Fraction(ceiling,10**9) < Fraction(ratio[h]) <= Fraction(1,20)",
                         "        assert Fraction(ceiling,10**9) <= Fraction(1,20) and Fraction(ratio[h]) <= Fraction(1,20)")
    audit = edited_load(audit_path, "audit_conditional", source)
    library = ctypes.CDLL(str(library_path))
    library.weights.argtypes = [
        np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS"), ctypes.c_size_t, ctypes.c_int, ctypes.c_int,
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    ]
    library.weights.restype = None
    sources = {**ORIGINAL}
    for dependency in (hull.ph, hull.cells, hull.p, hull.iv, hull.gate, hull.issuer, ordinary, hull.completion):
        path = Path(dependency.__file__)
        sources[str(path.relative_to(repo))] = digest(path)
    return hull, backing, ordinary, audit, library, sources


def load_capture(fresh, config):
    manifest_path = fresh / "manifest.json"
    archive = fresh / "layer_17.npz"
    assert digest(manifest_path) == "f0aaca2ff00e7a88f0edbfe08004c5facd17b11fedaf6440708ffbc7b2f8a660"
    assert digest(archive) == "85b49f917cc222d4c423c2902afc8ee678901e2fc5d293828c76098a78ce3c6d"
    manifest = json.loads(manifest_path.read_bytes())
    assert digest(config) == manifest["checkpoint_sha256"]["config.json"]
    with np.load(archive, allow_pickle=False) as source:
        raw = [source[key] for key in ("q", "k", "v")]
        for key, array in zip(("q", "k", "v"), raw, strict=True):
            assert array.dtype == np.dtype("<u2")
            assert sha(array.tobytes()) == manifest["operand_sha256_le_u16"]["17"][key]
        q, k, v = raw
        positions = source["query_positions"]
    assert positions.tolist() == manifest["query_positions"]
    assert positions[0] == PHASES[0] and positions[-1] == PHASES[-1]
    assert manifest["first_eos_offset"] is None and manifest["pre_eos_call_count"] == 384
    return q[:, :4].copy(), k[:, 0].copy(), v[:, 0].copy(), positions, manifest


def json_dump(path, content):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(content, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temp.replace(path)


def retained(hull, writer, store, m, n):
    fine = writer.fine
    return dict(
        exact_packed_B=store.resident_bytes(), exact_suffix_B=(n-m)*RAW_BYTES,
        fine_B=hull.ph.align(len(fine.rails)) + hull.ph.align(len(fine.codes)) +
               hull.ph.align(len(fine.basis_B)+len(fine.widths_B)+len(fine.global_grid())),
        joint_B=sum(map(len, writer.records.values())), conditional_B=sum(map(len, writer.refinement.values())),
        coarse_banks_B=sum(map(len, writer.books)), directory_B=hull.LINE,
    )


def run_paid(hull, writer, store, q, k, v, off, m, n):
    state = {}
    original = hull.walker.pivot

    def observed_pivot(roots, reader, keys):
        result = original(roots, reader, keys)
        ledger = reader.ledger().copy()
        exact = keys.source.ledger()
        state["pivot_reads"] = dict(index=ledger, exact=exact, K_B=sum(ledger.values())+sum(exact.values()),
                                   fine_rows=16*len(reader.fine_indices), exact_rows=len(keys.dots))
        return result

    with patch.object(hull.walker, "pivot", observed_pivot):
        result = hull.serve_one(writer, q, k, v, dict(pool=m, visible=n, offset=off),
                                hull.p.ref.seed_for((*IDENTITY, n-1), 0), IDENTITY[2], "conditional",
                                struct.unpack("<d", writer.norm)[0], packed=store, capture=state)
    words = state["words"]
    assert words.dtype == np.dtype("<f4") and words.shape == (4, 128)
    assert result["output_sha256"] == sha(words.tobytes())
    result["emitted_FP32_le_hex"] = words.tobytes().hex()
    result["resident_K"] = retained(hull, writer, store, m, n)
    result["resident_K_B"] = sum(result["resident_K"].values())
    result["pivot_reads"] = state.get("pivot_reads")
    return result, state


def verify(hull, ordinary, audit, library, result, state, qword, query, key, value):
    n, m = result["visible"], result["pool"]
    words = state["words"]
    bound = result["normalized_error_ceiling"] if result["fallback"] else result["upper_RMS"]
    assert max(bound) <= .05
    dots, scale, lower, upper, ratio = audit.dense_check(qword, key[:n], value[:n], words, bound, library)
    nominal_weights = np.exp((dots-dots.max(1, keepdims=True)).astype(float)/(scale*np.sqrt(128)))
    value64 = audit.decode(value[:n])
    weights = nominal_weights/nominal_weights.sum(1)[:, None]
    reference = weights@value64
    rms = np.sqrt(weights@np.einsum("ij,ij->i", value64, value64))
    record = {
        "offset": result["offset"], "output_sha256": result["output_sha256"],
        "directed_realized_RMS_billionths": ratio,
        "realized_RMS_nominal": (np.linalg.norm(words.astype(float)-reference, axis=1)/rms).tolist(),
    }
    if result["fallback"]:
        record["ordinary_unopened_fraction_directed"] = [0.] * len(words)
        return record

    reader = state["reader"]
    paid_tape, path, _, paid_ids = state["proof"]
    ids = np.asarray(sorted(paid_ids), dtype=np.int64)
    assert np.array_equal(dots.argmax(1), result["pivot"])
    tape = audit.independent_marks((*IDENTITY, n-1), m)
    for node in paid_tape.exposed:
        start, width = node
        assert tape[start:start+width].min() == hull.issuer.mark(paid_tape, node)
    mark_lo = np.maximum(0., np.nextafter(tape, -np.inf))
    mark_hi = np.minimum(1., np.nextafter(tape, np.inf))
    first = np.full((4, m), hull.p.END, dtype=np.int64)
    hot_at_stop = np.zeros((4, m), dtype=bool)
    visits = [[] for _ in range(4)]
    for head, level, candidates, heavy in path:
        lo, hi = float(hull.issuer.glo[level]), float(hull.issuer.ghi[level])
        assert Fraction(lo)**4 <= Fraction(1, 2**level) <= Fraction(hi)**4
        possible = upper[head,:m] >= np.nextafter(lo*mark_lo, -np.inf)
        certain = lower[head,:m] >= np.nextafter(hi*mark_hi, np.inf)
        hot_lo = lower[head,:m] >= hi
        hot_hi = upper[head,:m] >= lo
        assert np.array_equal(possible, certain) and np.array_equal(hot_lo, hot_hi)
        assert np.array_equal(candidates, np.flatnonzero(certain))
        assert np.array_equal(heavy, np.flatnonzero(hot_lo))
        first[head, candidates] = np.minimum(first[head, candidates], level)
        hot_at_stop[head] = hot_lo
        visits[head].append(level)
    assert all(levels == list(range(stop+1)) for levels, stop in zip(visits, result["stops"], strict=True))
    checked_caps = 0
    coarse = list(reader.bounds.items())
    coarse += [((128*idx, 128), cap) for idx,cap in reader.exact_lower.items()]
    coarse += [((16*idx, 16), cap) for idx,cap in reader.refined.items()]
    for (start, width), cap in coarse:
        maxima = dots[:, start:start+width].max(1)
        assert all(audit.score_contains(c,d,scale) for d,c in zip(maxima,cap,strict=True))
        checked_caps += 4
    for page, fine in reader.pages.items():
        for slot, (cap, _) in fine.fine.items():
            start = 128*page+16*slot
            assert all(audit.score_contains(c,d,scale)
                       for d,c in zip(dots[:,start:start+16].flat,cap.flat,strict=True))
            checked_caps += cap.size

    ordinary_result = ordinary.ordinary(reader, query, key, m, n, ids, result["pivot"])
    missing = np.ones(n, dtype=bool)
    missing[ids] = False
    missing_upper = hull.iv.positive_sum_bounds(upper[:,missing])[1] if missing.any() else np.zeros(4)
    total_lower = hull.iv.positive_sum_bounds(lower)[0]
    dense_missing_bound = hull.iv.up(missing_upper/total_lower)
    assert np.all(dense_missing_bound <= ordinary_result["ordinary_upper"])
    record.update(
        exact_pivot=result["pivot"], exact_cap_checks=checked_caps, exact_head_level_checks=len(path),
        shared_mark_sha256=sha(tape.astype("<f8").tobytes()), exact_K_row_IDs_sha256=sha(ids.astype("<u4").tobytes()),
        transcript=hull.p.prior.transcript(first, hot_at_stop),
        ordinary=ordinary_result, ordinary_unopened_fraction_directed=dense_missing_bound.tolist(),
        ordinary_unopened_fraction_nominal=weights[:,missing].sum(1).tolist(),
    )
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repo", "ruler", "fresh", "config", "mpfr", "out", "freeze"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    assert __debug__ and np.__version__ == "2.5.5"
    assert args.repo == Path.cwd()
    assert digest(args.freeze) == "9ceeda82d157fe66789e75ad2c42ad142eeaeb6b5be950920b3eff3cc3fa9b71"
    assert not (args.out / "paid.json").exists()
    args.out.mkdir(exist_ok=True)
    hull, backing, ordinary, audit, mpfr, sources = prepare(args.repo, args.config, args.mpfr, args.out)
    for name, expected in TRAIN.items():
        assert digest(args.ruler / name / "layer_17.npz") == expected
    names = tuple(name for name in hull.ph.CAL if name.startswith("ruler-"))
    assert set(names) == set(TRAIN)
    hull.ph.CAL = hull.cells.CAL = names
    hull.cells.PHASES["target"] = PHASES
    basis, widths = hull.ph.train(args.ruler, "external-target", 256)
    writer = hull.Writer(hull.learn(args.ruler, PHASES, names), hull.ph.Records(basis, widths), PHASES)
    with np.load(args.ruler / "ruler-65536/layer_17.npz", allow_pickle=False) as source:
        codec = backing.encode_bank(source["k"][:, 0])
    store = backing.Backing(codec)
    print("Frozen banks ready", flush=True)
    qword, k, v, positions, manifest = load_capture(args.fresh, args.config)
    query = hull.ph.prior.decode(qword)
    pools = (positions+1-64)//128*128
    offsets = [0, *(np.flatnonzero(np.diff(pools))+1).tolist()]
    assert {offset: int(pools[offset]) for offset in offsets} == SEALS
    paid = dict(
        archive_sha256=manifest["layer_file_sha256"]["layer_17.npz"],
        capture_manifest_sha256=digest(args.fresh / "manifest.json"),
        config_sha256=digest(args.config), schedule=SCHEDULE, seals=SEALS, identity=IDENTITY, phases=PHASES,
        calibration=TRAIN, basis_sha256=sha(writer.fine.basis_B), widths_sha256=sha(writer.fine.widths_B),
        coarse_bank_sha256=[sha(book) for book in writer.books], exponent_bank_sha256=sha(codec),
        source_sha256=sources, freeze_sha256=digest(args.freeze), harness_sha256=digest(Path(__file__)),
        derived_paid_source_sha256=digest(args.out / "isolated_paid_hull.py"),
        device_timing=None, publication=[], rows=[],
    )
    audit_rows = []
    for off in SCHEDULE:
        m, n = int(pools[off]), int(positions[off])+1
        if off in SEALS:
            stage = backing.publication(writer, store, k, v, m)
            stage["offset"] = off
            stage["value_norm_write_B"] = writer.history[-1]["norm_write_B"]
            paid["publication"].append(stage)
            print(off, "published", m, flush=True)
        assert writer.raw_m == store.rows == m
        result, working = run_paid(hull, writer, store, query[off], k, v, off, m, n)
        paid["rows"].append(result)
        json_dump(args.out / "paid.json", paid)
        print(off, "paid", result["paid_K_B"], result.get("native_rows_with_fine_codes"),
              result.get("upper_RMS"), "dense" if result["fallback"] else "", flush=True)
        verified = verify(hull, ordinary, audit, mpfr, result, working, qword[off], query[off], k, v)
        audit_rows.append(verified)
        json_dump(args.out / "verification.json", {"rows": audit_rows})
        print(off, "checked", max(verified["directed_realized_RMS_billionths"]), flush=True)


if __name__ == "__main__":
    main()
