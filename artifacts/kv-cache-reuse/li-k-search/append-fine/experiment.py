"""Build actual append streams and execute every registered fine-backed cold decision."""
import argparse
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
import shutil
import struct
import tempfile
import tracemalloc
from types import SimpleNamespace
import traceback

import numpy as np

from fine_archive import END, RAW, FineWriter, canonical, line_size, parse_root, put, read_at, read_view, restore_frame
from frozen import (ARMS, HERE, KINDS, LEAF, LINE, MANIFEST, OLD, POSITIONS, REVIEW, ROW, Wire, aligned,
                    digest, eager, file_sha, gate, load_json, p, save, screen, seal, validate)


@contextmanager
def allocation(sample, destination, key):
    if not sample:
        yield
        return
    tracemalloc.start()
    try:
        yield
        live, peak = tracemalloc.get_traced_memory()
        destination[key] = {"traced_live_B":live, "traced_peak_B":peak}
    finally:
        tracemalloc.stop()


class SideStores:
    """Separate norm, spectral-mean, spectral-radius and spectral-descriptor streams."""
    def __init__(self, work):
        self.norm, self.mean, self.radius, self.header = (work/name for name in
            ("norms.bin", "means.bin", "radii.bin", "spectrum.bin"))
        for path in (self.norm, self.mean, self.radius):
            path.write_bytes(b"")
        self.initial_B = self.header.write_bytes(p.wire(16, []).header)

    def append(self, index, native_values, mean, radius):
        current = native_values.copy()
        norm = p.low_grid_words(current)
        assert len(norm) == LEAF*2 and len(mean) == 256 and len(radius) == 2
        with self.norm.open("ab", buffering=0) as ns, self.mean.open("ab", buffering=0) as ms:
            norm_write, mean_write = ns.write(norm), ms.write(mean)
        slot = index % (LINE//2)
        page = (index//(LINE//2))*LINE
        with self.radius.open("r+b", buffering=0) as rs, self.header.open("r+b", buffering=0) as hs:
            prior = read_at(rs, page, LINE) if slot else b""
            line = bytearray(prior) if slot else bytearray(LINE)
            assert not any(line[2*slot:])
            line[2*slot:2*slot+2] = radius
            rw = put(rs, page, line)
            header = read_at(hs, 0, LINE)
            old = struct.unpack_from("<4sHHI",header)
            assert old == (b"SM01",16,128,index) and not any(header[12:])
            hw = put(hs, 0, aligned(struct.pack("<4sHHI",b"SM01",16,128,index+1)))
        return {"spectral":{"spectral_immutable_mean_writes_B":mean_write,
                            "spectral_radius_line_writes_B":rw, "spectral_prior_radius_line_reads_B":len(prior),
                            "spectral_descriptor_prior_reads_B":len(header),"spectral_descriptor_writes_B":hw},
                "norm":{"original_V_read_for_sealed_norms_B":current.nbytes,"immutable_norm_writes_B":norm_write},
                "spectral_mean_sha256":digest(mean),"spectral_radius_sha256":digest(radius),
                "immutable_norm_packet_sha256":digest(norm)}


class ColdSpectrum:
    def __init__(self, side):
        self.side = side
        self.fetched = 0
        self.opens = 0

    @property
    def size(self):
        return self.fetched

    def decode(self):
        self.opens += 1
        h, m, r = (f.read_bytes() for f in (self.side.header, self.side.mean, self.side.radius))
        self.fetched += len(h)+len(m)+len(r)
        return Wire(h, m, r).decode()


class PaidRows:
    """Return only requested original BF16 rows and deduplicate backing reads within a call."""
    def __init__(self, path, n):
        self.n = n
        self.io = path.open("rb", buffering=0)
        assert path.stat().st_size == n*ROW
        self.fetched = {}
        self.read_B = 0
        self.max_gather_B = 0

    def __len__(self):
        return self.n

    def __array__(self, *args, **kwargs):
        raise AssertionError("unpaid conversion of original stream")

    def __array_function__(self, func, types, args, kwargs):
        assert func is np.empty_like and args == (self,) and not kwargs
        return np.empty((self.n, 128), dtype="<u2")

    def __getitem__(self, key):
        scalar = isinstance(key, (int, np.integer))
        if scalar:
            ids = (int(key),)
        elif isinstance(key, slice):
            ids = range(*key.indices(self.n))
        else:
            ids = np.asarray(key)
            assert ids.ndim == 1 and ids.dtype.kind in "iu"
        data = []
        for index in ids:
            i = int(index)
            assert 0 <= i < self.n
            if i not in self.fetched:
                self.fetched[i] = read_at(self.io, i*ROW, ROW)
                self.read_B += len(self.fetched[i])
            data.append(self.fetched[i])
        self.max_gather_B = max(self.max_gather_B, len(data)*ROW)
        rows = np.frombuffer(b"".join(data), dtype="<u2").reshape(-1,128)
        return rows[0] if scalar else rows


def index_audit(writer, events, old_hash, block):
    """Observer reads all current files after publication. This is outside the writer bill."""
    e = events[-1]
    root, ends, body = (f.read_bytes() for f in (writer.root, writer.ends, writer.body))
    count, grid, extent, dirs = parse_root(root)
    assert (count, grid, extent, dirs) == (e["seal"], e["prefix_grid"], len(body), len(ends))
    expected_ends = aligned(b"".join(END.pack(f["end_B"]) for f in events))
    assert ends == expected_ends and body[e["start_B"]:] and digest(memoryview(body)[:e["start_B"]]) == old_hash
    new_frame = body[e["start_B"]:]
    assert digest(new_frame) == e["selected"]["frame_sha256"]
    assert restore_frame(new_frame, count-1)[:2] == (block, e["block_grid"])
    e["frame_stream_sha256"] = digest(body)
    e["descriptor_sha256"], e["directory_sha256"] = digest(root), digest(ends)
    assert e["writer"]["directory_prior_line_read_B"] == (0 if (count-1)%16 == 0 else LINE)
    return e["frame_stream_sha256"]


def historical_view(writer, count, prior, archive_dir, memory):
    with allocation(True, memory, "decode_pool_"+str(count)):
        legacy, view = read_view(writer.root, writer.ends, writer.body, count)
    packets = p.Packets(legacy)
    backed, size, old_sha, name = p.global_eager(packets, packets.layout())
    assert backed.header == legacy.header and backed.blocks == legacy.blocks
    assert (size, old_sha, name) == (prior["global_snapshot_write_B"],prior["selected_sha256"],prior["format"])
    assert view["prefix_grid"] == prior["cumulative_key_grid"]
    view.update({"historical_archive_sha256":old_sha, "historical_archive_B":size,
                 "historical_layout":name,"legacy_words_equal_historical_index":True})
    for path, label in ((writer.root,"root"),(writer.ends,"ends")):
        shutil.copyfile(path, archive_dir / f"{label}-{count:03}.bin")
    return view


def close_reader(method, kind, layer, n, query, fine, side, work, kernel):
    count = (n-64)//LEAF
    source, values = PaidRows(work/"K", n), PaidRows(work/"V", n)
    spectrum = ColdSpectrum(side)
    norm = side.norm.read_bytes() if kind == "RMS_value" else b""
    views = []
    def fetch(packet, layout):
        block_view, record = read_view(fine.root, fine.ends, fine.body, count)
        views.append(record)
        return block_view, record["cold_fine_B"], record["stored_prefix_sha256"], "append_fine_frames"
    try:
        if method == "fine_eager":
            block_view, cost, _, _ = fetch(None,None)
            raw_size = LINE+RAW*count
            layout = {"occupied_index_B":raw_size, "best_global_full_index_B":cost}
            qg = p.native_grid(query)
            outputs, info, grid, maximum = eager.execute(kind, True, block_view, layout, raw_size,
                source, values, p.integers(query,qg), p.native_grid(source[count*LEAF:n]), qg, [norm] if norm else [])
            orders = [(ids, words) for ids,words,_ in outputs]
            geom = (grid,qg,tuple(map(int,maximum)))
            cold = info["best_global_eager_index_and_KV_B"]
            key_hash, value_hash = info["source_key_ID_sha256"], info["source_value_ID_sha256"]
        else:
            previous = p.global_eager
            try:
                p.global_eager = fetch
                count_only = SimpleNamespace(blocks=range(count))
                info, orders, geom = screen.cold(method,kind,count_only,None,spectrum,source,values,query,norm,
                                                  layer,n,kernel,False)
            finally:
                p.global_eager = previous
            cold = info["cold_source_index_B"]
            key_hash, value_hash = info["bought_K_ID_sha256"], info["retained_ID_union_sha256"]
        assert len(views) == 1 and spectrum.opens == int(method in ("chord","quadratic"))
        assert key_hash == p.digest_ids(sorted(source.fetched))
        assert value_hash == p.digest_ids(sorted(values.fetched))
        assert source.read_B == ROW*len(source.fetched) and values.read_B == ROW*len(values.fetched)
        costs = {**views[0]["sources"], "spectral_summary_B":spectrum.fetched, "value_norm_metadata_B":len(norm),
                 "original_K_B":source.read_B, "original_V_B":values.read_B,"external_tape_B":0}
        assert cold == sum(costs.values())
        if method != "fine_eager":
            legacy_ledger = dict(info["charged_sources"])
            assert legacy_ledger.pop("globally_packed_fine_index_B") == views[0]["cold_fine_B"]
            assert all(costs[k] == v for k,v in legacy_ledger.items())
        record = {"method":method,"criterion":kind,"status":"issued","sources":costs,"cold_B":cold,
                  "bought_K_ID_sha256":key_hash,"bought_V_ID_sha256":value_hash,
                  "cold_archive":views[0], "source_port_caches_B":source.read_B+values.read_B,
                  "max_K_gather_payload_B":source.max_gather_B,"max_V_gather_payload_B":values.max_gather_B}
        return record, info, orders, geom
    finally:
        source.io.close()
        values.io.close()


def dense_eager(info, orders, geom, source, native_values, query, kind):
    grid, qg, maximum = geom
    keys, q = p.integers(source,grid), p.integers(query,qg)
    assert int(np.abs(keys).max())*int(np.abs(q).sum(axis=1).max()) < 1<<63
    dots = keys @ q.T
    assert np.array_equal(dots.max(axis=0), maximum)
    lo, hi = p.ticket_bounds(p.Tickets(grid+qg), dots, maximum)
    audits = p.dense_audits(native_values,lo,hi)
    for h, (ids,words) in enumerate(orders):
        head = info["heads"][h]
        omitted = np.ones(len(keys), dtype=bool)
        omitted[ids] = False
        assert np.array_equal(p.issue(native_values,ids,lo[:,h]),words)
        actual = sum(map(int,hi[omitted,h]))
        assert actual <= head["sound_unopened_mass_upper_ticks"]
        assert sum(map(int,lo[ids,h])) == head["retained_weight_floor_ticks"]
        head["dense_actual_omitted_upper_ticks"] = actual
        head["dense_original_RMS_error_upper_times_1e8"] = p.audit_result(audits[h],words,kind)


def compare_decision(record, info, orders, old_call):
    method,kind = record["method"],record["criterion"]
    if method == "fine_eager":
        old = old_call["controls"][kind]["eager"]
        for key in ("initial_max_steps", "original_keys_after_max", "original_key_rows", "original_value_rows",
                    "original_K_B", "original_V_B", "value_norm_metadata_B", "source_key_ID_sha256",
                    "source_value_ID_sha256", "all_low_lines","bought_low_lines","heads"):
            assert info[key] == old[key], key
        heads = info["heads"]
    else:
        old = next(v for v in old_call["compact"] if (v["arm"],v["criterion"]) == (method,kind))
        for key in ("bought_K_ID_sha256","retained_ID_union_sha256","common_scratch","compact_private_scratch",
                    "bought_original_K_rows","bought_original_V_rows","head_results","initial_unopened_bounds_by_head",
                    "postdecision_original_K_words_in_ID_order_sha256","postdecision_original_V_words_in_ID_order_sha256",
                    "norm_common_divisor"):
            assert info[key] == old[key], key
        excluded = {"base_code_B","base_layout","base_wire_sha256","frozen_firstlevel_source_index_B"}
        for key in old["opening"].keys()-excluded:
            assert info["opening"][key] == old["opening"][key], key
        assert all(gate(h,kind) for h in info["head_results"])
        record["opening"] = info["opening"]
        record["initial_unopened_bounds_by_head"] = info["initial_unopened_bounds_by_head"]
        record["common_scratch"] = info["common_scratch"]
        record["compact_private_scratch"] = info["compact_private_scratch"]
        heads = info["head_results"]
    for h,(ids,words) in enumerate(orders):
        assert digest(words.tobytes()) == heads[h]["FP32_sha256"]
        name = "retained_order_sha256" if method == "fine_eager" else "retained_ID_order_sha256"
        assert p.digest_ids(ids) == heads[h][name]
    record["heads"] = heads
    record["all_paid_IDs_orders_integer_gates_dense_audits_and_output_words_match"] = True


def run(layer, output):
    source, source_sha = validate(OLD/"capture", MANIFEST, layer)
    old_path = OLD/"results"/f"receipt-{layer:02}.json"
    old = load_json(old_path)
    assert old["capture_layer_sha256"] == source_sha and old["manifest_sha256"] == MANIFEST
    independent = load_json(REVIEW/f"backing-{layer:02}.json")["fine_snapshots"]
    kernel = screen.Kernel()
    archive_dir = output/f"layer-{layer:02}"
    archive_dir.mkdir(parents=True, exist_ok=True)
    calls, events, published, memory = [], [], {}, {}
    stage = p.SealSource(source["key_words"])
    stream_sha = digest(b"")
    with tempfile.TemporaryDirectory(prefix="append-fine-") as temp:
        work = Path(temp)
        fine, side = FineWriter(work/"fine"), SideStores(work)
        for j, pos in enumerate(POSITIONS):
            n = pos+1
            count = (n-64)//LEAF
            while len(events) < count:
                i = len(events)
                sl = slice(i*LEAF,(i+1)*LEAF)
                prior = independent[i]
                sample = i+1 in (1,16,17,127)
                old_B = stage.read_B
                with allocation(sample, memory, f"original_K_fine_seal_and_encode_{i+1}"):
                    original = stage[sl]
                    block, grid = seal(original)
                    event = fine.append(block,grid,stage.read_B-old_B)
                with allocation(sample, memory, f"shared_block_spectrum_{i+1}"):
                    mean,radius = p.block_summary(original,block,16)
                event.update(side.append(i,source["value_words"][sl],mean,radius))
                for key in ("spectral_mean_sha256","spectral_radius_sha256","immutable_norm_packet_sha256"):
                    assert event[key] == prior[key]
                assert event["block_grid"] == prior["key_grid"] and event["prefix_grid"] == prior["cumulative_key_grid"]
                events.append(event)
                stream_sha = index_audit(fine, events, stream_sha, block)
                del block, original
            assert stage.read_B == count*LEAF*ROW and len(events) == count
            if count not in published:
                published[count] = historical_view(fine,count,independent[count-1],archive_dir,memory)
            # Observer fixtures expose only the causal native original rows through cold row ports.
            keys, values, query = source["key_words"][:n],source["value_words"][:n],source["query_words"][j]
            (work/"K").write_bytes(keys.tobytes())
            (work/"V").write_bytes(values.tobytes())
            norm_wire = side.norm.read_bytes()
            ssum = sha256(side.header.read_bytes())
            ssum.update(side.mean.read_bytes())
            ssum.update(side.radius.read_bytes())
            assert ssum.hexdigest() == old["calls"][j]["spectral_wire_sha256"]
            assert digest(norm_wire) == old["calls"][j]["norm_wire_sha256"]
            assert old["calls"][j]["position"] == pos
            out, completed = [], []
            for kind in KINDS:
                for method in (*ARMS,"fine_eager"):
                    try:
                        row, details, orders, geom = close_reader(method,kind,layer,n,query,fine,side,work,kernel)
                        assert row["cold_archive"]["stored_prefix_sha256"] == published[count]["stored_prefix_sha256"]
                        completed.append((row,details,orders,geom))
                    except Exception as exc:
                        row = {"method":method,"criterion":kind,"status":"failure","exception":type(exc).__name__,
                               "detail":str(exc),"traceback":traceback.format_exception(exc)}
                    out.append(row)
            # Both heads of every cold decision have already issued before these observers see the capture arrays.
            compacts = [x for x in completed if x[0]["method"] != "fine_eager"]
            audited_together = False
            if compacts:
                try:
                    geometry = compacts[0][3]
                    assert all(x[3] == geometry for x in compacts)
                    screen.observe(keys,values,query,geometry,[(x[1],x[2]) for x in compacts],norm_wire,count*LEAF)
                    audited_together = True
                except Exception:
                    pass
            for row,info,orders,geom in completed:
                try:
                    if row["method"] == "fine_eager":
                        dense_eager(info,orders,geom,keys,values,query,row["criterion"])
                    elif not audited_together:
                        screen.observe(keys,values,query,geom,[(info,orders)],norm_wire,count*LEAF)
                    compare_decision(row,info,orders,old["calls"][j])
                except Exception as exc:
                    row.update({"status":"failure","exception":type(exc).__name__,"detail":str(exc),
                                "traceback":traceback.format_exception(exc)})
            calls.append({"position":pos,"rows":n,"eligible_count":count,"decisions":out})
            fails = sum(r["status"] != "issued" for r in out)
            print(f"layer {layer:02}, position {pos}, 8 cold decisions, {fails} failures",flush=True)
        shutil.copyfile(fine.body,archive_dir/"frames.bin")
        writer = {"layer":layer,"capture_layer_sha256":source_sha,"initial_fine_descriptor_B":fine.initial_B,
                  "initial_spectral_descriptor_B":side.initial_B,"sealed_original_K_B":stage.read_B,
                  "all_seal_prefixes_checked":len(events),"events":events,"queried_views":published}
    save(output/f"writer-{layer:02}.json",writer)
    save(output/f"receipt-{layer:02}.json",{"layer":layer,"capture_manifest_sha256":MANIFEST,
         "historical_decisions_sha256":file_sha(old_path),"writer_sha256":file_sha(output/f"writer-{layer:02}.json"),
         "calls":calls})
    save(output/f"allocations-{layer:02}.json",memory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--layer", type=int, choices=(0,13,27), required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    run(args.layer,args.output)
