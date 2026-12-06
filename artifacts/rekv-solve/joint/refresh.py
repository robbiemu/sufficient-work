"""Price exact stale-mask ranking and lazy merges on the frozen joint K/V panel."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import heapq
import json
from pathlib import Path
import sys

import numpy as np

import joint_freeze as source

ID = 2
SCORE = 8
WINNER = 1
RECORD = ID + SCORE
STOP_STATE = 6 * (128 + 5) * 8
RAW_PAGE = 16384
APPEND = 512
OUTPUT = 6 * 128 * 2


def heads(active):
    return np.flatnonzero(active)


def page_scores(a, b, ids, active, yt, z):
    h = heads(active)
    s = (a[np.ix_(h, ids)] + yt[h, None] * b[np.ix_(h, ids)]) / z[h, None]
    best = s.argmax(axis=0)
    return s[best, np.arange(len(ids))], h[best]


def sorted_ids(ids, score):
    return ids[np.lexsort((ids, -score))]


def sorted_traffic(n):
    return 2 * RECORD * n * max(0, (int(n) - 1).bit_length()) if n else 0


def packed_mask(active):
    return int(sum(1 << int(h) for h in heads(active)))


class Tape:
    def __init__(self, a, b, variant, stats):
        self.a, self.b = a, b
        self.variant = variant
        self.stats = stats
        self.live = np.ones(a.shape[1], dtype=bool)
        self.holes = False
        self.scores = np.empty(a.shape[1], dtype=float)
        self.winner = np.empty(a.shape[1], dtype=np.uint8)
        self.streams = []
        self.active = None

    def rank(self, ids, active, yt, z, refresh):
        n = len(ids)
        if refresh:
            self.stats["rank_id_read_bytes"] += ID * n
        self.stats["rank_coeff_bytes"] += 8 * len(heads(active)) * n
        self.stats["rank_record_write_bytes"] += RECORD * n
        self.stats["sort_access_bytes"] += sorted_traffic(n)
        self.stats["rank_id_write_bytes"] += ID * n
        score, winner = page_scores(self.a, self.b, ids, active, yt, z)
        self.scores[ids] = score
        self.winner[ids] = winner
        if self.variant != "full":
            self.stats["score_winner_write_bytes"] += (SCORE + WINNER) * n
        return sorted_ids(ids, score)

    def initialize(self, p, active, yt, z, needs_restore):
        ids = np.arange(p, dtype=int)
        self.streams = [self.rank(ids, active, yt, z, False)] if active.any() else [ids]
        self.active = active.copy()
        if needs_restore and active.any():
            self.stats["restore_backup_write_bytes"] += ID * p
        return self.streams[0].copy()

    def current_ids(self):
        parts = self.streams
        if self.holes:
            parts = [ids[self.live[ids]] for ids in parts]
        return np.concatenate(parts) if parts else np.empty(0, dtype=int)

    def current_order(self):
        # Audit only. Charge the shipping path in pick(), rank() and retire().
        ids = self.current_ids()
        if len(self.streams) <= 1:
            return ids
        return sorted_ids(ids, self.scores[ids])

    def restore(self, original, active):
        keep = original[self.live[original]]
        self.stats["restore_index_bytes"] += (ID + 1) * len(original) + ID * len(keep)
        self.streams = [keep]
        self.active = None
        self.holes = False

    def retire(self, active, yt, z):
        if (self.variant == "full" or self.active is None or
                (active & ~self.active).any()):
            if self.holes:
                self.stats["tombstone_scan_bytes"] += sum((ID + 1) * len(x) for x in self.streams)
            ids = self.current_ids()
            reason = "reactivation" if self.active is not None and (active & ~self.active).any() else "refresh"
            self.stats[f"{reason}_full"] += 1
            self.streams = [self.rank(ids, active, yt, z, True)]
            invalidated = len(ids)
        else:
            kept, invalid = [], []
            for stream in self.streams:
                n = len(stream)
                self.stats["winner_scan_bytes"] += ID * n
                ids = stream
                if self.holes:
                    self.stats["tombstone_scan_bytes"] += n
                    ids = ids[self.live[ids]]
                self.stats["winner_scan_bytes"] += WINNER * len(ids)
                unaffected = active[self.winner[ids]]
                if unchanged := ids[unaffected].size:
                    kept.append(ids[unaffected])
                    if unchanged != n:
                        self.stats["unchanged_id_write_bytes"] += ID * int(unchanged)
                if np.any(~unaffected):
                    invalid.append(ids[~unaffected])
                    self.stats["changed_id_write_bytes"] += ID * int((~unaffected).sum())
            invalidated = sum(len(x) for x in invalid)
            if invalid:
                kept.append(self.rank(np.concatenate(invalid), active, yt, z, True))
            self.stats["retirements"] += 1
            self.stats["retirement_pages"] += sum(len(x) for x in kept)
            self.stats["invalidated"] += invalidated
            self.streams = kept
            if self.variant == "eager" and len(self.streams) > 1:
                n = sum(len(x) for x in self.streams)
                merged, _ = self.merge_prefix(n, "merge")
                self.stats["merge_output_bytes"] += ID * n
                self.streams = [merged]
        self.holes = False
        self.active = active.copy()
        return invalidated

    def merge_prefix(self, take, ledger, score_cache=None):
        # Up to seven stream fronts remain resident. Every refilled front reads its record.
        score_cache = self.scores if score_cache is None else score_cache
        where = [0] * len(self.streams)
        frontier = []
        out = []
        def refill(j):
            stream = self.streams[j]
            while where[j] < len(stream):
                page = int(stream[where[j]])
                self.stats[f"{ledger}_id_bytes"] += ID
                if self.holes:
                    self.stats[f"{ledger}_live_bytes"] += 1
                    if not self.live[page]:
                        where[j] += 1
                        continue
                self.stats[f"{ledger}_score_bytes"] += SCORE
                heapq.heappush(frontier, (-float(score_cache[page]), page, j))
                return
        for j in range(len(self.streams)):
            refill(j)
        for _ in range(take):
            _, page, j = heapq.heappop(frontier)
            out.append(page)
            where[j] += 1
            refill(j)
        return np.array(out, dtype=int), where

    def pick(self, take):
        if len(self.streams) == 1 and not self.holes:
            chosen = self.streams[0][:take]
            self.streams = [self.streams[0][take:]]
            self.stats["pick_id_bytes"] += ID * take
        else:
            chosen, positions = self.merge_prefix(take, "pick")
            self.streams = [s[i:] for s, i in zip(self.streams, positions) if i < len(s)]
        return chosen

    def commit(self, picked):
        assert self.live[picked].all() and len(np.unique(picked)) == len(picked)
        self.live[picked] = False
        self.stats["live_flag_write_bytes"] += len(picked)

    def repair(self, take, actual, yt, z):
        """Get the top next batch while preserving the virtual suffix order."""
        if self.active is None:
            return None
        if (actual & ~self.active).any():
            # Upper keys are unavailable for additions. A surviving old winner
            # only competes with the added heads. Without one, score all live heads.
            if self.holes:
                self.stats["repair_live_bytes"] += sum(len(x) for x in self.streams)
            ids = self.current_ids()
            added = actual & ~self.active
            self.stats["repair_id_bytes"] += ID * len(ids)
            self.stats["repair_winner_bytes"] += WINNER * len(ids)
            self.stats["repair_added_head_events"] += 1
            self.stats["repair_candidate_events"] += len(ids)
            self.stats["repair_working_records"] += take
            best = []
            for k in range(0, len(ids), 32):
                block = ids[k:k+32]
                valid = actual[self.winner[block]]
                score = np.empty(len(block))
                if valid.any():
                    keep = block[valid]
                    self.stats["repair_score_bytes"] += SCORE * len(keep)
                    self.stats["repair_coeff_bytes"] += 8 * len(heads(added)) * len(keep)
                    av, _ = page_scores(self.a,self.b,keep,added,yt,z)
                    score[valid] = np.maximum(self.scores[keep], av)
                if (~valid).any():
                    other = block[~valid]
                    self.stats["repair_coeff_bytes"] += 8 * len(heads(actual)) * len(other)
                    score[~valid], _ = page_scores(self.a,self.b,other,actual,yt,z)
                for value, page in zip(score, block):
                    key = (value, -int(page))
                    if len(best)<take:
                        heapq.heappush(best,key)
                    elif key>best[0]:
                        heapq.heapreplace(best,key)
            return np.array([-item[1] for item in sorted(best,reverse=True)],dtype=int)

        # Current stale virtual scores are upper bounds after a pure retirement.
        # Advance virtual streams until the next upper key cannot beat kth actual.
        where = [0] * len(self.streams)
        frontier, best = [], []
        def refill(j):
            s = self.streams[j]
            while where[j] < len(s):
                page = int(s[where[j]])
                self.stats["repair_id_bytes"] += ID
                if self.holes:
                    self.stats["repair_live_bytes"] += 1
                    if not self.live[page]:
                        where[j] += 1
                        continue
                self.stats["repair_score_bytes"] += SCORE
                heapq.heappush(frontier, (-float(self.scores[page]), page, j))
                return
        for j in range(len(self.streams)):
            refill(j)
        while frontier:
            envelope, page, j = frontier[0]
            if len(best) == take and (-envelope, -page) <= best[0]:
                break
            heapq.heappop(frontier)
            self.stats["repair_winner_bytes"] += WINNER
            score = -envelope
            if not actual[self.winner[page]]:
                self.stats["repair_coeff_bytes"] += 8 * len(heads(actual))
                score = float(page_scores(self.a, self.b, np.array([page]), actual, yt, z)[0][0])
            key = (score, -page)
            if len(best) < take:
                heapq.heappush(best, key)
            elif key > best[0]:
                heapq.heapreplace(best, key)
            self.stats["repair_candidate_events"] += 1
            where[j] += 1
            refill(j)
        ids = np.array([-item[1] for item in sorted(best, reverse=True)], dtype=int)
        assert len(ids) == take
        return ids


def virtual(st, base, v, u):
    return source.issue((base[0],base[1],st[2],st[3],base[4],base[5]),v,u)


def mode_info(label):
    if label in ("once", "once2", "fixed"):
        return "full", label, 0
    variant, route = label.split("/")
    repairs = 0
    if route.startswith(("repair", "dry")):
        repairs = int(route[-1])
        route = "vsr3"
    return variant, route, repairs


def run(data, row, kb, vb, mode, gr, detailed=False):
    p,v,u,base,a,b,opened,target=data
    variant, route, max_repairs = mode_info(mode)
    stats = Counter()
    tape = Tape(a,b,variant,stats)
    st = base
    _,yt0,_,h0=source.issue(st,v,u)
    restore = route.startswith(("vr","vsr"))
    y_initial = source.round_bf16(base[1]/base[0][:,None])
    initial_rounding = source.norm(base[1]-base[0][:,None]*y_initial)/(v*base[0])
    original = tape.initialize(p,h0,yt0,base[0],restore)
    initial_rank = sha256(original.astype("<u2").tobytes()).hexdigest()
    rank_active = h0.copy()
    opened_ids = []
    refresh=steps=restored=fallback=opened_count=0
    repairs=0
    pending=None
    history=[]
    masks=[]
    plan_trace=sha256()
    full_trace=sha256()
    actual_trace=sha256()
    if route.startswith("once") and h0.any():
        virtual_state=base
        reserve=.002 if route=="once2" else .0
        for j in range(gr):
            end=((j+1)*p+gr-1)//gr
            ids=original[opened_count:end]
            stats["once_decision_coeff_bytes"] += 48*len(ids)
            stats["once_decision_id_bytes"] += ID*len(ids)
            z,n,au,bu,e,d=virtual_state
            virtual_state=(z,n,source.up(au-source.positive_sum_bounds(a[:,ids])[0]),
                           source.up(bu-source.positive_sum_bounds(b[:,ids])[0]),e,d)
            opened_count=end
            if virtual(virtual_state,base,v,u)[2].max()<=.05-reserve:
                break
        ids=original[:opened_count]
        st=opened(ids,st)
        steps += 1
        opened_ids.extend(ids)
        stats["pick_id_bytes"] += ID*len(ids)
        if source.issue(st,v,u)[3].any():
            fallback=p-opened_count
            ids=original[opened_count:]
            st=opened(ids,st)
            opened_ids.extend(ids)
            opened_count=p
            steps+=1
            stats["pick_id_bytes"] += ID*len(ids)
    elif h0.any():
        for j in range(gr):
            y,yt,pr,actual=source.issue(st,v,u)
            stats["stop_checks"] += 1
            actual_trace.update(bytes((packed_mask(actual),)))
            if not actual.any():
                break
            chosen=actual
            z=st[0]
            if route.startswith("mask") or max_repairs:
                yt,z=yt0,base[0]
            if route.startswith("v"):
                _,yt,pr,chosen=virtual(st,base,v,u)
                stats["virtual_checks"] += 1
                z=base[0]
                if route.startswith("vs"):
                    chosen=pr>.049
                if route.startswith("vhi"):
                    chosen=pr>.0505
                if route.startswith("vno"):
                    chosen=pr-initial_rounding>.05
                if not chosen.any():
                    if restore and not restored:
                        tape.restore(original,h0)
                        restored=1
                        pending=None
                        rank_active=h0.copy()
                    chosen=h0
            if j and route!="fixed" and refresh<int(route[-1]) and (chosen!=rank_active).any():
                if (variant=="prefix" and refresh+1==int(route[-1]) and
                        tape.active is not None and not (chosen&~tape.active).any()):
                    pending=chosen.copy()
                    stats["deferred_prefix_refreshes"] += 1
                    if detailed:
                        history.append(dict(at=opened_count,rank_mask=packed_mask(chosen),prefix=True))
                else:
                    pending=None
                    invalidated=tape.retire(chosen,yt,z)
                    if detailed:
                        history.append(dict(at=opened_count,rank_mask=packed_mask(chosen),
                                            invalidated=int(invalidated), remaining=p-opened_count))
                    expected=source.order_score(tape.current_ids(),chosen,yt,z,a,b)
                    assert np.array_equal(tape.current_order(), expected)
                refresh+=1
                rank_active=chosen.copy()
            triple = bytes((packed_mask(actual),packed_mask(chosen),packed_mask(rank_active)))
            plan_trace.update(triple)
            if detailed:
                masks.append([opened_count,*triple])
            end=((j+1)*p+gr-1)//gr
            take=end-opened_count
            picked=None
            want=actual
            if "/dry" in mode:
                want=(pr>.0505) if "/dryhi" in mode else (pr-initial_rounding>.05)
            if (max_repairs and repairs<max_repairs and want.any() and (want!=chosen).any() and
                    tape.active is not None and (want!=tape.active).any()):
                picked=tape.repair(take,want,yt0,base[0])
                ids=tape.current_ids()
                expected=source.order_score(ids,want,yt0,base[0],a,b)[:take]
                assert picked is not None and np.array_equal(expected,picked)
                repairs+=1
                if detailed:
                    history.append(dict(at=opened_count,repair=True,actual_mask=packed_mask(actual),
                                        virtual_mask=packed_mask(chosen),picked=picked.tolist()))
                tape.holes=True
            if picked is None and pending is not None:
                picked=tape.repair(take,pending,yt0,base[0])
                expected=source.order_score(tape.current_ids(),pending,yt0,base[0],a,b)[:take]
                assert np.array_equal(expected,picked)
                tape.holes=True
            if picked is None:
                picked=tape.pick(take)
            assert len(picked)==take
            tape.commit(picked)
            stats["picked_id_handoff_bytes"] += ID*take
            full_trace.update(take.to_bytes(2,"little"))
            full_trace.update(picked.astype("<u2").tobytes())
            st=opened(picked,st)
            opened_ids.extend(picked)
            opened_count=end
            steps+=1
    y,yt,pr,h=source.issue(st,v,u)
    stats["stop_checks"] += 1
    assert not h.any()
    observed=float(max(source.norm(y-target))/v)
    assert observed<=pr.max()
    opening=np.array(opened_ids,dtype="<u2")
    assert len(opening)==opened_count and len(np.unique(opening))==opened_count
    stats["sidecar_bytes"] = (512*(kb+vb)+1408)*p
    stats["raw_tail_bytes"] = row["dense"]-RAW_PAGE*p
    stats["coeff_initial_write_bytes"] = 48*p
    stats["coeff_remove_bytes"] = 48*opened_count
    stats["exact_open_bytes"] = RAW_PAGE*opened_count
    stats["append_bytes"] = APPEND
    stats["stop_output_bytes"] = OUTPUT
    resident=sum(stats[k] for k in stats if k.endswith("_bytes"))
    # Resident issue touches the six scalars/totals and 6-by-128 numerator.
    # Model a spill as a state read at each checked stop and read/write per open;
    # retain the upstream coarse spill comparison separately from exact selection.
    spill_stop=STOP_STATE*stats["stop_checks"]
    spill_open=2*STOP_STATE*steps
    spill_proxy=16384*((p+31)//32)
    new_seal=RAW_PAGE+512*(kb+vb)+1408 if row["dense"]//512%32==0 else 0
    seal_average=(RAW_PAGE+512*(kb+vb)+1408)//32
    result=dict(opens=opened_count,refresh=refresh,steps=steps,restored=restored,
                completion=fallback,repairs=repairs,error=observed,bound=float(pr.max()),
                resident=resident,sealing=resident+new_seal,amortized=resident+seal_average,
                spill=resident+spill_stop+spill_open+spill_proxy+seal_average,
                spill_stop=spill_stop,spill_open=spill_open,spill_proxy=spill_proxy,
                slots=p,retained_selector=(2+(9 if variant!="full" else 0)+1+
                                             (2 if restore else 0))*p,
                ledger=dict(stats),initial_order_sha=initial_rank,
                open_set_sha=sha256(np.sort(opening).tobytes()).hexdigest(),
                open_order_sha=sha256(opening.tobytes()).hexdigest(),
                batch_sha=full_trace.hexdigest(),masks_sha=plan_trace.hexdigest(),
                actual_masks_sha=actual_trace.hexdigest(),
                bf16_sha=sha256((y.astype(np.float32).view(np.uint32)>>16).astype("<u2").tobytes()).hexdigest())
    if detailed:
        result["events"]=history
        result["mask_history"]=masks
    return result,y


def validate(row,data,kb,vb,gr,results,outputs):
    for label,item in results.items():
        variant,route,repairs=mode_info(label)
        if repairs:
            continue
        full_label=f"full/{route}" if "/" in label else route
        if variant!="full":
            full=results[full_label]
            for k in ("opens","refresh","steps","restored","completion","initial_order_sha",
                      "open_set_sha","open_order_sha","batch_sha","masks_sha","actual_masks_sha","bf16_sha","bound"):
                assert full[k]==item[k], (row["id"],k,label)
            assert np.array_equal(outputs[full_label],outputs[label])
        elif not route.startswith(("vhi", "vno")):
            original,point=source.run(data,row,kb,vb,route,gr)
            for k in ("opens","refresh","steps","restored","completion","bound","error"):
                assert original[k]==item[k],(row["id"],k,label)
            assert original["ids"]==item["open_set_sha"] and np.array_equal(point,outputs[label])


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("captures")
    ap.add_argument("--holdout",action="store_true")
    ap.add_argument("--kb",type=int,default=8)
    ap.add_argument("--vb",type=int,default=4)
    ap.add_argument("--gr",type=int,default=32)
    ap.add_argument("--i",type=int,default=-1)
    ap.add_argument("--audit",action="store_true")
    ap.add_argument("--limit",type=int,default=96)
    ap.add_argument("--modes",nargs="+")
    args=ap.parse_args()
    kb,vb,gr=args.kb,args.vb,args.gr
    assert (kb,vb,gr) in ((8,4,32),(7,4,128))
    modes=args.modes or ("fixed","once","once2","full/a3","full/mask3","eager/mask3","stream/mask3",
                          "full/v3","stream/v3","full/vr3","eager/vr3","stream/vr3",
                          "full/vsr3","stream/vsr3","full/vr6","stream/vr6",
                          "stream/repair1","stream/repair3")
    count=0
    for row,q,k,v,n in source.jobs(args.captures,args.holdout,args.i):
        i=row["i"]
        if args.i>=0 and args.i!=i:
            continue
        if args.i>=0 or i%4==0:
            hdr=source.seal(k,v,n,kb,vb)
        data=source.score(q,k,v,n,hdr,kb,vb)
        pol,ys={},{}
        for m in modes:
            pol[m],ys[m]=run(data,row,kb,vb,m,gr,args.i>=0)
        validate(row,data,kb,vb,gr,pol,ys)
        if args.audit:
            from kv_cert_reference import dense_reference_bounds,reference_error_bounds
            ref=dense_reference_bounds(q,k,v)
            for m, rec in pol.items():
                err=float(reference_error_bounds(ys[m],ref)[1].max())
                assert err<=rec["bound"]
                rec["reference_upper"]=err
        row.update(format=[kb,vb,gr],dense_append_stop=row["dense"]+APPEND+OUTPUT,
                   packed_append_stop=min(row["packed_fixed"],row["packed_first"])+APPEND+OUTPUT,
                   policy=pol)
        print(json.dumps(row,separators=(",",":")),flush=True)
        count+=1
        if count>=args.limit:
            break


if __name__=="__main__":
    main()
