"""Read the sanitized logs and allocate every completed wrapper to one bill."""
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import json
import re

from inputs import HERE, read

TAGS = {"q":"qwen","p":"pythia","l":"qwen7"}
CAPTURES = {"qprior01":("qwen","prior"),"qrefresh01":("qwen","refresh"),
            "pprior01":("pythia","prior"),"prefresh01":("pythia","refresh"),
            "pinnedprior1":("qwen7","prior"),"pinnedrefresh1":("qwen7","refresh")}
DEADLINE = int(datetime(2026,12,28,12,tzinfo=timezone.utc).timestamp()) * 10**9


def category(name):
    """One and only one category. Suffixes on resumed jobs are charged too."""
    for tag, (model, pop) in CAPTURES.items():
        if name.startswith(tag):
            return model, "capture", pop, ""
    row = re.fullmatch(r"([qpl])([aos])([pr])([dh])[0-9]+[a-z]*",name)
    if row:
        model, mode, pop, stage = row.groups()
        return (TAGS[model], dict(a="previous",o="oracle",s="trial")[mode],
                "prior" if pop=="p" else "refresh","dev" if stage=="d" else "hold")
    row = re.fullmatch(r"([qpl])(odev|pilot)[0-9]+[a-z]*",name)
    if row:
        model, mode = row.groups()
        return TAGS[model], "oracle" if mode=="odev" else mode, "prior", "dev"
    if re.fullmatch(r"lwcheck[0-9]+",name):
        return "qwen7","width_check","",""
    if re.fullmatch(r"lwrun[0-9]+",name):
        return "qwen7","width","refresh","hold"
    row = re.fullmatch(r"([qpl])menu[0-9]+", name)
    if row:
        return TAGS[row.group(1)], "menu", "refresh", "hold"
    if name.startswith("fbuild"):
        return "common","paired_build","",""
    if name.startswith(("fdevq","fdevp","lfdev")):
        key = name[4] if name[0]=="f" else "l"
        return TAGS[key],"paired","refresh","dev"
    if name.startswith(("wheels","libraries","inputs")):
        return "common","preparation","",""
    if name.startswith(("build","toy")):
        return "common","build","",""
    if name.startswith("largeinputs"):
        return "qwen7","preparation","",""
    if name.startswith(("pinned","admission")):
        return "qwen7","replication","",""
    if name.startswith(("streamtest","large","overlap","advise")):
        return "qwen7","diagnosis","",""
    raise ValueError(name)


def check_log(row, last, deadline=DEADLINE):
    a, b = row["start_ns"], row["end_ns"]
    assert last < a < b < deadline and b-a == row["elapsed_ns"]
    assert row["checks"] and row["code"] in (0,1,75,124,137,143)
    samples = []
    for check in row["checks"]:
        sec = datetime.fromisoformat(check["utc"]).timestamp()
        assert a//10**9 <= sec <= b//10**9
        samples.append(sec)
        if check["pass"]:
            assert check["available_kib"] >= 20971520 and check["gpu_pct"] < 15
            assert check["load1"] < 4 and check["full_avg10"] == "0.00"
        else:
            assert check is row["checks"][-1] and row["code"] == 75
    assert samples == sorted(samples)
    return b


class Ledger:
    def __init__(self, path=HERE/"worker.json", *, fresh_stop_utc=None):
        self.rows, _ = read(path)
        # Only a later, separate reproduction can supply its own stop. This is
        # offline verification. The worker and every cumulative limit are unchanged.
        deadline = DEADLINE
        if fresh_stop_utc is not None:
            if (path.resolve().is_relative_to(HERE) or not self.rows or
                    self.rows[0]["start_ns"] < DEADLINE):
                raise ValueError("A fresh stop requires a separate log starting after the archived study")
            if type(fresh_stop_utc) is not int or fresh_stop_utc <= 0:
                raise ValueError("Expected the fresh run's stop in Unix seconds")
            deadline = fresh_stop_utc * 10**9
        self.names, self.totals, self.stopped = set(), Counter(), Counter()
        self.cutoff, last = None, 0
        for job in self.rows:
            last = check_log(job,last,deadline)
            name = job["name"]
            assert name not in self.names
            self.names.add(name)
            model, role, pop, stage = category(name)
            k = (model,role,pop,stage)
            self.totals[k] += job["elapsed_ns"]
            if job["code"]:
                self.stopped[k] += job["elapsed_ns"]
            if model == "qwen7" and self.cutoff is None and self.get("qwen7") >= 12600*10**9:
                self.cutoff = name
        self.large = self.get("qwen7")
        self.small = sum(self.totals.values()) - self.large
        assert self.small <= 7200*10**9 and self.large <= 34200*10**9
        self.width = self.get("qwen7","width_check")+self.get("qwen7","width")
        assert self.width <= 7800*10**9
        self.menu = self.get(role="menu")
        assert self.get("qwen7", "menu") <= 7800*10**9
        assert self.menu - self.get("qwen7", "menu") <= 2400*10**9
        if self.menu:
            roles = [category(r["name"])[1] for r in self.rows]
            assert "width" in roles
            last_width = max(j for j, k in enumerate(roles) if k == "width")
            assert last_width < roles.index("menu") and self.rows[last_width]["code"] == 0
        if self.width:
            events = [category(row["name"])[1] for row in self.rows]
            assert "trial" in events and max(i for i,v in enumerate(events) if v=="trial") < events.index("width_check")
            if "width" in events:
                j = events.index("width")
                assert any(events[i]=="width_check" and r["code"]==0 for i,r in enumerate(self.rows[:j]))

    def get(self, model=None, role=None, split=None, stage=None, stopped=False):
        return sum(v for key,v in (self.stopped if stopped else self.totals).items()
                   if all(a is None or a==b for a,b in zip((model,role,split,stage),key)))

    def completions(self,root,expected,kind="trial"):
        """Match each completed comparison layer to one wrapper, including retries."""
        from replay import path
        assert kind in ("trial","width","menu")
        remaining = set(expected)
        before, used = Counter(), 0
        for job in self.rows:
            m, role, split, stage = category(job["name"])
            prior = used
            if m == "qwen7":
                used += job["elapsed_ns"]
            if role != kind:
                continue
            last = 0
            for entry in job.get("clocks",[]):
                verb, model, pop, *fields = entry.split()
                assert (verb,model,pop)==("paired",m,split)
                i, elapsed, peak, write, size, finish, resumed = map(int,fields)
                key = (m,split,stage,i)
                assert key in remaining, key
                remaining.remove(key)
                p = path(root,kind,m,i,split)
                record = read(p)[0]
                assert (elapsed,peak,size,resumed)==(record["elapsed_ns"],record["peak_kib"],
                                                     p.stat().st_size,record["resumed"])
                start = record["started_unix_ns"]
                assert job["start_ns"] < start and start + finish <= job["end_ns"]
                assert min(elapsed,write)>0 and finish >= last + elapsed + write
                last = finish
                if m=="qwen7" and prior + (start-job["start_ns"]) + finish <= 12600*10**9:
                    before[split,stage] += 1
        assert not remaining, remaining
        return before

    def charges(self, panel):
        m, s, phase = panel.model, panel.split, panel.stage
        wrap = self.get(m, "trial", s, phase)
        assert wrap
        # Starting with local, authenticated model files. A full activation
        # capture is needed even for the comparison subset. Obtain old
        # budgets once for this subset. The archived 0.5B packets avoid the
        # previous forward. Charge it once anyway for the two-cohort bill.
        old = self.get(m, "previous", "prior", phase)
        forward = self.get(m, "capture", s)
        extra = self.get(m,"capture","prior") if m != "qwen" and s=="refresh" else 0
        assert old and forward
        # Common terms and the paired-run residual are reported separately.
        tail = panel.outside(wrap)
        primary = old + forward + extra + panel.shared
        return dict(wrapper=wrap, forward=forward, prior_forward=extra, previous=old,
                    primary=primary, remainder=tail, padded=primary+tail,
                    preparation=self.get("common","preparation")+self.get("common","build")+self.get(m,"preparation"),
                    diagnosis=self.get(m,"replication")+self.get(m,"diagnosis"))


def s(t):
    return f"{t/1e9:.3f}"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    log = Ledger()
    for k, v in sorted(log.totals.items()):
        print(" ".join(k), s(v), "stopped", s(log.stopped[k]))
    print("Small and common",s(log.small),"7B",s(log.large),"all",s(log.get()))
    print("The 7B meter reached 12,600 s during", log.cutoff or "no job")
