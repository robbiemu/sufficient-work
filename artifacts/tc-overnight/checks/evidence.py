"""Check local research input digests and independent review transcripts offline."""
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]
REVIEWS = ROOT/"reviews"
LOCAL_INPUTS = {"chunks","four","gradient","layers","measurement","pilot-lean",
                "price-tree","rank","rates","standalone"}


def manifest_base(f):
    directory = f.parent.name
    if f.name=="SHA256SUMS":
        return ROOT if directory in ("direction-cap","minimax","normalized") else f.parent
    if directory in LOCAL_INPUTS:
        return ROOT
    if directory in ("planes","spectra"):
        return ROOT/"shared/theory"
    return PROJECT


def material(f,name):
    p = manifest_base(f)/name
    if (Path(name).is_absolute() or not p.resolve().is_relative_to(PROJECT)
            or p.is_symlink() or not p.is_file()):
        raise ValueError("invalid evidence path "+str(f)+": "+name)
    if f==REVIEWS/"gradient/initial.sha256" and name=="t/night_direction.py":
        src = p.read_text()
        return (src[:src.index("def aggregate(")]+(f.parent/"initial-aggregate.txt").read_text()
                +"\n\n"+src[src.index("def recover("):]).encode()
    return p.read_bytes()


def manifests():
    files = sorted(f for d in (REVIEWS,ROOT/"c4") for f in d.rglob("*") if f.is_file()
                   and (f.name.endswith(".sha256") or "SUMS" in f.name))
    count = 0
    for f in files:
        for line in f.read_text().splitlines():
            if not line.strip():
                continue
            m = re.fullmatch(r"([0-9a-f]{64})\s+\*?(.+)",line)
            if not m or sha256(material(f,m[2])).hexdigest()!=m[1]:
                raise ValueError("review evidence mismatch "+str(f)+": "+line)
            count += 1
    print("review and C4 manifests",len(files),"entries",count,flush=True)


def commands():
    for p in sorted(REVIEWS.glob("*/check.py")):
        folder = p.parent
        name = folder.name
        if p.with_suffix(".txt").exists():
            yield p,[],p.with_suffix(".txt"),ROOT if name in {"pilot-lean","rates"} else PROJECT
    for key,names in {
        "axes":"verify", "circles":"verify", "coupling":"audit", "gaussian":"independent",
        "minimax":"small", "mixture":"audit", "normalized":"check_query",
        "price-tree":"boundaries", "rank":"audit boundaries hinge recheck scales",
        "rays":"verify", "signal":"differentiate geometry regimes", "unequal":"check_review",
        "vector":"audit"
    }.items():
        for name in names.split():
            p = REVIEWS/key/(name+".py")
            yield p,[],p.with_suffix(".txt"),ROOT if key in {"mixture","price-tree","normalized"} else PROJECT
    for key,script,args,dst in (
        ("layers","verify",[str(ROOT)],"transcript.txt"),
        ("trace","check_review",[str(ROOT/"t/theory/trace_alignment.py")],"check_review.txt"),
        ("principal","replay",[str(ROOT/"shared/theory")],"replay.txt"),
        ("price-tree","check",[],"expected.txt"),
        ("census","check",[],"check.json"),
        ("cyclic","audit",[str(ROOT/"shared/cyclic")],"audit.txt"),
        ("pareto","audit",[str(ROOT/"shared/lean")],"audit.txt"),
        ("gauge-frontier","check_gauge_frontier",[],"expected.txt"),
        ("quant","check",["pinned"],"stdout"),
        ("measurement","check",["."],"stdout"),
        ("chunks","check",["."],"stdout"),
        ("gradient","replay",[".","t/development-slabs.json"],"replay.out"),
        ("gradient","panel",["t/panels/development-00.json"],"panel.out"),
        ("gradient","toy",[],"toy.out"),
        *((("standalone",name,["."],name+".out") for name in ("costs","endpoints","policies"))),
    ):
        p = REVIEWS/key/(script+".py")
        yield p,args,p.parent/dst,p.parent if key=="quant" else ROOT
    slot = REVIEWS/"slot-count/check.py"
    yield slot,["--compare"],slot.with_suffix(".txt"),PROJECT
    for name in ("replay_record","replay_any_books","independent/check"):
        p = ROOT/"c4"/(name+".py")
        yield p,[],p.with_suffix(".txt"),p.parent


def run():
    failures = []
    checked = 0
    for script,args,expected,work in commands():
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join([str(ROOT/t) for t in ("t","shared","checks")]
                                            +[env.get("PYTHONPATH","")])
        label = str(script.relative_to(ROOT))
        result = subprocess.run([sys.executable,"-B",str(script),*args],cwd=work,env=env,
                                stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if label=="reviews/cut-order/check.py":
            result.stdout = subprocess.check_output([sys.executable,"-B",str(ROOT/"t/theory/test_cut_order.py")],
                                                     cwd=work,env=env)+result.stdout
        if result.returncode or not expected.is_file() or result.stdout!=expected.read_bytes():
            failures.append(label)
            print("difference",label,result.returncode,expected.name,flush=True)
            if result.returncode:
                print(result.stderr.decode(errors="replace")[-420:],flush=True)
            else:
                want = expected.read_bytes().splitlines() if expected.is_file() else []
                got = result.stdout.splitlines()
                print(len(want),len(got),next((j for j,(x,y) in enumerate(zip(want,got)) if x!=y),None),flush=True)
        else:
            checked += 1
            print("verified",label,flush=True)
    four = REVIEWS/"four"
    got = subprocess.run(["bash",str(four/"replay.sh")],cwd=ROOT,stdout=subprocess.PIPE)
    if got.returncode or got.stdout!=(four/"stdout").read_bytes():
        failures.append("reviews/four/replay.sh")
    else:
        checked += 1
        print("verified reviews/four/replay.sh",flush=True)
    if failures:
        raise RuntimeError("failed independent replays "+", ".join(failures))
    print("independent and C4 transcripts",checked,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    manifests()
    if "--transcripts" in sys.argv[1:]:
        run()
