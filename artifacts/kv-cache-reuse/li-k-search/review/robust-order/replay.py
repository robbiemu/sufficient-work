"""Regenerate both versions' public receipts; run at the sufficient-work repository root."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
from shutil import copytree
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SUBJECT = HERE.parents[1] / "robust-order"
CASES = [(f,n) for f in ("cycle","noise","isotropic") for n in (4096,16384,65536)
         if f != "isotropic" or n == 4096]
BASE = "e0c0c0d72ff12721ba72744eae3bac4cd69611b0"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(manifest, root):
    table = {}
    for line in manifest.read_text().splitlines():
        expected, file = line.split(None, 1)
        assert digest(root/file) == expected, file
        table[file] = expected
    return table


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs",type=int,default=1)
    parser.add_argument("--results",type=Path,help="retain results and resume matching existing outputs")
    args = parser.parse_args()
    with TemporaryDirectory() as t:
        tmp = Path(t)
        results = args.results.resolve() if args.results else tmp/"results"
        original = tmp/"li-k-search"/"robust-order"
        # Append-only byte provenance: overlay only the pre-correction files.
        copytree(SUBJECT,original)
        copytree(HERE/"original",original,dirs_exist_ok=True)
        (original/"observe.py").unlink()
        (original.parent/"alternatives").symlink_to(SUBJECT.parent/"alternatives",target_is_directory=True)
        trees = {"original":original, "revised":SUBJECT}
        manifests = {name:check_manifest(p/"SHA256SUMS",p) for name,p in trees.items()}
        dependencies = {name:check_manifest(p/"dependencies.sha256",Path.cwd()) for name,p in trees.items()}
        assert set(manifests["original"]) | {"observe.py"} == set(manifests["revised"])
        for key in ("global_mean.py","check_receipts.py","design.md","reader.py","storage.py","proof.md"):
            assert manifests["original"][key] == manifests["revised"][key]
        tasks = []
        for name,tree in trees.items():
            tasks.append((name,tree,"edges.json","edge_checks.py",[]))
            tasks.extend((name,tree,f"{f}-{n}.json","panel.py",[f,str(n)]) for f,n in CASES)
        tasks.extend(("common",SUBJECT,f"mean-{f}-{n}.json","global_mean.py",[f,str(n)]) for f,n in CASES)
        tasks.append(("common",SUBJECT,"summary.json","check_receipts.py",[]))
        for name in (*trees, "common"):
            (results/name).mkdir(parents=True,exist_ok=True)

        def run(task):
            name,tree,output,script,params = task
            destination = results/name/output
            versions = trees.keys() if name == "common" else (name,)
            hashes = {manifests[v]["receipts/"+output] for v in versions}
            assert len(hashes)==1
            expected, = hashes
            if not destination.exists() or digest(destination)!=expected:
                command = [sys.executable,"-B",str(tree/script),*params]
                env = dict(os.environ,OPENBLAS_NUM_THREADS="1")
                if params:
                    subprocess.run([*command,"--output",str(destination)],env=env,check=True)
                else:
                    with destination.open("wb") as f:
                        subprocess.run(command,env=env,stdout=f,check=True)
            assert digest(destination)==expected, destination
            return name,output,expected

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            matches = {name:{} for name in trees}
            for name,output,h in pool.map(run,tasks):
                for version in (trees if name=="common" else (name,)):
                    matches[version][output]=h
        record = dict(repository_base=BASE, exact_output_matches=matches,
                      manifests={v:dict(sha256=digest(p/"SHA256SUMS"),files=len(manifests[v]),
                          dependencies_sha256=digest(p/"dependencies.sha256"),
                          dependencies=len(dependencies[v])) for v,p in trees.items()})
        print(json.dumps(record,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
