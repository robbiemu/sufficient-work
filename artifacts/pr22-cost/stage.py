"""Create an offline source bundle for a separate, authorized reproduction.

This command only copies files. No remote connection, model access or job.
The destination must be new. The old diagnostics are context for admission,
never an input to a product or a source of winning masks.
"""
from hashlib import sha256
import argparse
from pathlib import Path
import json
import shutil

from inputs import HERE, SOURCES

DIAGNOSTICS = ("qwen-prior-91", "qwen-prior-92", "qwen-prior-93", "qwen7-prior-3",
               "diagnostic-6", "diagnostic-7", "differences23", "differences43",
               "differences63", "differences73")


def stage(output):
    output.mkdir(mode=0o700)
    for sub in ("scripts","bins","cache","hf","inputs","logs","receipts","lib","inputs/sketches"):
        (output/sub).mkdir(mode=0o700)
    names = list(SOURCES.values())
    for pattern in ("*.py","*.cpp","*.sh","*.md","qwen7.json"):
        names.extend(HERE.glob(pattern))
    names.extend(HERE/"wide"/k for k in ("width-test.md","norm_split.py","test_norm.py",
                                         "wide_rules.py","wide_trial.py"))
    names.extend(HERE/"menu"/k for k in ("menu_rules.py", "menu_trial.py"))
    names.append(HERE/"rectangle"/"box.py")
    assert len(set(p.name for p in names)) == len(names)
    assert all(p.name != "menu-plan.md" for p in names)
    shutil.copyfile(HERE/"menu"/"plan.md", output/"scripts"/"menu-plan.md")
    for path in names:
        assert path.is_file() and not path.is_symlink()
        shutil.copyfile(path,output/"scripts"/path.name)
    pins = json.loads(SOURCES["qwen-pins.json"].read_bytes())["sketches"]
    assert len(pins)==168
    for j, pin in enumerate(pins):
        name = f"projection-{j:03}.q4"
        src = SOURCES["loss_sketch.py"].parent/"sketches"/name
        assert sha256(src.read_bytes()).hexdigest()==pin
        shutil.copyfile(src,output/"inputs/sketches"/name)
    for key in DIAGNOSTICS:
        src = HERE/"receipts"/f"{key}.json"
        shutil.copyfile(src,output/"receipts"/src.name)
    assert not (output/"scripts"/"routes.json").exists()
    print(len(names)+1,"sources,",len(pins),"original packets,",len(DIAGNOSTICS),"historical diagnostics")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    stage(parser.parse_args().output)
