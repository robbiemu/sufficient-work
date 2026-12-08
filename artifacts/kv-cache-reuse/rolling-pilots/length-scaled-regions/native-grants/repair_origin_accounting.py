"""Derive a reviewer-fixed ledger for origin searches that buy row zero."""
from argparse import ArgumentParser
from pathlib import Path
from shutil import copy2


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    args.output.mkdir()
    replacements = {
        name: (("    K.update(int(i) for i in orig_ids)\n",
                "    K.update(int(i) for i in orig_ids)\n    K.add(0)\n"),
               ("len(set(retained)|set(orig_ids))", "len(set(retained)|set(orig_ids)|{0})"))
        for name in ("adaptive.py","scaled_pick.py")
    }
    replacements["slack.py"] = (("np.unique(np.r_[retained, result['origin_rows']])",
                                "np.unique(np.r_[0, retained, result['origin_rows']])"),)
    replacements["spotcheck.py"] = (("np.unique(np.r_[retained,r['origin_rows']])",
                                    "np.unique(np.r_[0,retained,r['origin_rows']])"),)
    replacements["paired_probe.py"] = (("np.unique(np.r_[retained,ref['origin_rows']])",
                                       "np.unique(np.r_[0,retained,ref['origin_rows']])"),)
    for script in args.source.glob("*.py"):
        if script.name not in replacements:
            copy2(script,args.output/script.name)
            continue
        text=script.read_text()
        for before,after in replacements[script.name]:
            assert text.count(before)==1
            text=text.replace(before,after)
        (args.output/script.name).write_text(text)


if __name__=="__main__":
    main()
