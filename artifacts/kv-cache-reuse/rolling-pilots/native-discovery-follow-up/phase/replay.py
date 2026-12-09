#!/usr/bin/env python3
"""Read one prospectively selected regional phase bank on a frozen native panel."""
from hashlib import sha256
import inspect
import json
from pathlib import Path
import sys

from argparse import ArgumentParser


WRITER_PIN = "f2e4f3380d2bc1ff4f2d9fa264a30f8df80c85c790382b685186d984a10e4932"


def phase_slots(start, stop, count):
    if count == 2:
        return start, stop
    assert count == 9 and stop-start == 383
    return (*range(start,stop,48),stop)


def use(source, original, replacement):
    assert source.count(original)==1, original
    return source.replace(original,replacement)


def phase_reader_source(panel, original):
    assert sha256(original).hexdigest()==WRITER_PIN
    s=panel.isolate_paid_issuer(original.decode())
    s=use(s,"LINE=128\n","LINE=128\nPHASE_HEADER=struct.Struct('<8sI4HQQ?4HB')\n")
    s=use(s,"        self.phases=tuple(phases)\n",
          "        self.phases=tuple(phases)\n"
          "        assert len(books)==len(self.phases) and 1<=len(books)<=10\n"
          "        assert tuple(sorted(set(self.phases)))==self.phases\n")
    start=s.index("        values=struct.pack('<8sI4HQQQQ?4H'")
    stop=s.index("        return values.ljust",start)
    s=s[:start]+'''        values=PHASE_HEADER.pack(b'KWITPH03',3,D,HEADS,TERMS,REGION.itemsize,
                                 pool,frontier_width(max(pool,128)),bool(self.disabled),
                                 SUBWIDTH,SUPPORT.itemsize,*SLOPES,len(self.phases))
        values+=struct.pack('<'+'Q'*len(self.phases),*self.phases)
        assert len(values)<=LINE
'''+s[stop:]
    s=use(s,"def __init__(self,writer,q,phase,mode,sunk):",
          "def __init__(self,writer,q,position,mode,sunk):")
    start=s.index("        fields=struct.unpack_from('<8sI4HQQQQ?4H'")
    stop=s.index("        domain(not disabled",start)
    s=s[:start]+'''        fields=PHASE_HEADER.unpack_from(writer.header)
        magic,version,dim,heads,slots,stride,pool,advertised,disabled,block,size,s0,s1,count=fields
        domain((magic,version,dim,heads,slots,stride)==(b'KWITPH03',3,D,HEADS,TERMS,REGION.itemsize)
               and (block,size,s0,s1)==(SUBWIDTH,SUPPORT.itemsize,*SLOPES)
               and pool==writer.raw_m and advertised==frontier_width(pool)
               and 1<=count<=10 and len(writer.books)==count,
               'invalid phase directory')
        phases=struct.unpack_from('<'+'Q'*count,writer.header,PHASE_HEADER.size)
        domain(tuple(sorted(set(phases)))==phases and phases==writer.phases,
               'invalid phase addresses')
        phase=min(range(count),key=lambda i:(abs(phases[i]-position),i))
        self.phase_position=phases[phase]
'''+s[stop:]
    s=use(s,"    phases=(nominal-448,nominal-65)\n    phase=int(np.argmin(np.abs(np.array(phases)-(n-1))))\n","")
    s=use(s,"reader=Reader(writer,q,phase,mode,sunk)","reader=Reader(writer,q,n-1,mode,sunk)")
    s=use(s,"                      frozen_parent_width=reader.w,frontier_regions=len(reader.coarse_sets),",
          "                      selected_phase=reader.phase_position,phase_slot=reader.phase,\n"
          "                      frozen_parent_width=reader.w,frontier_regions=len(reader.coarse_sets),")
    return s


def witness_observer(panel):
    source=inspect.getsource(panel.verify)
    start=source.index("    for page, fine in reader.pages.items():")
    stop=source.index("    missing = np.ones",start)
    source=source[:start]+'''    for slot, cap in reader.fine_lines.items():
        start=4*slot
        assert all(audit.score_contains(c,d,scale)
                   for d,c in zip(dots[:,start:start+4].flat,cap.flat,strict=True))
        checked_caps+=cap.size
    for slot, cap in reader.witness_caps.items():
        start=16*slot
        assert all(audit.score_contains(c,d,scale)
                   for d,c in zip(dots[:,start:start+16].flat,cap.flat,strict=True))
        checked_caps+=cap.size
    ordinary_result=result["ordinary_paid"]
'''+source[stop:]
    ns=vars(panel).copy()
    exec(compile(source,"<witness_observer>","exec"),ns)
    return ns["verify"]


def phase_run(panel):
    s=inspect.getsource(panel.run_paid)
    s=use(s,"fine_rows=16*len(reader.fine_indices)","fine_rows=4*len(reader.fine_lines)")
    ns=vars(panel).copy()
    exec(compile(s,"<phase_run_capture>","exec"),ns)
    return ns["run_paid"]


def main():
    p=ArgumentParser(description=__doc__)
    for n in ("repo","raw","fresh","config","mpfr","cohort","witness","freeze","out"):
        p.add_argument(n,type=Path)
    p.add_argument("--slots",choices=(2,9),type=int,default=9)
    a=p.parse_args()
    panel=None
    from importlib.util import spec_from_file_location,module_from_spec
    spec=spec_from_file_location("native_phase_panel",a.cohort)
    panel=module_from_spec(spec)
    spec.loader.exec_module(panel)
    original_prepare=panel.prepare
    plan=Path(__file__).with_name("phase-plan.md")
    source=a.witness/"witness_hull.py"
    code=phase_reader_source(panel,source.read_bytes())
    exact_slots=phase_slots(*panel.PHASES,a.slots)

    def prepare(repo, config, mpfr, out):
        _,backing,ordinary,audit,library,sources=original_prepare(repo,config,mpfr,out)
        sys.path.insert(0,str(a.witness))
        reader=panel.edited_load(source,"phase_witness_hull",code)
        reader.configure(repo,config)
        fit=reader.learn
        # Fine calibration still uses only the two original endpoints.
        reader.learn=lambda raw, phases, names:fit(raw,exact_slots,names)
        create=reader.Writer
        reader.Writer=lambda books,fine,phases:create(books,fine,exact_slots)
        (out/"isolated_paid_hull.py").write_text(code)
        backing.hull=reader
        names=("witness_hull.py","witness_walk.py","witness_physical.py","witness_support.py")
        sources=sources|{str(source.with_name(n)):panel.digest(source.with_name(n)) for n in names}
        sources[str(Path(__file__))]=panel.digest(Path(__file__))
        sources[str(plan)]=panel.digest(plan)
        return reader,backing,ordinary,audit,library,sources

    panel.prepare=prepare
    panel.run_paid=phase_run(panel)
    panel.verify=witness_observer(panel)
    old_argv=sys.argv
    sys.argv=[str(a.cohort),*[str(t) for t in (a.repo,a.raw,a.fresh,a.config,a.mpfr,a.out,a.freeze)]]
    try:
        panel.main()
    finally:
        sys.argv=old_argv
    output=a.out/"paid.json"
    data=json.loads(output.read_bytes())
    data["regional_phase_positions"]=exact_slots
    data["phase_plan_sha256"]=panel.digest(plan)
    data["phase_reader_harness_sha256"]=panel.digest(Path(__file__))
    panel.json_dump(output,data)


if __name__=="__main__":
    main()
