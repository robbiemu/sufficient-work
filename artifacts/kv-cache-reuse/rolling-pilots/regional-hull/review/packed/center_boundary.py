"""Exact skipped-length center of the periodic native growing fixture."""
import argparse
from fractions import Fraction
import importlib.util
import json
from pathlib import Path

import numpy as np


def main(source,repo,config,out):
    spec=importlib.util.spec_from_file_location('center_reader',source)
    h=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(h)
    h.configure(repo,config)
    m=1<<40
    width=h.frontier_width(m)
    assert width==1<<21 and width%17==15
    # In [width,2*width), each full period sums to zero. All sums are
    # initially integer eighths. No 2**40-row materialization is needed.
    tail=(width+i for i in range(width%17))
    numer=sum(i%17-8 for i in tail)
    mean=Fraction(numer,8*width)
    native=np.array([float(mean)],dtype='<f2').astype('f8')
    assert Fraction(float(native[0]))==mean==Fraction(-11,1<<24)
    scaled=mean*(1<<h.ph.K_SHIFT)
    caught=None
    try:
        h.ph.checked_lattice(native,h.ph.K_SHIFT,'packed region center')
    except h.ph.ReaderDomainError as exc:
        caught=str(exc)
    assert scaled==Fraction(-11,2) and caught
    fixed=np.ldexp(np.rint(np.ldexp(native,h.ph.K_SHIFT)),-h.ph.K_SHIFT).astype('<f2')
    assert int(h.ph.checked_lattice(fixed.astype('f8'),h.ph.K_SHIFT,'snapped center')[0])==-6
    assert np.max(np.abs(native-fixed))<=2**-24
    report=dict(unrepaired_source=source.name,rows=m,active_width=width,
                ordinary_region_start=width,period=17,integer_eighths_sum=numer,
                exact_mean=str(mean),native_half_word=hex(int(native.astype('<f2').view('<u2')[0])),
                key_lattice_integer_units=str(scaled),exception=caught,snapped_units=-6)
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(report)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for key in ('source','repo','config','out'):
        parser.add_argument(key,type=Path)
    main(**vars(parser.parse_args()))
