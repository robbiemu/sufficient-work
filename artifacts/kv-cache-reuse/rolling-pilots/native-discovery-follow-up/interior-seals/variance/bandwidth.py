"""Sweep scalar transform widths after the paid control has failed."""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import sys

import numpy as np


GAMMAS = (.65, .75, .85, .925, 1., 1.075, 1.15, 1.25, 1.4)
PAIR_DRAWS = 131072
FREQUENCIES = 65536


def lse(values):
    top = values.max()
    return top + np.log(np.exp(values-top).sum())


def one(root, native_path, aligned, calibration, offset):
    phase = int(offset == 255)
    source = aligned / f"65536-{calibration}" / f"physical-7000-{phase}"
    ids = np.fromfile(source/"rank.bin", dtype="<u2").astype(int)
    omitted = np.ones(root.M0, dtype=bool)
    omitted[ids] = False
    with np.load(native_path, allow_pickle=False) as archive:
        keys = root.native(archive["k"][:,0])
        q = root.native(archive["q"][offset,0])/np.sqrt(128)
        n = int(archive["query_positions"][offset])+1
    selected = np.r_[ids,np.arange(root.M0,n)]
    paid_pivot = (q @ keys[selected].T).max()
    a,c,M,limit,*_ = root.recover((source/"header0.bin").read_bytes())
    x = keys[:root.M0][omitted]
    anchor = x@a
    z = (x-c)@M
    difference = q-a
    u = np.linalg.solve(M,difference)
    truth = math.exp(lse(x@q-paid_pivot))
    co,_ = root.trig(np.arange(root.KEYPH),root.KEYPH)
    kernel_by_angle = ((3+co)/4)**4
    rng = np.random.default_rng(810457+offset)
    results = []
    for gamma in GAMMAS:
        angles = np.rint(z*gamma*root.KEYPH/(2*np.pi)).astype("i4")
        zz = angles*(2*np.pi/root.KEYPH)
        uq = np.rint(u/gamma*root.QPH/(2*np.pi))*(2*np.pi/root.QPH)
        log_weights = anchor+(zz*zz).sum(1)/2
        log_total = lse(log_weights)
        alpha = np.exp(log_weights-log_total)
        residual = limit*np.abs(difference-(M*gamma)@uq).sum()
        residual += np.abs(uq).sum()*(np.pi/root.KEYPH+5e-7)+1e-5
        C = math.exp(difference@c-paid_pivot+uq@uq/2+residual+log_total)
        kernel = ((3+np.cos(zz-uq))/4)**4
        mean = C*float(alpha@kernel.prod(1))
        quantizer_allowance = 1/(2*127**2)+1e-8
        diagonal = float((alpha*alpha).sum())
        sample_sum = 0.
        for _ in range(0,PAIR_DRAWS,4096):
            rows = rng.choice(len(x),size=(2,4096),p=alpha)
            phase_gap = (angles[rows[0]]-angles[rows[1]])%root.KEYPH
            sample_sum += kernel_by_angle[phase_gap].prod(1).sum()
        sample_mean = float(sample_sum/PAIR_DRAWS)
        pad = np.sqrt(7.601/(2*PAIR_DRAWS))
        nominal_vu = (np.sqrt(sample_mean+pad**2)+pad)**2+quantizer_allowance
        radius = C*root.epos(nominal_vu,FREQUENCIES)
        results.append(dict(
            gamma=gamma, C=C, actual_weight=truth, analytic_mean=mean, approximate_pair_mean=sample_mean,
            nominal_diagonal_only_sd=C*np.sqrt(diagonal), nominal_sd=C*np.sqrt(nominal_vu),
            estimated_tail=radius, estimated_mean_plus_radius=mean+radius,
            nominal_diagonal_only_mean_plus_radius=mean+C*root.epos(diagonal,FREQUENCIES),
        ))
    print(calibration,offset,min((r["estimated_mean_plus_radius"],r["gamma"]) for r in results),flush=True)
    return dict(calibration=calibration,offset=offset,pair_draws=PAIR_DRAWS,arms=results)


def main():
    p = ArgumentParser(description=__doc__)
    for name in ("packet","aligned","out"):
        p.add_argument(name,type=Path)
    args=p.parse_args()
    sys.path.insert(0,str(args.packet))
    import finite_root as root
    native_path=root.RAW/"pg19-65536/layer_17.npz"
    results=[one(root,native_path,args.aligned,cal,off) for cal in ("all","ruler") for off in (127,255)]
    args.out.write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    assert __debug__
    main()
