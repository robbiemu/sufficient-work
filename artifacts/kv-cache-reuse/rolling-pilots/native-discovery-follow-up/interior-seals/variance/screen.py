"""Evaluate a product-marginal control variate against frozen Fourier coefficients."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

import numpy as np


def digits():
    # Numerators of four convolutions of a digit with law (1,6,1)/8.
    law = np.array([1], dtype=np.int64)
    for _ in range(4):
        law = np.convolve(law, [1,6,1])
    assert law.sum() == 4096 and (law == law[::-1]).all()
    return law / 4096


def screen(root, head, q, raw, phase, source, receipt):
    C0 = receipt["per_head"][head]
    m = root.M0
    keys = root.native(raw[:m])
    rank = np.fromfile(source / "rank.bin", dtype="<u2").astype(int)
    unbought = np.ones(m, dtype=bool)
    unbought[rank] = False
    x = keys[unbought]
    header = (source / f"header{head}.bin").read_bytes()
    a,c,M,limit,checked_total,sc,published_nu,cf = root.recover(header)
    zz = np.rint(((x-c) @ M) * (root.KEYPH / (2*np.pi))).astype(np.int32)
    z = 2*np.pi/root.KEYPH*zz
    log_weight = x@a + (z*z).sum(1)/2
    units = np.ceil(np.ldexp(root.iv.exp_bounds(log_weight,root.iv.up(log_weight+1e-6))[1],-sc)).astype("u8")
    assert int(units.sum(dtype="u8")) == checked_total
    alpha = units.astype(float) / checked_total
    coef = np.fromfile(source / f"coeff{head}.bin",dtype="i1").reshape(-1,2)
    co,si = root.trig(np.arange(root.KEYPH),root.KEYPH)
    trig = co+1j*si
    law = digits()
    axis = np.arange(128)
    keys = np.arange(root.KEYPH)
    marg = np.stack([alpha @ trig[(kk*zz)%root.KEYPH] for kk in range(-4,5)])
    assert np.max(np.abs(marg[4]-1)) < 1.e-10
    per_angle = trig[(np.arange(-4,5)[:,None]*keys[None,:])%root.KEYPH]
    rho = (per_angle.T @ (law[:,None]*marg.conj())).real
    cv_cross = float(alpha @ rho[zz%root.KEYPH,axis].prod(1))
    cv_square = float((law[:,None]*abs(marg)**2).sum(0).prod())
    u = np.linalg.solve(M,q/np.sqrt(128)-a)
    ui = np.rint(u*(root.QPH/(2*np.pi))).astype(np.int64)
    truc,trus = root.trig(-np.arange(-4,5)[:,None]*ui[None,:],root.QPH)
    mean_cv = float((law[:,None]*marg*(truc+1j*trus)).sum(0).real.prod())

    sample_cv, adjusted = [], []
    squared_old, squared_new = 0., 0.
    for start in range(0,len(coef),1024):
        short = coef[start:start+1024]
        f,_ = root.gen(cf,start,len(short))
        approximate = marg[f+4,axis].prod(1)
        original = (short[:,0]+1j*short[:,1])/127
        cos,sin = root.trig(-(f.astype(np.int64) @ ui),root.QPH)
        emit = cos+1j*sin
        sample_cv.append((approximate*emit).real)
        adjusted.append(((original-approximate)*emit).real)
        squared_old += np.sum(abs(original)**2)
        squared_new += np.sum(abs(original-approximate)**2)

    # This conjectural cap does not charge rounding of the control bank or
    # a new residual-range bound. It only screens how far these terms can help.
    adjusted = np.concatenate(adjusted)
    variance0 = float(C0["vu"])
    variance1 = max(0., variance0 + cv_square - 2*cv_cross)
    radius = float(C0["tail"]) * np.sqrt(variance1/variance0)
    new_mean = float(C0["C"]) * (float(adjusted.mean()) + mean_cv)
    return dict(
        head=head, phase=phase, cap=C0["cap"], mean=C0["mean"], radius=C0["tail"], C=C0["C"],
        old_published_second_moment=published_nu, old_sample_second_moment=squared_old/len(coef),
        residual_sample_second_moment=squared_new/len(coef), cv_analytic_mean=mean_cv,
        cv_sample_mean=float(np.concatenate(sample_cv).mean()), cv_cross=cv_cross, cv_second=cv_square,
        moment_after_shift_bound=variance1,
        nominal_revised_mean=new_mean, variance_ratio=variance1/variance0,
        prospective_cap_without_new_rounding=new_mean+radius,
    )


def main():
    app=ArgumentParser(description=__doc__)
    for name in ("source", "artifacts", "out"):
        app.add_argument(name, type=Path)
    app.add_argument("--heads", type=int, nargs="+", default=[0])
    args = app.parse_args()
    sys.path.insert(0,str(args.source / "source"))
    import finite_root as root
    with np.load(root.RAW/"pg19-65536/layer_17.npz",allow_pickle=False) as native:
        keys = native["k"][:,0]
        queries = root.native(native["q"][:,:4])
    rows = []
    for phase, offset in enumerate((127,255)):
        p=args.artifacts / f"paid-{offset}.json"
        receipt=json.loads(p.read_bytes())
        source=args.artifacts / f"physical-7000-{phase}"
        reports = [screen(root,h,queries[offset,h],keys,phase,source,receipt) for h in args.heads]
        rows.append(dict(offset=offset,heads=reports))
        print(offset, [(r["head"],r["cap"],r["variance_ratio"],r["prospective_cap_without_new_rounding"])
                       for r in reports], flush=True)
    args.out.write_text(json.dumps(dict(calibration=root.CAL,rows=rows),indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
