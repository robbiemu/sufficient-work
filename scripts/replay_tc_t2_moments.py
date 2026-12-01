#!/usr/bin/env python3
"""Frozen affine-head Taylor moment cutoff controls and held-out geometry diagnostics.

Default: standard-library rational oracle. --trace: PyTorch FP64 geometry replay.
Ranks are fitted using tune_h only. Per-class dense diagnostics are offline upper
range measurements. No moment table is materialized on a trace.
"""
import argparse
import json
import math


def shifted_degree(radius, relative_span=.01):
    """Least k with exp(-2R) sum_{i<=k} (2R)^i/i! >= 1/(1+span), in FP64."""
    lam = 2*radius
    if lam == 0:
        return 0
    lp = lcdf = -lam
    for k in range(4097):
        if lcdf >= -math.log1p(relative_span):
            return k
        lp += math.log(lam)-math.log(k+1)
        hi,lo = max(lp,lcdf),min(lp,lcdf)
        lcdf = hi+math.log1p(math.exp(lo-hi))
    return None


def run_trace(args):
    import numpy as np
    import torch

    device = torch.device(args.device)
    torch.set_grad_enabled(False)
    if device.type == "cuda":
        torch.backends.cuda.matmul.allow_tf32 = False
    with np.load(args.trace, allow_pickle=False) as data:
        w = torch.as_tensor(data["W"], device=device, dtype=torch.float64)
        x = torch.as_tensor(data["candidate_h"][:args.candidates], device=device, dtype=torch.float64)
        tune = torch.as_tensor(data["tune_h"], device=device, dtype=torch.float64)
        q = min(args.queries, len(data["validation_h"]))
        if args.coverage_ceiling:
            def tensor(key, count, dtype):
                return torch.as_tensor(data[key][:count],device=device,dtype=dtype)
            v = tensor("validation_h",q,torch.float64)
            t = tensor("validation_labels",q,torch.long)
            y = tensor("candidate_labels",len(x),torch.long)
            tune_y = tensor("tune_labels",len(tune),torch.long)
            bias = tensor("b",len(w),torch.float64) if "b" in data else None
    n, d = x.shape
    c = len(w)
    ranks = sorted(set(map(int, args.ranks.split(","))))
    anchor = tune.mean(0)
    _, s, vt = torch.linalg.svd(tune-anchor, full_matrices=False)
    if ranks[0] < 1 or ranks[-1] > len(vt):
        raise ValueError("ranks outside available tuning SVD")
    centered = x-anchor
    norm = torch.linalg.vector_norm
    wh = w.mean(0)
    # A common linear score may be subtracted from every class.
    w -= wh
    total = norm(centered, dim=1)
    active = {}
    for rank in ranks:
        b = vt[:rank].T
        z = centered @ b
        xr = centered-z@b.T
        active[rank] = dict(b=b,z=z,xr=xr, maxa=0., maxr=0.,
                            online_abs=torch.zeros_like(total),
                            residual_abs=torch.zeros_like(total))
    for chunk in w.split(args.row_chunk):
        for item in active.values():
            b, z, xr = (item[key] for key in ("b","z","xr"))
            a = chunk @ b
            wr = chunk - a @ b.T
            item["maxa"] = max(item["maxa"],norm(a,dim=1).max().item())
            item["maxr"] = max(item["maxr"],norm(wr,dim=1).max().item())
            item["online_abs"] = torch.maximum(item["online_abs"],(z@a.T).abs().amax(1))
            item["residual_abs"] = torch.maximum(item["residual_abs"],(xr@wr.T).abs().amax(1))
    def stats(a):
        return dict(zip(("min","median","p90","max"),torch.quantile(
            a,torch.tensor([0,.5,.9,1.],device=device,dtype=a.dtype)).tolist()))
    def min_degree(r, error=.01):
        if r == 0:
            return 0
        for degree in range(4097):
            k = degree+1
            if 2*r+k*math.log(r)-math.lgamma(k+1) <= math.log(error):
                return degree
        return ">4096"
    if args.coverage_ceiling:
        def logits(h):
            out = h @ w.T
            return out if bias is None else out+bias

        logq = logits(v).log_softmax(dim=1)
        u = logq.exp()
        u[torch.arange(q,device=device),t] -= 1

        def direct(h,labels):
            out = []
            for off in range(0,len(h),32):
                batch = h[off:off+32]
                hd = batch@v.T+int(bias is not None)
                p = logits(batch).softmax(dim=1)
                out.append(hd*(p@u.T-u[:,labels[off:off+32]].T))
            return torch.cat(out)

        tau = torch.quantile(direct(tune,tune_y),.9,dim=0)
        reference = direct(x,y)>tau
        H = x@v.T+int(bias is not None)
        beta = -u[:,y].T
        label_logits = x@w[t].T
        if bias is not None:
            label_logits += bias[t]
        anchor_logits = logits(anchor)
        coefficients = torch.stack((H,H*beta-tau,-H),dim=-1)
        abs_coeff_logs = coefficients.abs().log()

        def decide(la,lz,rad):
            logs = torch.stack((la,lz[:,None].expand(-1,q),label_logits),dim=-1)
            magnitude = logs+abs_coeff_logs
            delta = torch.stack((rad,rad,torch.zeros_like(rad)),dim=1)[:,None,:]
            directions = torch.sign(coefficients)*delta
            def sign_sums(adjusted):
                pos = adjusted.masked_fill(coefficients<=0,-torch.inf).logsumexp(dim=-1)
                neg = adjusted.masked_fill(coefficients>=0,-torch.inf).logsumexp(dim=-1)
                return pos,neg
            lo_pos,lo_neg = sign_sums(magnitude-directions)
            hi_pos,hi_neg = sign_sums(magnitude+directions)
            yes,no = lo_pos>lo_neg,hi_pos<=hi_neg
            return dict(accept=int(yes.sum()),reject=int(no.sum()),
                        decided=int((yes|no).sum()),pairs=len(x)*q,
                        fallback_union=int((~(yes|no)).any(dim=1).sum()),
                        disagreements=int(((yes&~reference)|(no&reference)).sum()))

        def ceiling(it,rho):
            a = w@it["b"]
            masses,weighted = [],[]
            for zbatch in it["z"].split(32):
                projected = zbatch@a.T+anchor_logits
                masses.append(projected.logsumexp(dim=1))
                weighted.append(torch.stack([(projected+logq[j]).logsumexp(dim=1)
                                             for j in range(q)],dim=1))
            la,lz = torch.cat(weighted),torch.cat(masses)
            return dict(online_radius=decide(la,lz,rho),
                        offline_actual_abs_radius=decide(la,lz,it["residual_abs"]))

    rows = []
    for rank,it in active.items():
        xn = norm(it["xr"],dim=1)
        R = it["maxa"]*norm(it["z"],dim=1)
        rho = it["maxr"]*xn
        T = math.comb(rank+args.degree,args.degree)
        online = stats(R)
        exact = stats(it["online_abs"])
        rows.append(dict(rank=rank, symmetric_terms=T,
            fp64_base_plus_query_moment_bytes=8*(q+1)*T,
            tune_centered_energy_fraction=(s[:rank].square().sum()/s.square().sum()).item(),
            heldout_residual_feature_fraction=stats(xn/total.clamp_min(1e-300)),
            online_R=online, online_rho=stats(rho),
            offline_actual_projected_abs=exact,offline_actual_residual_abs=stats(it["residual_abs"]),
            online_R_median_shifted_degree_for_1pct_span=shifted_degree(online["median"]),
            offline_projected_median_shifted_degree_for_1pct_span=shifted_degree(exact["median"]),
            online_R_median_taylor_degree_for_1pct_relative=min_degree(online["median"]),
            online_R_median_taylor_terms_for_1pct_relative=(math.comb(rank+min_degree(online["median"]),rank)
                if isinstance(min_degree(online["median"]),int) else None),
            offline_projected_abs_median_degree_for_1pct_relative=min_degree(exact["median"]),
            online_rho_rows_at_most_half_log_1p01=(rho <= .5*math.log(1.01)).sum().item()))
        if args.coverage_ceiling:
            rows[-1]["free_exact_projected_sums_ceiling"] = ceiling(it,rho)
    return dict(mode="trace_geometry",trace=args.trace,device=str(device),dtype="float64",
                torch=torch.__version__,classes=c,dim=d,candidates=n,queries=q,tune_rows=len(tune),
                basis="centered tune_h SVD, centered head class rows",degree=args.degree,
                fixed_tune_90pct_cutoffs=tau.tolist() if args.coverage_ceiling else None,
                dense_accepted=reference.sum(dim=0).tolist() if args.coverage_ceiling else None,
                summaries=rows)


def run_oracle():
    """Fraction endpoints enclose exp by Taylor for |x|<=1, using e < 3."""
    from fractions import Fraction as F
    from functools import lru_cache
    from random import Random

    @lru_cache(None)
    def exp_iv(x, degree=30):
        assert abs(x) <= 1
        value = term = F(1)
        for k in range(1,degree+1):
            term *= x/k
            value += term
        err = 3*abs(term*x)/(degree+1)
        return value-err,value+err

    def product(iv,c):
        a,b = iv[0]*c,iv[1]*c
        return min(a,b),max(a,b)

    def summand_interval(center,total,R,rho,k):
        error = 3*total*R**(k+1)/math.factorial(k+1)
        lo,hi = exp_iv(-rho)[0],exp_iv(rho)[1]
        return max(F(0),center-error)*lo,(center+error)*hi

    def head(c):
        gen = Random(431+c)
        # Fourth head coordinate is zero; it varies H independently in this audit.
        return [(gen.randrange(-16,17),gen.randrange(-16,17),gen.randrange(-16,17),
                 2**gen.randrange(3)) for _ in range(c)]

    def solve(c):
        rows = head(c)
        M = sum(mu for _,_,_,mu in rows)
        k = 6
        terms = [(i,j) for i in range(k+1) for j in range(k+1-i)]
        moments = [(sum(mu*a**i*b**j for a,b,_,mu in rows),
                    F(sum(mu**2*a**i*b**j for a,b,_,mu in rows),M)) for i,j in terms]
        val_label = c//3
        av,bv,dv,muv = rows[val_label]
        maxa,maxb,maxd = [max(abs(r[i]) for r in rows) for i in range(3)]
        regular = dict(accepted=0,rejected=0,fallback=0,positive=0,pairs=0)
        close = dict(accepted=0,rejected=0,fallback=0,pairs=0)
        worst_width = 0
        for candidate in range(20):
            x = F(candidate%7-3,8)
            y = F((3*candidate)%7-3,8)
            r = F((-1,0,1)[candidate%3],256)
            H = F((-2,-1,1,2)[candidate%4])
            if candidate == 0:
                x=y=r=F(0)
            lab = (17*candidate+7)%c
            if candidate%9 == 1:
                lab=val_label
            R = (maxa*abs(x)+maxb*abs(y))/16
            rho = maxd*abs(r)/16
            assert R+rho <= 1
            evaluation = [(x/16)**i*(y/16)**j/(math.factorial(i)*math.factorial(j))
                          for i,j in terms]
            est = [sum(t*m[q] for t,m in zip(evaluation,moments)) for q in (0,1)]
            Z,A = [summand_interval(est[q],moments[0][q],R,rho,k) for q in (0,1)]
            # Expand about -R. For 0<=u<=2R, exp(-u)T_k(u) decreases in u.
            tail_sums = [sum(R**n/math.factorial(n) for n in range(i+1)) for i in range(k+1)]
            top = sum((2*R)**n/math.factorial(n) for n in range(k+1))
            shifted = [sum(t*m[q]*tail_sums[k-i-j] for t,m,(i,j) in zip(evaluation,moments,terms))
                       for q in (0,1)]
            def intersect(iv,P):
                assert P>0
                lo = exp_iv(-R)[0]*exp_iv(-rho)[0]*P
                hi = exp_iv(R)[1]*exp_iv(rho)[1]*P/top
                return max(lo,iv[0]),min(hi,iv[1])
            Z,A = intersect(Z,shifted[0]),intersect(A,shifted[1])
            # The two class lookups are the validation label under the candidate
            # and the candidate label under validation. Only the first varies here.
            et = product(exp_iv((x*av+y*bv+r*dv)/16),muv)
            beta = F(lab==val_label)-F(rows[lab][3],M)

            # Dense high-order interval fallback and reference, independent of moments.
            zlo=zhi=alo=ahi=F(0)
            for a,b,d,mu in rows:
                l,u = product(exp_iv((a*x+b*y+d*r)/16),mu)
                zlo += l
                zhi += u
                alo += l*F(mu,M)
                ahi += u*F(mu,M)
            assert Z[0] <= zlo <= zhi <= Z[1] and A[0] <= alo <= ahi <= A[1]
            def score(zi,ai):
                ratios = [(a-e)/z for a,e in ((ai[0],et[1]),(ai[1],et[0])) for z in zi]
                return product((min(ratios)+beta,max(ratios)+beta),H)
            wide = score(Z,A)
            dense = score((zlo,zhi),(alo,ahi))
            assert wide[0] <= dense[0] <= dense[1] <= wide[1]
            worst_width = max(worst_width,float(wide[1]-wide[0]))
            thresholds = [(F(-1,c),regular),(F(0),regular),(F(1,c),regular)]
            if candidate == 0:
                assert dense[0] == dense[1]
                thresholds.append((dense[0],close))
            else:
                thresholds.append((dense[1]+F(1,10**12*c),close))
            for tau,ledger in thresholds:
                ledger["pairs"] += 1
                # Strict test after multiplication by positive Z avoids ratio dependency.
                epart = product((A[0]-et[1],A[1]-et[0]),H)
                zpart = product(Z,H*beta-tau)
                lower,upper = epart[0]+zpart[0],epart[1]+zpart[1]
                if dense[0] > tau:
                    truth = True
                elif dense[1] <= tau:
                    truth = False
                else:
                    raise AssertionError("dense reference did not separate cutoff")
                if ledger is regular:
                    ledger["positive"] += int(truth)
                if lower>0:
                    assert truth
                    ledger["accepted"]+=1
                elif upper<=0:
                    assert not truth
                    ledger["rejected"]+=1
                else:
                    ledger["fallback"]+=1
        return dict(classes=c,rank=2,degree=k,terms=len(terms),moment_scalar_count=2*len(terms),
                    candidates=20,regular=regular,near_or_equal=close,
                    maximum_score_interval_width=worst_width,
                    regular_full_fallback_candidate_query_evaluations=regular["fallback"])

    # Mirrored residual heads: same moments, label rows, and norm metadata.
    # h=e3, v=e4 (H=1 from bias). All rows have zero projected features, and
    # residual slopes 7,-1,...,-1 (in units log(2)) have zero mean.
    # Both the stored common head center and all row norms survive a sign flip.
    c=10
    slopes = [0,0,7]+[-1]*7
    assert sum(slopes)==0 and len(slopes)==c
    pplus = 1/sum(F(2)**i for i in slopes)
    pminus = 1/sum(F(2)**(-i) for i in slopes)
    tau = -(pplus+pminus)/2
    assert -pplus > tau >= -pminus

    # In one dimension matching powers 0..k (binomial finite differences) still
    # permits distinct partition sums. Common rows 0,0,k+1 fix label rows
    # and the coordinate extrema, including after subtracting the common mean.
    k=6
    plus = [i for i in range(0,k+2,2) for _ in range(math.comb(k+1,i))]
    minus = [i for i in range(1,k+2,2) for _ in range(math.comb(k+1,i))]
    assert all(sum(i**p for i in plus)==sum(i**p for i in minus) for p in range(k+1))
    # At h=1 with head rows i log(2), all exponential sums are integers.
    zp,zm = (2+2**(k+1)+sum(2**i for i in pop) for pop in (plus,minus))
    assert abs(zp-zm)==1
    return dict(mode="exact_rational_interval",weighted_validation="v=e4; validation logits log(mu_j)",
                controls=[solve(c) for c in (64,256,1024)],
                mirrored_residual=dict(classes=c,scores=[str(-pplus),str(-pminus)],tau=str(tau)),
                matched_degree_six=dict(classes=len(plus)+3,rank=1,degree=k,Z=[zp,zm],
                    scores=[str(-F(1,zp)),str(-F(1,zm))],
                    tau=str(-(F(1,zp)+F(1,zm))/2)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trace")
    p.add_argument("--coverage-ceiling",action="store_true",
                   help="grant exact projected sums and test residual envelopes at tuned cutoffs")
    p.add_argument("--device",default="cpu",choices=("cuda","cpu"))
    p.add_argument("--ranks",default="2,4,8,16")
    p.add_argument("--degree",type=int,default=6)
    p.add_argument("--candidates",type=int,default=128)
    p.add_argument("--queries",type=int,default=4)
    p.add_argument("--row-chunk",type=int,default=4096)
    args = p.parse_args()
    if min(args.candidates,args.queries,args.row_chunk)<1 or args.degree < 0:
        p.error("invalid count or degree")
    print(json.dumps(run_trace(args) if args.trace else run_oracle(),indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
