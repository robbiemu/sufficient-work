"""Derive the coarse-origin variant of the reviewed scaled native audit."""
import argparse
from hashlib import sha256
from pathlib import Path


PIN="2fb698cc23bc6e6c69589277e145ff7fca68ffa8b8a134c21b721c26ca32fd6d"


def derive(source, wide):
    assert sha256(source).hexdigest()==PIN
    text=source.decode()

    def use(old,new):
        nonlocal text
        assert text.count(old)==1,old
        text=text.replace(old,new)

    fn='''def coarse_origin(h, access, keys):
    # Convert a paid upper score into exact integer dot units. The sign
    # determines which square-root endpoint makes an upper product.
    cap = np.maximum.reduce([access.top(node) for node in access.roots])
    if not np.isfinite(cap).all():
        raise Unavailable("finite coarse origin unavailable")
    width = keys.q.shape[1]
    bits = 80
    root_floor = math.isqrt(width << (2*bits))
    low = F(root_floor,1<<bits)
    high = F(root_floor+1,1<<bits)
    shifts = np.array([
        max(max(int(r[head]) for r in keys.dots.values()),
            math.ceil(F(float(bound))*(high if bound>=0. else low)*(1<<266)))
        for head,bound in enumerate(cap)
    ],dtype=object)
    z = np.ldexp(shifts.astype(float),-266)
    il,ih = h.iv._inverse_sqrt_bounds(width)
    zlo = h.iv.down(z)
    lower = h.iv.down(zlo*np.where(zlo>=0,il,ih))
    return shifts,lower,z/math.sqrt(width)


'''
    use("def solve(h,xg,store,book,phase,q,k,v,m,n,seed,target,trials,floor_record):",
        fn+"def solve(h,xg,store,book,phase,q,k,v,m,n,seed,target,trials,floor_record):")
    use("    from hull_hybrid import HullAccess,exact_pivot","    from hull_hybrid import HullAccess")
    use("        piv,dots,pl,shift=exact_pivot(h.walker,access,keys)",
        "        dots,pl,shift=coarse_origin(h,access,keys)\n"
        "        diagnostics.update(coarse_origin_logit=shift.tolist(),coarse_origin_fine_rows=16*len(access.blocks))")
    use("        core_word=(base/den[:,None]).astype('<f4')",
        "        if not (np.isfinite(den).all() and np.all(den>0.)):\n"
        "            raise Unavailable('positive finite retained mass unavailable')\n"
        "        core_word=(base/den[:,None]).astype('<f4')")
    use("        diagnostics=dict(pivot=piv,tau=tau,bernoulli_proposals=len(low),geometric_calls=gaps,",
        "        diagnostics.update(tau=tau,bernoulli_proposals=len(low),geometric_calls=gaps,")
    use("            obs=np.linalg.norm(y-mu,axis=1)/R",
        "            obs=np.linalg.norm(y-mu,axis=1)/R\n"
        "            if 'coarse_origin_logit' in receipt:\n"
        "                receipt['coarse_origin_slack']=(np.asarray(receipt['coarse_origin_logit'])-actual.max(1)).tolist()\n"
        "            assert np.all(obs<=receipt['output_bound'])")
    if wide:
        use("not np.isfinite(x).all() or x.max(initial=0)>2**12","not np.isfinite(x).all()")
    return text


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--wide",action="store_true")
    a=p.parse_args()
    with a.out.open("x") as f:
        f.write(derive(a.source.read_bytes(), a.wide))


if __name__=="__main__":
    main()
