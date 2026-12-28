// Reuse only the older verifier. Check its hinge bounds and enclosures
// and recompute the new grid with a marginal-slope allocation.
#define main old_main
#include "../../pilot/alternative/verify.cpp"
#undef main

namespace {
I cells, rectangles, splits;

I ceiling(I a, I b) {
    assert(b > 0);
    return a > 0 ? (a+b-1)/b : -((-a)/b);
}

// Use unnormalized exact counts for every hinge radius.
void exact_hinges() {
    static Wide sum[2][K+1][M+1][L+1];
    for (int n = 0; n <= N; ++n) {
        auto &out = sum[n%2], &in = sum[1-n%2];
        for (int k = max(0, n-(N-K)); k <= min(n,K); ++k) {
            for (int m = 0; m <= min(M,c2(n)); ++m) {
                bool covered = hinge[n][m] == scale;
                for (int r = 1; r <= L; ++r) {
                    Wide v = 0;
                    if (k < 2 || m == 0) v = Wide(r)*choose[n][k];
                    else if (k == n) v = max(0,r-m);
                    else {
                        if (m <= c2(n-1))
                            v = in[k][m][r]+in[k-1][m][r];
                        if (m >= n-1) {
                            int z = m-(n-1);
                            v = max(v,in[k][z][r]+in[k-1][z][max(0,r-(k-1))]);
                        }
                    }
                    out[k][m][r] = v;
                    if (k == K && r > threshold)
                        covered |= v*scale <= Wide(hinge[n][m])*choose[n][k]*(r-threshold);
                }
                if (k == K) assert(covered);
            }
        }
    }
    Wide exact = sum[N%2][K][M][61];
    assert(exact == 1185067062696872321LL);
    assert(exact*scale <= Wide(base)*choose[N][K]);
    printf("Exact upper hinge sum at radius 61   %lld\n",I(exact));
}

// Test the proposed affine majorant at four corners and every possible
// child knot on every side. Compare without rounding or selecting a
// subrange of knots, including both clipping boundaries.
void rectangle(const Cell &u, const Degree &v, I q, I r) {
    ++rectangles;
    int m = u.m-v.d, start = grid*low[u.n-1][m];
    int step = high[u.n-1][m]-low[u.n-1][m];
    int offset = start+grid*v.d*(v.d-1);
    I a = v.left+q*v.d*v.d, b = v.right+q*v.d*v.d;
    const I *y = child[m];
    for (int w : {u.l,u.h}) {
        I score = w == u.l ? a : b;
        for (int s : {v.A,v.B}) {
            int d = clamp(w-offset-2*grid*s,0,grid*step);
            if (step == 0) assert(score+r*s >= y[0]);
            else {
                int k = min(grid-1,d/step), t = d-k*step;
                assert((score+r*s)*step >= y[k]*(step-t)+y[k+1]*t);
            }
        }
    }
    for (int k = 0; k <= grid; ++k) {
        int z = offset+k*step;
        for (int w : {u.l,u.h}) {
            int t = w-z;
            if (2*grid*v.A <= t && t <= 2*grid*v.B)
                assert(((w == u.l ? a : b)-y[k])*2*grid+r*t >= 0);
        }
        for (int s : {v.A,v.B}) {
            int w = z+2*grid*s;
            if (u.l <= w && w <= u.h)
                assert(a*(u.h-w)+b*(w-u.l) >= (y[k]-r*s)*(u.h-u.l));
        }
    }
}

struct Group {
    int x[N], count = 0;
    I y[N];

    // From each contact choose the farthest maximum-slope successor.
    Group(const Cell &u, bool left, int from, int to) {
        auto value = [&](int i) {return left ? u.deg[i].left : u.deg[i].right;};
        for (int i = from; i < to; ) {
            int d = u.deg[i].d;
            I v = value(i);
            x[count] = d;
            y[count++] = v;
            int j = i+1;
            for (int k = j+1; k < to; ++k)
                if ((value(k)-v)*(u.deg[j].d-d) >= (value(j)-v)*(u.deg[k].d-d))
                    j = k;
            i = j;
        }
        assert(count);
    }

    int dx(int i) const { return x[i+1]-x[i]; }
    I dy(int i) const { return y[i+1]-y[i]; }

    I score(int n, int s) const {
        assert(n*x[0] <= s && s <= n*x[count-1]);
        for (int i = 0; i+1 < count; ++i)
            if (s <= n*x[i+1])
                return n*y[i]+ceiling((s-n*x[i])*dy(i),dx(i));
        return n*y[count-1];
    }
};

// Merge the two decreasing lists of marginal slopes. Spend the sum
// budget on the steepest remaining segment until reaching T.
int greedy(const Group &a, const Group &b, int t, int j, int T) {
    int i = 0, k = 0, s = t*a.x[0], free = T-s-j*b.x[0];
    while (free > 0) {
        assert(i+1 < a.count || k+1 < b.count);
        if (k+1 == b.count || (i+1 < a.count && a.dy(i)*b.dx(k) > b.dy(k)*a.dx(i))) {
            int take = min(free,t*a.dx(i++));
            free -= take;
            s += take;
        } else free -= min(free,j*b.dx(k++));
    }
    return s;
}

template <typename Predicate>
int last_true(int a, int b, Predicate ok) {
    assert(ok(a));
    while (a < b) {
        int mid = (a+b+1)/2;
        if (ok(mid)) a = mid;
        else b = mid-1;
    }
    return a;
}

I split(const Cell &u, bool left, int p, I prior) {
    ++splits;
    int cut = 0;
    while (cut < u.count && u.deg[cut].d < p) ++cut;
    Group A(u,left,cut,u.count), B(u,left,0,cut);
    int a = A.x[0], b = A.x[A.count-1], c = B.x[0], z = B.x[B.count-1];
    int n = u.n, T = 2*u.m;
    I best = -1000000000000000LL;
    for (int j = 0; j <= n; ++j) {
        int t = n-j;
        int l = max(t*a,T-j*z), h = min({t*b,T-j*c,u.m+c2(t)});
        if (h < l) continue;
        // On this domain the centered high sum is nonnegative.
        assert(n*l >= t*T);
        auto within = [&](int s) {
            I x = n*s-t*T;
            return x*x <= I(t)*j*(n*(u.h/grid)-T*T);
        };
        if (!within(l)) continue;
        if (!within(h)) h = last_true(l,h,within);
        auto large = [&](int s) {
            int high_max = (a+b)*s-t*a*b;
            int low_max = t*(T-s)+2*z*(u.m+c2(t)-s);
            return grid*(high_max+low_max) >= u.l;
        };
        if (!large(l) && !large(h)) continue;
        if (!large(h)) h = last_true(l,h,large);
        if (!large(l)) l = last_true(l,h,[&](int s){return !large(s);})+1;
        // Concavity permits clipping one unrestricted optimizer.
        // Check the endpoints too for separate upward rounding.
        for (int s : {l,h,clamp(greedy(A,B,t,j,T),l,h)})
            best = max(best,A.score(t,s)+B.score(j,T-s));
        if (best >= n*prior) break;
    }
    return min(prior,ceiling(best,n));
}

I endpoint_score(const Cell &u, bool left) {
    Group full(u,left,0,u.count);
    int T = 2*u.m;
    I upper = ceiling(full.score(u.n,T),u.n);
    for (int i = 1; i < full.count; ++i) {
        int a = full.x[i-1], b = full.x[i];
        if (u.n*a < T && T < u.n*b)
            for (int p : {a+1,b,(3*a+b+3)/4,(a+3*b+1)/4,(a+b+1)/2})
                upper = split(u,left,p,upper);
    }
    return upper;
}

void audit_grid() {
    for (int n = K; n <= N; ++n) {
        parent = table[n%2];
        child = table[1-n%2];
        for (int m = max(0,M-(c2(N)-c2(n))); m <= min(M,c2(n)); ++m) {
            fill_n(parent[m],grid+1,m <= threshold ? scale : 0);
            if (m <= threshold || m-(c2(n)-c2(K)) > threshold) continue;
            int width = high[n][m]-low[n][m];
            assert(width > 0);
            for (int k = grid-1; k >= 0; --k) {
                int start = grid*low[n][m]+k*width;
                Cell u(n,m,start,start+width);
                if (!u.count || u.deg[0].d*n > 2*m || u.deg[u.count-1].d*n < 2*m)
                    continue;
                ++cells;
                auto [q,r] = Fit(u).suggest();
                assert(abs(q) <= scale/10 && abs(r) <= scale/10);
                for (int i = 0; i < u.count; ++i) {
                    enclose(u,u.deg[i],q,r);
                    rectangle(u,u.deg[i],q,r);
                }
                I l = endpoint_score(u,true)+ceiling((q+r)*u.l,n*grid);
                I h = endpoint_score(u,false)+ceiling((q+r)*u.h,n*grid);
                if (l+h >= 2*hinge[n][m] || max(l,h) > 2*scale) l = h = hinge[n][m];
                parent[m][k] = max(l,parent[m][k]);
                parent[m][k+1] = max(h,parent[m][k+1]);
            }
        }
    }
    printf("Cells %lld   rectangles %lld   splits %lld\n",cells,rectangles,splits);
    printf("Final grid");
    for (int k = 0; k <= grid; ++k) printf(" %lld",parent[M][k]);
    puts("");
}
}

int main() {
    threshold = 51;
    grid = 16;
    hinge_table();
    exact_hinges();
    graph_bounds();
    audit_grid();
}
