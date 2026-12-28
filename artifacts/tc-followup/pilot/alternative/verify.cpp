#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>

#ifdef NDEBUG
#error "The certificate requires assertions."
#endif

namespace {
using namespace std;
using I = long long;
using Wide = __int128;
constexpr int N = 64, M = 505, K = 32, L = 96;
constexpr I scale = 1000000000;
constexpr int max_grid = 96;
int threshold, grid;

constexpr int c2(int n) { return n * (n - 1) / 2; }
I up(I a, I b) {
    assert(b > 0);
    return a / b + (a % b > 0);
}
I choose[N+1][N+1], hinge[N+1][M+1];
I base, rejected;
void hinge_table() {
    static I v[2][K+1][M+1][L+1];
    for (int i = 0; i <= N; ++i) {
        choose[i][0] = 1;
        for (int j = 1; j <= i; ++j)
            choose[i][j] = choose[i-1][j-1] + choose[i-1][j];
        auto &a = v[1-(i&1)], &b = v[i&1];
        for (int j = max(0, i - K); j <= min(i,K); ++j)
            for (int m = 0; m <= min(c2(i),M); ++m) {
                for (int r = 0; r <= L; ++r) {
                    I &h = b[j][m][r];
                    if (j <= 1 || m == 0) h = r*scale;
                    else if (j == i) h = max(0,r-m)*scale;
                    else {
                        int z = m-i+1, s = max(0,r-j+1);
                        I x = m <= c2(i-1) ? (i-j)*a[j][m][r] + j*a[j-1][m][r] : 0;
                        I y = z >= 0 ? (i-j)*a[j][z][r] + j*a[j-1][z][s] : 0;
                        h = up(max(x,y),i);
                    }
                }
                if (j == K) {
                    I result = scale;
                    for (int r = threshold+1; r <= L; ++r)
                        result = min(result,up(b[j][m][r],r-threshold));
                    hinge[i][m] = result;
                }
            }
    }
    base = v[N&1][K][M][61];
}

I deficit(int h, int s) {
    // The implementation only uses h from 2 to 32.
    int b = N-h;
    I den = I(h)*(h-1)*b*(b-1);
    Wide total = 0;
    for (int k = 0; k <= h; ++k) {
        I a = I(k)*(K-k)*(h-1)*(b-1);
        I c = I(k)*(k-1)*b*(b-1);
        I d = I(K-k)*(K-k-1)*h*(h-1);
        I f = c-2*a+d;
        int e = f >= 0 ? min(c2(h),s/2) : max({0,s-M,(s-h*b+1)/2});
        I mu = M*d+(a-d)*s+f*e;
        total += Wide(choose[h][k])*choose[b][K-k]*max<I>(0,threshold*den-mu);
    }
    return I(total*scale/(Wide(choose[N][K])*den));
}

int prefix_cap() {
    static int cap[N+1], prev[2*M+1][N], next[2*M+1][N];
    for (int i = 0; i <= N; ++i) {
        cap[i] = min({i*(N-1),M+c2(i),2*M});
        if (i >= 2 && i <= 32)
            while (cap[i] > 0) {
                I bound = up(base - deficit(i,cap[i]),61-threshold);
                if (bound*20 > scale) break;
                rejected = max(rejected,bound);
                --cap[i];
            }
    }
    printf("Degree prefix caps");
    for (int i = 5; i <= 14; ++i) printf(" %d",cap[i]);
    puts("");
    printf("Upper risk for excluded prefixes   %lld\n",rejected);
    constexpr int p = 6, penalty = 21, none = -10000000;
    for (auto &row : prev) fill(row,row+N,none);
    prev[0][N-1] = penalty*p*(N-1);
    for (int i = 1; i <= N; ++i) {
        for (auto &row : next) fill(row,row+N,none);
        for (int s = 0; s <= cap[i-1]; ++s) {
            int best = none;
            for (int d = N-1; d >= 0; --d) {
                best = max(best,prev[s][d]);
                if (best > none && s+d <= cap[i] && s+d*(N-i+1) >= 2*M)
                    next[s+d][d] = best+d*d-penalty*(i<=p ? d : max(0,p-d));
            }
        }
        for (int s = 0; s <= cap[i]; ++s)
            copy(next[s],next[s]+N,prev[s]);
    }
    return *max_element(prev[2*M],prev[2*M]+N);
}

// Upper and lower bounds for the sum of squared degrees.
int low[N+1][M+1], high[N+1][M+1], top[N+1][M+1][N+1];
void graph_bounds() {
    for (int n = 1; n <= N; ++n)
        for (int m = 0; m <= min(c2(n),M); ++m) {
            int q = 2*m/n;
            low[n][m] = n*q*q + (2*q+1)*(2*m-n*q);
            for (int d = 0; d <= n; ++d) {
                int z = m-n+1;
                int a = m <= c2(n-1) ? top[n-1][m][min(d,n-1)] : -1;
                int b = z >= 0 ? top[n-1][z][max(d-1,0)]
                                   + n*(n-1)+4*z+(d?2*(n+d-2):0) : -1;
                top[n][m][d] = max(a,b);
            }
            high[n][m] = top[n][m][0];
        }
}

// Integer sample bounds at adjacent populations.
I table[2][M+1][max_grid+1];
I (*parent)[max_grid+1], (*child)[max_grid+1];

struct Degree {
    int d, A, B;
    I left, right;
    double price[2], change[2], score, slope;
};

struct Cell {
    int n,m,l,h,count = 0;
    Degree deg[N];
    Cell(int n, int m, int l, int h) : n(n),m(m),l(l),h(h) {
        for (int d = max(0,m-c2(n-1)); d <= min(n-1,m); ++d) {
            int z = m-d, b = n-1-d, total = 2*m-d;
            if (l > grid*(top[n-1][z][d]+d*d+d)) continue;
            int A = max({d,m-c2(b),total-b*(n-2)});
            int B = min({d*(n-1),m+c2(d),total});
            I diff = I(h-grid*d*d)*(n-1) - I(grid)*total*total;
            if (diff < 0) continue;
            I rad = diff*d*b/grid;
            I root = I(sqrt(double(rad)));
            assert(root*root <= rad && (root+1)*(root+1) > rad);
            A = max<I>(A,up(d*total-root,n-1));
            B = min<I>(B,(d*total+root)/(n-1));
            if (A > B || grid*(low[n-1][z]+d*d-d+2*A) > h
                      || grid*(high[n-1][z]+d*d-d+2*B) < l) continue;
            deg[count++] = {d,A,B,0,0,{},{},0,0};
        }
    }
};

// Only a proposal. Correctness is independent of this optimization.
struct Fit {
    Cell &u;
    double mu,nu,best = 1.,q = 0.,r = 0.;
    struct Eval { double y,d,s; };
    explicit Fit(Cell &cell) : u(cell) {
        mu = 2.*u.m/u.n;
        nu = (u.l+u.h)/(2.*grid*u.n);
        for (int j = 0; j < u.count; ++j) {
            auto &v = u.deg[j];
            int z = u.m-v.d, lo = low[u.n-1][z], hi = high[u.n-1][z];
            double C = nu*u.n - v.d*(v.d-1);
            double a = clamp((C-hi)/2,double(v.A),double(v.B));
            double b = clamp((C-lo)/2,double(v.A),double(v.B));
            v.change[0] = nu-a;
            v.change[1] = nu-b;
            for (int i = 0; i < 2; ++i) {
                double w = C - 2*(i ? b : a);
                double x = hi > lo ? clamp((w-lo)*grid/(hi-lo),0.,double(grid)) : 0.;
                int k = min(int(x),grid-1);
                v.price[i] = (child[z][k]+(x-k)*(child[z][k+1]-child[z][k]))/scale;
            }
        }
    }

    Eval eval(double x,double y) {
        double s[N];
        int hull[N], len = 0;
        for (int i = 0; i < u.count; ++i) {
            int d = u.deg[i].d;
            s[i] = u.deg[i].score - x*d*d;
            while (len >= 2) {
                int j = hull[len-2], k = hull[len-1];
                if ((s[k]-s[j])*(d-u.deg[k].d) > (s[i]-s[k])*(u.deg[k].d-u.deg[j].d)) break;
                --len;
            }
            hull[len++] = i;
        }
        int i = 0;
        while (i+1 < len && u.deg[hull[i+1]].d < mu) ++i;
        auto &a = u.deg[hull[i]], &b = u.deg[hull[min(i+1,len-1)]];
        double p = a.d == b.d ? 1 : (b.d-mu)/(b.d-a.d);
        double slope = nu - p*a.d*a.d - (1-p)*b.d*b.d;
        double score = x*slope + p*a.score+(1-p)*b.score;
        if (score < best && abs(x) < .05 && abs(y) < .05) {
            best = score;
            q = x;
            r = y;
        }
        return {score,slope,p*a.slope+(1-p)*b.slope};
    }

    Eval inner(double y) {
        for (int i = 0; i < u.count; ++i) {
            auto &v = u.deg[i];
            double a = v.price[0]+y*v.change[0], b = v.price[1]+y*v.change[1];
            v.score = max(a,b);
            v.slope = v.change[b>a];
            int z = u.m-v.d, lo = low[u.n-1][z], hi = high[u.n-1][z];
            if (lo == hi || v.change[0] <= v.change[1]) continue;
            double C = nu*u.n - v.d*(v.d-1);
            double t = (C-2*(nu-v.change[1])-lo)*grid/(hi-lo);
            for (int k = max(0,int(t)+1); k <= grid; ++k) {
                double delta = nu-(C-lo-(hi-lo)*k/double(grid))/2;
                if (delta >= v.change[0]) break;
                double w = child[z][k]/double(scale) + y*delta;
                if (w > v.score) {
                    v.score = w;
                    v.slope = delta;
                }
            }
        }
        Eval zero = eval(0,y);
        if (abs(zero.d) < 1e-8) return zero;
        double a = zero.d > 0 ? -1. : 0., b = zero.d > 0 ? 0. : 1.;
        Eval l = a ? eval(a,y) : zero, h = b ? eval(b,y) : zero;
        for (int j = 0; j < 18 && h.d-l.d > 1e-8; ++j) {
            double t = (l.y-l.d*a-h.y+h.d*b)/(h.d-l.d);
            Eval v = eval(t,y);
            if (v.y <= l.y+l.d*(t-a)+1e-11)
                return {v.y,0.,(h.d*l.s-l.d*h.s)/(h.d-l.d)};
            if (abs(v.d) < 1e-8) return v;
            if (v.d > 0) { b = t; h = v; }
            else { a = t; l = v; }
        }
        return l.y < h.y ? l : h;
    }

    pair<I,I> suggest() {
        Eval zero = inner(0);
        if (abs(zero.s) > 1e-8 && zero.y > 1e-10) {
            double a = zero.s > 0 ? -.001 : 0., b = zero.s > 0 ? 0. : .001;
            Eval l = a ? inner(a) : zero, h = b ? inner(b) : zero;
            for (int j = 0; j < 12 && l.s < -1e-8 && h.s > 1e-8; ++j) {
                double t = (l.y-l.s*a-h.y+h.s*b)/(h.s-l.s);
                Eval v = inner(t);
                if (v.y <= l.y+l.s*(t-a)+1e-9) break;
                if (v.s > 0) { b = t; h = v; }
                else { a = t; l = v; }
            }
        }
        return {llround(q*scale),llround(r*scale)};
    }
};

I interpolate(int z, int lo, int step, int w) {
    if (w <= lo || !step) return child[z][0];
    if (w >= lo+grid*step) return child[z][grid];
    int j = (w-lo)/step, x = w-lo-j*step;
    return up(child[z][j]*(step-x)+child[z][j+1]*x,step);
}

// Bound both endpoints of an affine majorant for one removed degree.
void enclose(const Cell &u, Degree &v, I q, I r) {
    int d = v.d, z = u.m-d, C = grid*d*(d-1);
    int lo = grid*low[u.n-1][z], step = high[u.n-1][z] - low[u.n-1][z];
    int A = v.A, B = v.B, l = u.l, h = u.h;
    int first = step ? max(0,(l-C-2*grid*B-lo)/step) : 0;
    int last = step ? min(grid,(h-C-2*grid*A-lo)/step) : 0;
    auto endpoint = [&](int w) {
        I bound = max(interpolate(z,lo,step,w-C-2*grid*A)-r*A,
                      interpolate(z,lo,step,w-C-2*grid*B)-r*B);
        for (int j = first; j <= last; ++j) {
            int twice = w-C-lo-j*step;
            if (twice >= 2*grid*A && twice <= 2*grid*B)
                bound = max(bound,child[z][j]+up(-r*twice,2*grid));
        }
        return bound;
    };
    I x = endpoint(l), y = endpoint(h), gap = 0;
    for (int j = first; j <= last; ++j) for (int a : {A,B}) {
        int w = C+2*grid*a+lo+j*step;
        if (w >= l && w <= h)
            gap = max(gap,child[z][j]-r*a+up(-x*(h-w)-y*(w-l),h-l));
    }
    v.left = x+gap-q*d*d;
    v.right = y+gap-q*d*d;
}

I one_mean(const Cell &u, bool left) {
    int size = 0, x[N];
    I y[N];
    for (int i = 0; i < u.count; ++i) {
        const Degree &a = u.deg[i];
        int d = a.d;
        I v = left ? a.left : a.right;
        while (size >= 2) {
            int j = size-2, k = size-1;
            if ((y[k]-y[j])*(d-x[k]) > (v-y[k])*(x[k]-x[j])) break;
            --size;
        }
        x[size] = d;
        y[size++] = v;
    }
    int j = 0;
    while (u.n*x[j] < 2*u.m) ++j;
    if (!j || u.n*x[j] == 2*u.m) return y[j];
    return up((u.n*x[j]-2*u.m)*y[j-1]+(2*u.m-u.n*x[j-1])*y[j],
              u.n*(x[j]-x[j-1]));
}

void certify(Cell &u,int k) {
    int n = u.n, m = u.m;
    if (!u.count || n*u.deg[0].d > 2*m || n*u.deg[u.count-1].d < 2*m) return;
    auto [q,r] = Fit(u).suggest();
    assert(abs(q) <= scale/10 && abs(r) <= scale/10);
    for (int i = 0; i < u.count; ++i) enclose(u,u.deg[i],q,r);
    I a = one_mean(u,true) + up((q+r)*u.l,grid*n);
    I b = one_mean(u,false) + up((q+r)*u.h,grid*n);
    I cap = hinge[n][m];
    if (a+b >= 2*cap || max(a,b) > 2*scale) a = b = cap;
    parent[m][k] = max(parent[m][k],a);
    parent[m][k+1] = max(parent[m][k+1],b);
}

// Exhaust the six-vertex graphs using a deliberately uneven successor table.
void small() {
    constexpr int n = 6;
    parent = table[0];
    child = table[1];
    for (int m = 0; m <= c2(n-1); ++m)
        for (int k = 0; k <= grid; ++k)
            child[m][k] = scale * ((7*m+11*k+13*m*k)%23) / 23;
    int extrema[c2(n)+1][n+1] = {};
    int cases = 0;
    for (int mask = 0; mask < (1 << c2(n)); ++mask) {
        int a[n][n] = {}, d[n] = {}, sorted[n], m = 0, bit = 0, w = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < i; ++j)
            if ((mask >> bit++) & 1) {
                a[i][j] = a[j][i] = 1;
                ++d[i]; ++d[j]; ++m;
            }
        for (int i = 0; i < n; ++i) w += d[i]*d[i];
        copy(d,d+n,sorted);
        sort(sorted,sorted+n);
        for (int j = 0, score = w; j <= n; ++j) {
            extrema[m][j] = max(extrema[m][j],score);
            if (j < n) score += 2*sorted[n-1-j];
        }
        int step = high[n][m]-low[n][m];
        if (!step) continue;
        int k = min(grid-1,(w-low[n][m])*grid/step);
        int start = grid*low[n][m]+k*step;
        Cell u(n,m,start,start+step);
        Wide total = 0, denom = 1;
        for (int i = 0; i < n; ++i) {
            int sum = 0, sub = 0;
            for (int j = 0; j < n; ++j) if (i != j) {
                sum += a[i][j]*d[j];
                int y = d[j]-a[i][j];
                sub += y*y;
            }
            bool found = false;
            for (int j = 0; j < u.count; ++j) {
                const auto &v = u.deg[j];
                if (v.d == d[i] && v.A <= sum && sum <= v.B) found = true;
            }
            assert(found && sub == w-d[i]*d[i]+d[i]-2*sum);
            int z = m-d[i], width = high[n-1][z]-low[n-1][z];
            int w0 = grid*(sub-low[n-1][z]);
            assert(w0 >= 0 && w0 <= grid*width);
            width = max(1,width);
            int t = min(grid-1,w0/width), y = w0-width*t;
            total = total*width + denom*((width-y)*child[z][t]+y*child[z][t+1]);
            denom *= width;
        }
        hinge[n][m] = scale;
        parent[m][k] = parent[m][k+1] = 0;
        certify(u,k);
        I y = grid*w-start;
        I numerator = (step-y)*parent[m][k]+y*parent[m][k+1];
        assert(denom*n*numerator >= step*total);
        ++cases;
    }
    for (int m = 0; m <= c2(n); ++m) for (int d = 0; d <= n; ++d)
        assert(extrema[m][d] == top[n][m][d]);
    printf("Six-vertex graphs %d   nonconstant intervals %d\n",1<<c2(n),cases);
}

I run(int max_w) {
    for (int n = K; n <= N; ++n) {
        parent = table[n&1];
        child = table[1-(n&1)];
        for (int m = max(0,M-c2(N)+c2(n)); m <= min(c2(n),M); ++m) {
            int start = grid*low[n][m], step = high[n][m]-low[n][m];
            fill(parent[m],parent[m]+grid+1,m <= threshold ? scale : 0);
            if (m <= threshold || m > threshold+c2(n)-c2(K)) continue;
            assert(step > 0);
            for (int k = 0; k < grid; ++k) {
                Cell u(n,m,start+k*step,start+(k+1)*step);
                certify(u,k);
            }
        }
    }
    int start = grid*low[N][M], step = high[N][M]-low[N][M];
    I bound = 0, all = 0;
    printf("Final grid");
    for (int k = 0; k <= grid; ++k) {
        I v = parent[M][k];
        printf(" %lld",v);
        all = max(all,v);
        if (start+k*step <= max_w*grid) bound = max(bound,v);
    }
    puts("");
    if (max_w*grid > start && max_w < high[N][M]) {
        child = parent;
        bound = max(bound,interpolate(M,start,step,max_w*grid));
    }
    printf("Bounds at W up to %d and at all W   %lld  %lld   scale %lld\n",max_w,bound,all,scale);
    return bound;
}
}

int main(int argc,char **argv) {
    threshold = argc > 1 ? atoi(argv[1]) : 49;
    grid = argc > 2 ? atoi(argv[2]) : 16;
    assert(threshold >= 49 && threshold <= 57 && grid > 0 && grid <= max_grid);
    hinge_table();
    graph_bounds();
    printf("Cutoff %d   intervals %d   hinge at 61 %lld\n",threshold,grid,base);
    small();
    int wcap = prefix_cap();
    I result = run(wcap);
    printf("Overall upper risk   %lld / %lld\n",max(result,rejected),scale);
    if (threshold == 49 && grid == 16) assert(20*max(result,rejected) < scale);
    return 0;
}
