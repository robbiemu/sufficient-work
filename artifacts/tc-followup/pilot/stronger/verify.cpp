// Share the exact degree and hinge tables, cell enclosure and coefficient search.
#define main earlier_replay_main
#include "../alternative/verify.cpp"
#undef main

namespace {
using namespace std;

I seven() {
    // U is the number of residual edges on a uniform 31 of 57 draw.
    // The variance numerator has common denominator C(57,2)^2 C(57,3) C(57,4).
    const I a = choose[57][2], b = choose[57][3], c = choose[57][4];
    const Wide den = Wide(a)*a*b*c;
    assert(4*85*choose[31][2] >= 99*a);
    for (int m = 85; m <= 94; ++m) {
        I u = m*choose[31][2], v = high[57][m]-2*m;
        Wide var = Wide(u)*(a-u)*b*c
                 + Wide(v)*choose[31][3]*a*a*c
                 + Wide(m*(m-1)-v)*choose[31][4]*a*a*b;
        assert(var <= 317*den);
    }
    // Var(U - missing count) <= 317+81/7 < 329.
    assert(17*19*19 > 16*329);
    Wide num = Wide(18)*choose[57][32]+Wide(7)*17*choose[57][31];
    Wide whole = Wide(18)*choose[64][32];
    I bound = I((num*scale+whole-1)/whole);
    printf("Seven-row upper risk   %lld\n",bound);
    return bound;
}

int prefix_bound() {
    int cap[N+1];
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
    printf("Hinge upper risk for excluded prefixes   %lld\n",rejected);
    rejected = max(rejected,seven());
    cap[7] = min(cap[7],431);
    printf("Degree prefix caps");
    for (int i = 5; i <= 14; ++i) printf(" %d",cap[i]);
    puts("");
    static int prev[2*M+1][N], next[2*M+1][N];
    constexpr int none = -10000000;
    for (auto &row : prev) fill(row,row+N,none);
    prev[0][N-1] = (13*7+10*11)*(N-1);
    for (int i = 1; i <= N; ++i) {
        for (auto &row : next) fill(row,row+N,none);
        for (int s = 0; s <= cap[i-1]; ++s) {
            int best = none;
            for (int d = N-1; d >= 0; --d) {
                best = max(best,prev[s][d]);
                if (best > none && s+d <= cap[i] && s+d*(N-i+1) >= 2*M)
                    next[s+d][d] = best+d*d-13*(i<=7 ? d : max(0,7-d))
                                            -10*(i<=11 ? d : max(0,11-d));
            }
        }
        for (int s = 0; s <= cap[i]; ++s)
            copy(next[s],next[s]+N,prev[s]);
    }
    return *max_element(prev[2*M],prev[2*M]+N);
}

struct Hull {
    int x[N], size = 0;
    I y[N];

    void add(int d, I v) {
        while (size >= 2) {
            int j = size-2, k = size-1;
            if ((y[k]-y[j])*(d-x[k]) > (v-y[k])*(x[k]-x[j])) break;
            --size;
        }
        x[size] = d;
        y[size++] = v;
    }

    // An upper sum for n entries with degree sum s.
    I bound(int n, int s) const {
        if (!n) return 0;
        int i = 0;
        while (i+1 < size && n*x[i+1] < s) ++i;
        if (n*x[i] == s) return y[i]*n;
        int j = i+1;
        assert(j < size && x[i]*n <= s && x[j]*n >= s);
        return up(y[i]*(x[j]*n-s)+y[j]*(s-x[i]*n),x[j]-x[i]);
    }
};

I split_bound(const Cell &u, bool left, int p, I previous) {
    Hull lo, hi;
    for (int i = 0; i < u.count; ++i) {
        const auto &v = u.deg[i];
        (v.d < p ? lo : hi).add(v.d,left ? v.left : v.right);
    }
    if (!lo.size || !hi.size) return previous;
    int n = u.n, m = u.m, total = 2*m;
    int l = int(up(u.l,grid)), h = u.h/grid;
    int a = hi.x[0], b = hi.x[hi.size-1], z = lo.x[lo.size-1];
    I best = -1000000000000000LL;
    for (int t = 0; t <= n; ++t) {
        int j = n-t;
        int first = max(t*a,total-j*z);
        int last = min({t*b,total-j*lo.x[0],m+c2(t)});
        if (first > last) continue;
        // l <= W <= slope*s + offset.
        int slope = a+b-t-2*z;
        int offset = total*(t+z)+2*z*c2(t)-t*a*b;
        if (slope > 0) first = max(first,int(up(l-offset,slope)));
        else if (slope < 0) last = min(last,int(-up(l-offset,-slope)));
        else if (offset < l) continue;
        if (first > last) continue;
        I square = I(t)*j*(n*h-I(total)*total);
        if (square < 0) continue;
        I root = I(sqrt(double(square)));
        assert(root*root <= square && (root+1)*(root+1) > square);
        last = min(last,int((total*t+root)/n));
        if (first > last) continue;
        auto check = [&](int s) {
            if (first <= s && s <= last)
                best = max(best,hi.bound(t,s)+lo.bound(j,total-s));
        };
        check(first);
        check(last);
        for (int i = 1; i+1 < hi.size; ++i) check(t*hi.x[i]);
        for (int i = 1; i+1 < lo.size; ++i) check(total-j*lo.x[i]);
        if (best >= n*previous) return previous;
    }
    return min(previous,up(best,n));
}

I endpoint(const Cell &u, bool left) {
    Hull hull;
    for (int i = 0; i < u.count; ++i) {
        const auto &v = u.deg[i];
        hull.add(v.d,left ? v.left : v.right);
    }
    int j = 0;
    while (hull.x[j]*u.n < 2*u.m) ++j;
    I value = up(hull.bound(u.n,2*u.m),u.n);
    if (!j || hull.x[j]*u.n == 2*u.m) return value;
    int a = hull.x[j-1], b = hull.x[j];
    for (int p : {(a+b+1)/2,(3*a+b+3)/4,(a+3*b+1)/4,b,a+1})
        value = split_bound(u,left,p,value);
    return value;
}

void step_bound(Cell &u, int k) {
    int n = u.n, m = u.m;
    if (!u.count || n*u.deg[0].d > 2*m || n*u.deg[u.count-1].d < 2*m) return;
    auto [q,r] = Fit(u).suggest();
    assert(abs(q) <= scale/10 && abs(r) <= scale/10);
    for (int i = 0; i < u.count; ++i) enclose(u,u.deg[i],q,r);
    I a = endpoint(u,true) + up((q+r)*u.l,grid*n);
    I b = endpoint(u,false) + up((q+r)*u.h,grid*n);
    I cap = hinge[n][m];
    if (a+b >= 2*cap || max(a,b) > 2*scale) a = b = cap;
    parent[m][k] = max(parent[m][k],a);
    parent[m][k+1] = max(parent[m][k+1],b);
}

void six_vertex_check() {
    constexpr int n = 6;
    int checked = 0;
    for (int mask = 0; mask < (1 << c2(n)); ++mask) {
        int d[n] = {}, bit = 0, m = 0, w = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < i; ++j)
            if ((mask >> bit++) & 1) {
                ++d[i]; ++d[j]; ++m;
            }
        for (int x : d) w += x*x;
        int step = high[n][m]-low[n][m];
        if (!step) continue;
        int k = min(grid-1,grid*(w-low[n][m])/step);
        int l = grid*low[n][m]+k*step;
        Cell u(n,m,l,l+step);
        I score[n];
        for (int i = 0; i < n; ++i)
            score[i] = (7*m+11*k+13*i+23*i*k)%31-15;
        for (int i = 0; i < u.count; ++i) u.deg[i].left = score[u.deg[i].d];
        I actual = 0;
        for (int x : d) actual += score[x];
        for (int p = 1; p < n; ++p)
            assert(n*split_bound(u,true,p,100) >= actual);
        ++checked;
    }
    printf("Six-vertex graphs checked at each of five splits   %d\n",checked);
}

I compute(int max_w) {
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
                step_bound(u,k);
            }
        }
    }
    int start = grid*low[N][M], step = high[N][M]-low[N][M];
    I bound = 0;
    printf("Final grid");
    for (int k = 0; k <= grid; ++k) {
        I v = parent[M][k];
        printf(" %lld",v);
        if (start+k*step <= max_w*grid) bound = max(bound,v);
    }
    puts("");
    child = parent;
    bound = max(bound,interpolate(M,start,step,max_w*grid));
    printf("Bound through W = %d   %lld\n",max_w,bound);
    return bound;
}
}

int main() {
    threshold = 51;
    grid = 16;
    hinge_table();
    graph_bounds();
    printf("Cutoff %d   cells %d   hinge at 61 %lld\n",threshold,grid,base);
    small();
    six_vertex_check();
    int wcap = prefix_bound();
    I result = max(rejected,compute(wcap));
    printf("Overall upper risk   %lld / %lld\n",result,scale);
    assert(20*result < scale);
}
