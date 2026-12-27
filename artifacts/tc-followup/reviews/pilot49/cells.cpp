// Use the pinned code to propose certificates and test their inequalities.
#define main original_main
#include "../../pilot/alternative/verify.cpp"
#undef main

// Count hinge sums without normalizing or rounding at intermediate states.
void check_hinges() {
    static Wide sum[2][K+1][M+1][L+1];
    for (int r = 0; r <= L; ++r) sum[0][0][0][r] = r;
    int checks = 0;
    for (int n = 1; n <= N; ++n) {
        auto &old = sum[1-(n&1)], &row = sum[n&1];
        Wide count = 1;
        for (int j = 0; j <= min(K,n); ++j) {
            if (j) count = count*(n-j+1)/j;
            assert(count == choose[n][j]);
            for (int m = 0; m <= min(M,c2(n)); ++m) {
                auto &v = row[j][m];
                fill(v,v+L+1,0);
                for (int d : {0,n-1}) {
                    int z = m-d, shift = d ? j-1 : 0;
                    if (z < 0 || z > c2(n-1)) continue;
                    for (int r = 1; r <= L; ++r) {
                        Wide x = j < n ? old[j][z][r] : 0;
                        if (j && r > shift) x += old[j-1][z][r-shift];
                        v[r] = max(v[r],x);
                    }
                }
                if (j != K) continue;
                bool valid = hinge[n][m] == scale;
                for (int r = 50; r <= L; ++r)
                    valid |= count*hinge[n][m]*(r-49) >= scale*v[r];
                assert(valid);
                ++checks;
                if (n == N && m == M) {
                    assert(scale*v[61] <= count*646650366);
                    printf("Exact hinge sum at 61 %lld   fallback bounds %d\n",I(v[61]),checks);
                }
            }
        }
    }
}

// Mark an arbitrary j-subset, then add a vertex with either marking.
// The maximum marked degree sum over all markings is the top j sum.
void check_extrema() {
    int checks = 0;
    assert(top[0][0][0] == 0);
    for (int n = 1; n <= N; ++n) {
        for (int m = 0; m <= min(M,c2(n)); ++m) {
            int q = 2*m/n, r = 2*m%n;
            assert(low[n][m] == (n-r)*q*q+r*(q+1)*(q+1));
            assert(high[n][m] == top[n][m][0]);
            for (int add : {0,1}) {
                int d = add*(n-1), z = m-d;
                if (z < 0 || z > c2(n-1)) continue;
                for (int j = 0; j < n; ++j) for (int mark : {0,1}) {
                    int gain = d*d+2*mark*d+add*(4*z+n-1+2*j);
                    assert(top[n][m][j+mark] >= top[n-1][z][j]+gain);
                    ++checks;
                }
            }
        }
    }
    printf("Marked degree transitions %d\n",checks);
}

// Minimize the two-group sum of squares on any omitted integer interval.
void check_support(const Cell &u) {
    int m = u.m, n = u.n, seen = 0;
    for (int d = 0; d < n; ++d) {
        const Degree *p = seen < u.count && u.deg[seen].d == d ? &u.deg[seen++] : nullptr;
        int z = m-d, b = n-1-d, s = 2*m-d;
        if (z < 0 || z > c2(n-1)) continue;
        if (grid*(top[n-1][z][d]+d*(d+1)) < u.l) continue;
        int min2 = (u.l+grid-1)/grid-d*(d-1)-high[n-1][z];
        int max2 = u.h/grid-d*(d-1)-low[n-1][z];
        if (max2 < 0) continue;
        int a = max({d,m-c2(b),s-b*(n-2),(min2+1)/2});
        int c = min({d*(n-1),m+c2(d),s,max2/2});
        auto exclude = [&](int left, int right) {
            if (left > right) return;
            int t = clamp((d*s+(n-1)/2)/(n-1),left,right);
            I limit = u.h-grid*d*d;
            if (d && b)
                assert(I(grid)*(b*t*t+d*(s-t)*(s-t)) > limit*d*b);
            else
                assert(I(grid)*s*s > limit*(n-1));
        };
        if (!p) exclude(a,c);
        else {
            exclude(a,min(c,p->A-1));
            exclude(max(a,p->B+1),c);
        }
    }
    assert(seen == u.count);
}

// Horizontal sections at fixed child coordinate x, in units of 1/grid.
// The possible parent coordinates are [l,h] intersected with [x+A,x+B].
I vertices = 0;
void check_piece(const Cell &u, const Degree &v, I q, I r) {
    int d = v.d, z = u.m-d, C = grid*d*(d-1);
    int A = C+2*grid*v.A, B = C+2*grid*v.B;
    int start = grid*low[u.n-1][z], width = high[u.n-1][z]-low[u.n-1][z];
    int span = max(1,width), len = u.h-u.l;
    for (int j = 0; j < (width ? grid : 1); ++j) {
        int x0 = start+j*width;
        int first = max(x0,u.l-B), last = min(x0+width,u.h-A);
        if (first > last) continue;
        for (int x : {first,last,u.l-A,u.h-B}) {
            if (x < first || x > last) continue;
            Wide y = child[z][j]*(span-x+x0)+child[z][j+1]*(x-x0);
            for (int w : {max(u.l,x+A),min(u.h,x+B)}) {
                Wide g = Wide(v.left)*(u.h-w)+Wide(v.right)*(w-u.l);
                Wide correction = Wide(q)*d*d*2*grid+Wide(r)*(w-x-C);
                assert((2*grid*g+len*correction)*span >= 2*grid*len*y);
                ++vertices;
            }
        }
    }
}

// Test every one- or two-point distribution with the prescribed mean.
void check_mixtures(const Cell &u, int k, I q, I r) {
    int n = u.n, m = u.m;
    for (int side : {0,1}) {
        auto value = [&](int i) { return side ? u.deg[i].right : u.deg[i].left; };
        Wide budget = Wide(parent[m][k+side])*grid*n - Wide(q+r)*(side ? u.h : u.l);
        for (int i = 0; i < u.count; ++i) {
            int a = 2*m-n*u.deg[i].d;
            if (a < 0) break;
            if (!a) assert(budget >= Wide(grid)*n*value(i));
            for (int j = u.count-1; j > i; --j) {
                int b = n*u.deg[j].d-2*m;
                if (b <= 0) break;
                assert(budget*(u.deg[j].d-u.deg[i].d) >=
                       grid*(Wide(b)*value(i)+Wide(a)*value(j)));
            }
        }
    }
}

int main() {
    threshold = 49;
    grid = 16;
    hinge_table();
    graph_bounds();
    check_hinges();
    check_extrema();
    int empty = 0, capped = 0, affine = 0;
    for (int n = K; n <= N; ++n) {
        parent = table[n&1];
        child = table[1-(n&1)];
        for (int m = 0; m <= min(M,c2(n)); ++m) {
            if (M-m > c2(N)-c2(n)) continue;
            fill(parent[m],parent[m]+grid+1,m <= 49 ? scale : 0);
            if (m <= 49 || m-49 > c2(n)-c2(K)) continue;
            int len = high[n][m]-low[n][m];
            assert(len > 0);
            for (int k = 0; k < grid; ++k) {
                int l = grid*low[n][m]+k*len;
                Cell u(n,m,l,l+len);
                check_support(u);
                if (!u.count || u.deg[0].d*n > 2*m || u.deg[u.count-1].d*n < 2*m) {
                    ++empty;
                    continue;
                }
                certify(u,k);
                if (min(parent[m][k],parent[m][k+1]) >= hinge[n][m]) {
                    ++capped;
                    continue;
                }
                auto [q,r] = Fit(u).suggest();
                for (int i = 0; i < u.count; ++i) check_piece(u,u.deg[i],q,r);
                check_mixtures(u,k,q,r);
                ++affine;
            }
        }
    }
    printf("Cells   empty %d   hinge sufficient %d   affine %d   section checks %lld\n",
           empty,capped,affine,vertices);
    int step = high[N][M]-low[N][M], stop = grid*(33780-low[N][M]);
    int j = stop/step, t = stop%step;
    assert(j >= 0 && j < grid);
    auto &v = parent[M];
    I y = (step-t)*v[j]+t*v[j+1];
    I worst = max(*max_element(v,v+j+1),(y+step-1)/step);
    printf("Root interval [%d,%d]   segment %d   endpoint %lld/%d   maximum %lld\n",
           low[N][M],high[N][M],j,y,step,worst);
    assert(worst <= 49863973);
}
