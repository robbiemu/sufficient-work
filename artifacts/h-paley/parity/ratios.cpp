// One restored triple level at a time. Parallel edges in different parts are
// separate, even when the integer values of their coordinates coincide.
#include "panel.hpp"
#include <limits>

using Parts = std::array<int,3>;
using Edges = std::vector<Parts>;

struct Sweep : Field {
    using Field::Field;
    Labels deg, start, cursor, events, links, touched;
    Edges edges;
    std::vector<unsigned char> live;
    std::vector<U> totals;
    int groups=0, longest=0, peak=0, attaining=0, dmax=0;

    void add(int x, int y){
        if(chi[(q+y-x)%q]<0) std::swap(x,y);
        int a=U(y)*inv[x]%q, b=U(y-1)*inv[x-1]%q, c=U(b)*inv[a]%q;
        edges.push_back({a,b+q,c+2*q});
        for(int v: edges.back()){
            int r=v%q;
            check(r>1 && chi[r]==1 && chi[r-1]==1, "ratio signs");
            if(deg[v]++==0) touched.push_back(v);
        }
    }

    struct Result { int left=0, subset=0, neighbors=0; };
    Labels owner, load;
    std::vector<U> exact;
    int mmax=0, witness=0;

    // A peeled edge can stay with the vertex that removed it. No such
    // vertex touches the surviving core, so the core has its full capacity.
    // On the core run Hopcroft-Karp against d slots per vertex. Use the
    // first d indices of each adjacency block (core degrees exceed d).
    Result match(int d){
        int n=int(edges.size());
        for(int v:touched) check(deg[v]==0 || deg[v]>d,"core degree");
        Labels mate(links.size(),-1), slot(n,-1), dist(n), queue, path;
        for(;;){
            queue.clear();
            for(int e=0;e<n;e++) if(live[e]){
                dist[e]=(slot[e]<0 ? 0 : -1);
                if(dist[e]==0) queue.push_back(e);
            }
            int depth=n+1;
            for(std::size_t i=0;i<queue.size();i++){
                int e=queue[i];
                if(dist[e]>=depth) break;
                for(int v:edges[e]) for(int j=start[v];j<start[v]+d;j++){
                    int f=mate[j];
                    if(f<0) depth=dist[e]+1;
                    else if(dist[f]<0){
                        dist[f]=dist[e]+1;
                        queue.push_back(f);
                    }
                }
            }
            if(depth==n+1) break;
            int augmented=0;
            // Iterative layered search. Retire each exhausted edge and
            // each edge of a successful path for the rest of this phase.
            for(int root:queue) if(dist[root]==0){
                path.push_back(root);
                while(!path.empty()){
                    int e=path.back(), s=-1;
                    for(int v:edges[e]){
                        for(int j=start[v];j<start[v]+d;j++){
                            int f=mate[j];
                            if(f<0 ? dist[e]+1==depth : dist[f]==dist[e]+1 && dist[f]<depth){
                                s=j;
                                break;
                            }
                        }
                        if(s>=0) break;
                    }
                    if(s<0){
                        dist[e]=-1;
                        path.pop_back();
                    } else if(mate[s]>=0) path.push_back(mate[s]);
                    else while(!path.empty()){
                        int f=path.back();
                        path.pop_back();
                        dist[f]=-1;
                        mate[s]=f;
                        std::swap(slot[f],s);
                        if(s<0) ++augmented;
                    }
                }
            }
            check(augmented>0,"augmenting path");
        }
        // The last unsuccessful BFS gives a Hall witness S. Count its
        // distinct original neighbors, not the artificial slot copies.
        Result r;
        for(int v:touched) load[v]=0;
        for(int e:queue){
            check(live[e] && dist[e]>=0,"Hall subset");
            dist[e]=-1; // require each member exactly once
            ++r.subset;
            for(int v:edges[e]) if(!load[v]++) ++r.neighbors;
        }
        for(int e=0;e<n;e++) if(live[e]){
            owner[e]=-1;
            if(slot[e]<0) ++r.left;
            else for(int v:edges[e])
                if(start[v]<=slot[e] && slot[e]<start[v]+d) owner[e]=v;
        }
        check(U(r.subset)==U(d)*r.neighbors+r.left,"Hall deficiency");
        return r;
    }

    // Recount the assignment directly on the original graph.
    void verify(int d,int left){
        for(int v:touched) load[v]=0;
        for(int e=0;e<int(edges.size());e++){
            int v=owner[e];
            if(v<0){ --left; continue; }
            const auto& a=edges[e];
            check(v==a[0] || v==a[1] || v==a[2],"owner incidence");
            check(++load[v]<=d,"owner capacity");
        }
        check(left==0,"assignment size");
    }

    void test(const Labels& all,bool detail,bool matching){
        Labels xs;
        for(int x:all) if(chi[x]==1 && chi[x-1]==1) xs.push_back(x);
        if(xs.empty()) return;
        int n=int(xs.size()), t=8*I[xs.front()]+7-q;
        ++groups;
        longest=std::max(longest,n);
        check(U(n)*n*3/2 < std::numeric_limits<int>::max(), "incidences");
        edges.clear();
        touched.clear();
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) add(xs[i],xs[j]);
        int count=int(edges.size()), size=0, high=0;
        for(int v:touched){
            start[v]=cursor[v]=size;
            high=std::max(high,deg[v]);
            size+=deg[v];
        }
        peak=std::max(peak,high);
        check(size==3*count && count==n*(n-1)/2,"edge count");
        links.resize(size);
        live.assign(count,1);
        for(int i=0;i<count;i++) for(int v:edges[i]) links[cursor[v]++]=i;
        int left=count, d=0;
        std::vector<Result> opt;
        if(matching){
            owner.assign(count,-1);
            opt.push_back({count,0,0});
        }
        if(detail) std::cout<<"level "<<q<<' '<<t<<' '<<n<<' '<<high<<' '<<count;
        while(left){
            if(int(totals.size())<=d) totals.resize(d+1);
            totals[d]+=left;
            events.clear();
            ++d;
            check(d<=high,"peel depth");
            for(int v:touched) if(deg[v]==d) events.push_back(v);
            while(!events.empty()){
                int v=events.back();
                events.pop_back();
                for(int j=start[v];j<cursor[v];j++){
                    int e=links[j];
                    if(!live[e]) continue;
                    --left;
                    live[e]=0;
                    if(matching) owner[e]=v;
                    for(int u:edges[e]) if(--deg[u]==d) events.push_back(u);
                }
            }
            if(detail) std::cout<<' '<<left;
            if(matching && opt.back().left){
                auto r=left ? match(d) : Result{};
                check(r.left<=left && r.left<=opt.back().left,"matching residual");
                verify(d,r.left);
                opt.push_back(r);
            }
        }
        if(detail) std::cout<<'\n';
        for(int v:touched) check(!deg[v],"unpeeled");
        if(d>dmax){ dmax=d; attaining=t; }
        if(matching){
            int m=int(opt.size())-1;
            if(m>mmax){ mmax=m; witness=t; }
            if(int(exact.size())<m) exact.resize(m);
            for(int i=0;i<m;i++) exact[i]+=opt[i].left;
            if(detail){
                std::cout<<"owner "<<q<<' '<<t<<' '<<n<<' '<<high;
                for(auto r:opt) std::cout<<' '<<r.left;
                std::cout<<'\n';
                for(int i=1;i<m;i++)
                    std::cout<<"hall "<<q<<' '<<t<<' '<<i<<' '<<opt[i].subset
                             <<' '<<opt[i].neighbors<<' '<<opt[i].left<<'\n';
            }
        }
    }
    void run(bool detail,bool matching){
        if(matching) load.resize(3*q);
        deg.resize(3*q);
        start.resize(3*q);
        cursor.resize(3*q);
        for(const auto& all:levels) test(all,detail,matching);
        std::cout<<"ratio "<<q<<' '<<groups<<' '<<longest<<' '<<peak<<' '<<dmax<<' '<<attaining;
        for(auto s:totals) std::cout<<' '<<s;
        std::cout<<'\n';
        if(matching){
            std::cout<<"match "<<q<<' '<<groups<<' '<<longest<<' '<<peak<<' '<<mmax<<' '<<witness;
            for(auto s:exact) std::cout<<' '<<s;
            std::cout<<'\n';
        }
    }
};

int main(int argc, char** argv){
    int arg=1;
    bool detail=false, matching=false;
    while(arg<argc){
        std::string option=argv[arg];
        if(option=="--details") detail=true;
        else if(option=="--match") matching=true;
        else break;
        ++arg;
    }
    bool sweep=arg<argc && std::string(argv[arg])=="--sweep";
    if(sweep) ++arg;
    auto field=[&](int q,bool optional){
        check(q>3 && q<=524287 && q%4==3,"expected 7 <= prime <= 524287, 3 (mod 4)");
        for(int i=3;i*i<=q;i+=2) if(q%i==0){ check(optional,"not prime"); return; }
        Sweep(q).run(detail,matching);
    };
    if(sweep){
        check(argc==arg+2,"--sweep lo hi");
        int lo=std::stoi(argv[arg]), hi=std::stoi(argv[arg+1]);
        check(7<=lo && lo<hi && hi<=524288,"range");
        for(int q=lo;q<hi;q++) if(q%4==3) field(q,true);
    } else {
        check(arg<argc,"expected field sizes");
        for(;arg<argc;arg++) field(std::stoi(argv[arg]),false);
    }
}
