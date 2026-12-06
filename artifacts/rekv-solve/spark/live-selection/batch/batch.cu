#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#ifdef CPU_ONLY
#define HD
#else
#include <cuda_runtime.h>
#define HD __host__ __device__
#endif

struct Packet {
    uint64_t lane[16];
    double snap[11];
};
struct Actions { uint32_t id[16]; };
struct Fixture { Packet input; Actions fixed,live; };
static_assert(sizeof(Packet)==216 && sizeof(Actions)==64 && sizeof(Fixture)==344);
struct Best {
    int k,mask;
    double slack;
};
struct State {
    Packet a;
    double g[6][16],norm[6][16],req[6],need[6];
    int n,flag,active,lower,upper,one;
    int seq[16];
    double score[16],left[6];
};
constexpr int THREADS=128;
HD int pop(unsigned x) {
#ifdef __CUDA_ARCH__
    return __popc(x);
#else
    return __builtin_popcount(x);
#endif
}
HD int first(unsigned x) {
#ifdef __CUDA_ARCH__
    return __ffs(x)-1;
#else
    return __builtin_ctz(x);
#endif
}
HD unsigned bits(const Packet &a,int offset) {
    unsigned val=0;
    int begin=offset/5;
    for(int i=begin;i<begin+4 && i<16;i++)
        val|=unsigned((a.lane[i]>>11)&31)<<(5*(i-begin));
    return (val>>(offset%5))&65535;
}
HD void unpack(State &s,int tid) {
    int h=tid/16,j=tid%16;
    auto &a=s.a;
    unsigned meta=bits(a,0);
    int n=(meta>>7)&31;
    if(!tid)s.n=n;
    if(j>=n)return;
    uint64_t w=a.lane[j]>>16;
    double v=0;
    if(meta&1u) {
        int h0=(meta>>1)&7, h1=(meta>>4)&7;
        if(h==h0 || h==h1) {
            int p=(h==h0?0:1);
            int ea=int16_t(bits(a,16+16*p))-12;
            int eb=int16_t(bits(a,48+16*p))-12;
            double ca=ldexp(double((w>>(12*p))&4095),ea);
            double cb=ldexp(double((w>>(24+12*p))&4095),eb);
            v=(ca+cb*a.snap[8+p])/(a.snap[10]*a.snap[6+p]);
        }
    } else {
        int code=(w>>(8*h))&255;
        if(code)v=exp2((code-285)/16.);
    }
    s.g[h][j]=v;
}
HD int maximum(const double v[16],int available) {
    int winner=first(available);
    for(unsigned m=available;m;m&=m-1) {
        int j=first(m);
        if(v[j]>v[winner])winner=j;
    }
    return winner;
}
HD void setup(State &s) {
    unsigned all=(1u<<s.n)-1,used=0;
    int nh=0,one=0,low=1,flags=0;
    for(int h=0;h<6;h++) {
        double delta=s.need[h]=s.a.snap[h]-.05;
        if(s.need[h]>s.need[one])one=h;
        double mx=1.e-10;
        for(int j=0;j<s.n;j++)mx=fmax(mx,s.g[h][j]);
        s.req[h]=delta/mx;
        for(int j=0;j<s.n;j++)s.norm[h][j]=s.g[h][j]/mx;
        if(delta<=0)continue;
        nh++;flags|=1<<h;
        int avail=all;
        double sum=0;
        while(avail && sum<s.req[h]) {
            int j=maximum(s.norm[h],avail);
            sum+=s.norm[h][j];avail^=1<<j;
        }
        int count=sum<s.req[h]?s.n+1:pop(all^avail);
        if(count>low)low=count;
        used|=all^avail;
    }
    s.lower=low;
    // Keep every larger set available for roundoff at the feasibility edge.
    s.upper=s.n;
    s.active=nh;s.flag=flags;s.one=one;
}
HD Best prefer(Best a, Best b) {
    if(a.k!=b.k)return a.k<b.k?a:b;
    if(a.slack!=b.slack)return a.slack>b.slack?a:b;
    unsigned diff=unsigned(a.mask^b.mask);
    if(!diff)return a;
    return unsigned(a.mask)&(diff&(~diff+1))?a:b;
}
HD Best vote(const State &s,unsigned lane,unsigned stride) {
    Best best={17,0,-1.e30};
    if(s.active<2 || s.lower>s.n)return best;
    for(unsigned v=lane;v<(1u<<s.n);v+=stride) {
        int k=pop(v);
        if(k<s.lower||k>s.upper||k>best.k)continue;
        double slack=1.e30;
        for(unsigned a=s.flag;a;a&=a-1) {
            int h=first(a);double sum=0;
            for(unsigned x=v;x;x&=x-1)sum+=s.norm[h][first(x)];
            slack=fmin(slack,sum-s.req[h]);
            if(slack<0)break;
        }
        if(slack>=0)best=prefer(best,{k,int(v),slack});
    }
    return best;
}
HD void finish(State &s,Best win,Actions &out) {
    int avail=(1u<<s.n)-1;
    int n=0;
    int *seq=s.seq;
    double *left=s.left,*score=s.score;
    if(s.active<=1) {
        int h=s.one;
        double sum=0;
        do {
            int j=maximum(s.g[h],avail);
            seq[n++]=j;sum+=s.g[h][j];avail^=1<<j;
        } while(avail && sum<s.need[h]);
    } else if(!win.mask) {
        for(int j=0;j<s.n;j++)seq[n++]=j;
        avail=0;
    } else {
        for(int j=0;j<s.n;j++) {
            score[j]=0;
            for(int h=0;h<6;h++)if((s.flag>>h)&1)score[j]+=s.norm[h][j];
        }
        for(int m=win.mask;m;) {
            int j=maximum(score,m);
            seq[n++]=j;m^=1<<j;avail^=1<<j;
        }
    }
    for(int h=0;h<6;h++) {
        double sum=0;for(int i=0;i<n;i++)sum+=s.g[h][seq[i]];
        left[h]=s.need[h]-sum;
    }
    while(avail) {
        double top=left[0];for(int h=1;h<6;h++)top=fmax(top,left[h]);
        for(unsigned m=avail;m;m&=m-1) {
            int j=first(m);
            double clip=0,sat=0;
            for(int h=0;h<6;h++) {
                double d=top>0?left[h]:(left[h]-top)+.00001;
                if(d<=0)continue;
                double a=s.g[h][j]/fmax(d,1.e-10);
                clip+=fmin(a,1.);sat+=a/(1+a);
            }
            score[j]=clip+.001*sat;
        }
        int best=maximum(score,avail);
        avail^=1<<best;seq[n++]=best;
        for(int h=0;h<6;h++)left[h]-=s.g[h][best];
    }
    for(int j=0;j<16;j++)out.id[j]=j<n?unsigned(s.a.lane[seq[j]]&2047):UINT32_MAX;
}
HD uint32_t fixed_id(const Packet &a,int j) {
    unsigned count=(bits(a,0)>>7)&31;
    return unsigned(j)<count?unsigned(a.lane[j]&2047):UINT32_MAX;
}
void testcpu(const Fixture &f,size_t i) {
    unsigned count=(bits(f.input,0)>>7)&31;
    assert(count>0 && count<=16);
    State s;s.a=f.input;
    for(int j=0;j<96;j++)unpack(s,j);
    setup(s);
    Actions out;
    finish(s,vote(s,0,1),out);
    for(int j=0;j<16;j++) {
        if(out.id[j]!=f.live.id[j] || fixed_id(s.a,j)!=f.fixed.id[j]) {
            fprintf(stderr,"CPU mismatch case %zu slot %d actual %u expected %u\n",i,j,out.id[j],f.live.id[j]);
            exit(1);
        }
    }
}
#ifndef CPU_ONLY
template<bool LIVE>
__global__ void select_batch(volatile const Packet *inputs,Actions *outs) {
    __shared__ State s;
    __shared__ Best local[THREADS];
    __shared__ Actions out;
    int t=threadIdx.x;
    if(t<16)s.a.lane[t]=inputs[blockIdx.x].lane[t];
    if(t<11)s.a.snap[t]=inputs[blockIdx.x].snap[t];
    __syncthreads();
    if constexpr(LIVE) {
        if(t<96)unpack(s,t);
        __syncthreads();
        if(!t)setup(s);
        __syncthreads();
        local[t]=vote(s,t,THREADS);
        __syncthreads();
        for(int k=THREADS/2;k;k/=2) {
            if(t<k)local[t]=prefer(local[t],local[t+k]);
            __syncthreads();
        }
        if(!t)finish(s,local[0],out);
        __syncthreads();
        if(t<16)outs[blockIdx.x].id[t]=out.id[t];
    } else {
        if(t<16)outs[blockIdx.x].id[t]=fixed_id(s.a,t);
    }
}
#define CK(expr) do{auto e=(expr);if(e!=cudaSuccess){fprintf(stderr,"line %d %s\n",__LINE__,cudaGetErrorString(e));exit(2);}}while(0)
template<bool LIVE>
void benchmark(std::vector<Fixture> &f,int rounds,int repeat) {
    cudaFuncAttributes attr;CK(cudaFuncGetAttributes(&attr,select_batch<LIVE>));
    printf("{\"kernel\":\"%s\",\"shared\":%zu,\"local_per_thread\":%zu,\"registers_per_thread\":%d}\n",LIVE?"live":"fixed",attr.sharedSizeBytes,attr.localSizeBytes,attr.numRegs);
    constexpr int maxCount=32;
    Packet *inputs;Actions *outputs;
    CK(cudaMalloc(&inputs,maxCount*sizeof(Packet)));
    CK(cudaMalloc(&outputs,maxCount*sizeof(Actions)));
    cudaStream_t stream;
    CK(cudaStreamCreate(&stream));
    cudaEvent_t start,stop;CK(cudaEventCreate(&start));CK(cudaEventCreate(&stop));
    for(size_t index=0;index<f.size()+1;index++) {
        int count=index==f.size()?maxCount:1;
        std::vector<Packet> packets(count);
        std::vector<Actions> wanted(count),got(count);
        for(int n=0;n<count;n++) {
            auto &row=f[count==1?index:n%f.size()];
            packets[n]=row.input;
            wanted[n]=LIVE?row.live:row.fixed;
        }
        CK(cudaMemcpy(inputs,packets.data(),count*sizeof(Packet),cudaMemcpyHostToDevice));
        auto launch=[&](){select_batch<LIVE><<<count,THREADS,0,stream>>>(inputs,outputs);};
        auto check=[&](){
            CK(cudaGetLastError());CK(cudaStreamSynchronize(stream));
            CK(cudaMemcpy(got.data(),outputs,count*sizeof(Actions),cudaMemcpyDeviceToHost));
            if(memcmp(got.data(),wanted.data(),count*sizeof(Actions))) {
                fprintf(stderr,"GPU mismatch case %zu live %d\n",index,int(LIVE));
                exit(3);
            }
        };
        launch();check();
        if(index>=6 && count==1)continue;
        cudaGraph_t graph;cudaGraphExec_t exec;
        CK(cudaStreamBeginCapture(stream,cudaStreamCaptureModeGlobal));
        for(int r=0;r<repeat;r++)launch();
        CK(cudaStreamEndCapture(stream,&graph));CK(cudaGraphInstantiateWithFlags(&exec,graph,0));
        for(int r=0;r<3;r++)CK(cudaGraphLaunch(exec,stream));
        std::vector<float> times;
        for(int run=0;run<rounds;run++) {
            CK(cudaEventRecord(start,stream));
            CK(cudaGraphLaunch(exec,stream));CK(cudaEventRecord(stop,stream));
            CK(cudaEventSynchronize(stop));
            float ms;CK(cudaEventElapsedTime(&ms,start,stop));
            times.push_back(ms*1000/repeat);
        }
        check();
        std::sort(times.begin(),times.end());
        printf("{\"case\":%zu,\"batch\":%d,\"live\":%d,\"rounds\":%d,\"repeat\":%d,\"median_us\":%.6f,\"p95_us\":%.6f}\n",
               index,count,int(LIVE),rounds,repeat,times[rounds/2],times[(95*rounds-1)/100]);
        CK(cudaGraphExecDestroy(exec));CK(cudaGraphDestroy(graph));
    }
    CK(cudaEventDestroy(start));CK(cudaEventDestroy(stop));CK(cudaStreamDestroy(stream));
    CK(cudaFree(inputs));CK(cudaFree(outputs));
}
#endif
int main(int argc,char **argv) {
    if(argc<2)return 1;
    FILE *fp=fopen(argv[1],"rb");if(!fp)return 2;
    std::vector<Fixture> rows;Fixture h;
    size_t count;
    while((count=fread(&h,1,sizeof h,fp))>0) {
        if(count!=sizeof h)return 3;
        testcpu(h,rows.size());rows.push_back(h);
    }
    fclose(fp);if(rows.empty())return 4;
    printf("{\"cpu_cases\":%zu,\"payload_in\":%zu,\"payload_out\":%zu}\n",rows.size(),sizeof(Packet),sizeof(Actions));
#ifndef CPU_ONLY
    int rounds=argc>2?atoi(argv[2]):20;
    int repeat=argc>3?atoi(argv[3]):32;
    if(rounds<1 || repeat<1)return 5;
    benchmark<false>(rows,rounds,repeat);
    benchmark<true>(rows,rounds,repeat);
    printf("{\"gpu_cases\":%zu,\"mismatches\":0}\n",rows.size());
#endif
}
