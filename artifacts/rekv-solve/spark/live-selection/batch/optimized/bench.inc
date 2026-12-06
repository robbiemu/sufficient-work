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
