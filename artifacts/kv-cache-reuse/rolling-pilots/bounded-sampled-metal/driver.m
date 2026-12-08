#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { WIDTH=128, HEADS=4, STRIPES=64, SPARSE_LIMIT=2048 };
static id<MTLDevice> device;
static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> reduce_pipeline, finish_pipeline;
static id<MTLBuffer> val, indices, sparse_weights, full_weights, parts, output;
static unsigned capacity, published;
static char namebuf[256];
struct Shape { unsigned count, heads, stripes, gather; };

const char *init_gpu(const char *metal_source, unsigned max_rows) {
    @autoreleasepool {
        device=MTLCreateSystemDefaultDevice();
        if(!device) { fprintf(stderr,"No Metal device\n"); return NULL; }
        NSError *error=nil;
        NSString *source=[NSString stringWithContentsOfFile:[NSString stringWithUTF8String:metal_source] encoding:NSUTF8StringEncoding error:&error];
        MTLCompileOptions *options=[MTLCompileOptions new];
        options.mathMode=MTLMathModeSafe;
        id<MTLLibrary> lib=[device newLibraryWithSource:source options:options error:&error];
        if(!lib){fprintf(stderr,"%s\n",error.description.UTF8String); return NULL;}
        reduce_pipeline=[device newComputePipelineStateWithFunction:[lib newFunctionWithName:@"partial"] error:&error];
        finish_pipeline=[device newComputePipelineStateWithFunction:[lib newFunctionWithName:@"finish"] error:&error];
        queue=[device newCommandQueue];
        capacity=max_rows;
        val=[device newBufferWithLength:max_rows*WIDTH*2 options:MTLResourceStorageModeShared];
        indices=[device newBufferWithLength:SPARSE_LIMIT*4 options:MTLResourceStorageModeShared];
        sparse_weights=[device newBufferWithLength:SPARSE_LIMIT*HEADS*8 options:MTLResourceStorageModeShared];
        full_weights=[device newBufferWithLength:max_rows*HEADS*8 options:MTLResourceStorageModeShared];
        parts=[device newBufferWithLength:STRIPES*HEADS*(WIDTH+1)*8 options:MTLResourceStorageModeShared];
        output=[device newBufferWithLength:HEADS*WIDTH*4 options:MTLResourceStorageModeShared];
        if(!reduce_pipeline || !finish_pipeline || !queue || !val || !indices || !sparse_weights || !full_weights || !parts || !output) return NULL;
        snprintf(namebuf,sizeof(namebuf),"%s",device.name.UTF8String);
        return namebuf;
    }
}
int publish_values(const uint16_t *rows, unsigned count, unsigned start) {
    if (start != published || count > capacity-start) return -1;
    memcpy((uint16_t*)val.contents+start*WIDTH, rows, count*WIDTH*2);
    published+=count;
    return 0;
}
size_t allocated(void){ return device.currentAllocatedSize; }
int emit(const uint32_t *ids, const float *split_weights, unsigned count, unsigned heads,
         unsigned gather, float *result, double *gpu_us) {
    @autoreleasepool {
        if(!count || !heads || heads>HEADS || count>published || (gather && count>SPARSE_LIMIT)) return -1;
        if(gather) {
            for(unsigned r=0; r<count; ++r) if(ids[r]>=published) return -2;
            memcpy(indices.contents,ids,count*4);
        }
        id<MTLBuffer> w = gather ? sparse_weights : full_weights;
        memcpy(w.contents,split_weights,count*heads*8);
        struct Shape sh={count,heads,MIN(STRIPES,(count+31)/32),gather};
        id<MTLCommandBuffer> c=[queue commandBuffer];
        id<MTLComputeCommandEncoder> e=[c computeCommandEncoder];
        [e setComputePipelineState:reduce_pipeline];
        [e setBuffer:val offset:0 atIndex:0];
        [e setBuffer:indices offset:0 atIndex:1];
        [e setBuffer:w offset:0 atIndex:2];
        [e setBuffer:parts offset:0 atIndex:3];
        [e setBytes:&sh length:sizeof(sh) atIndex:4];
        [e dispatchThreadgroups:MTLSizeMake(4,heads,sh.stripes) threadsPerThreadgroup:MTLSizeMake(32,8,1)];
        [e endEncoding];
        e=[c computeCommandEncoder];
        [e setComputePipelineState:finish_pipeline];
        [e setBuffer:parts offset:0 atIndex:0];
        [e setBuffer:output offset:0 atIndex:1];
        [e setBytes:&sh length:sizeof(sh) atIndex:2];
        [e dispatchThreads:MTLSizeMake(WIDTH,heads,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
        [e endEncoding];
        [c commit]; [c waitUntilCompleted];
        if(c.status!=MTLCommandBufferStatusCompleted){fprintf(stderr,"%s\n",c.error.description.UTF8String); return -3;}
        memcpy(result,output.contents,heads*WIDTH*4);
        *gpu_us=(c.GPUEndTime-c.GPUStartTime)*1e6;
        return 0;
    }
}
