#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <stdint.h>
#include <stdio.h>

enum { batch = 8, rows = 128, width = 128, heads = 4 };
static id<MTLDevice> dev;
static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> pipeline;
static id<MTLBuffer> slices[5];
static char device_name[256];

static NSString *source = @"#include <metal_stdlib>\n"
"using namespace metal;\n"
"kernel void project(device const float *w [[buffer(0)]],device const float *v [[buffer(1)]],"
"device const float *center [[buffer(2)]],device const uint *shape [[buffer(3)]],"
"device float *out [[buffer(4)]], uint3 p [[thread_position_in_grid]]){"
"uint dim=p.x,head=p.y,slot=p.z,info=shape[slot],n=info&65535u;"
"float dot=0.0f,mass=0.0f;"
"for(uint r=0;r<n;++r){float weight=w[(slot*4+head)*128+r];"
"dot=fma(weight,v[(slot*128+r)*128+dim],dot);"
"if(info>>16)mass+=weight;}"
"if(info>>16)dot=fma(mass,center[slot*128+dim],dot);"
"out[(slot*4+head)*128+dim]=dot;}";

const char *gpu_init(void) {
    @autoreleasepool {
        dev=MTLCreateSystemDefaultDevice();
        if(!dev){fprintf(stderr,"no Metal device\n");return NULL;}
        NSError *e=nil;
        MTLCompileOptions *opt=[MTLCompileOptions new];
        opt.mathMode=MTLMathModeSafe;
        id<MTLLibrary> lib=[dev newLibraryWithSource:source options:opt error:&e];
        if(!lib){fprintf(stderr,"%s\n",e.description.UTF8String);return NULL;}
        pipeline=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"project"] error:&e];
        if(!pipeline){fprintf(stderr,"%s\n",e.description.UTF8String);return NULL;}
        queue=[dev newCommandQueue];
        size_t sizes[5]={batch*heads*rows*4,batch*rows*width*4,batch*width*4,batch*4,batch*heads*width*4};
        for(unsigned i=0;i<5;i++){slices[i]=[dev newBufferWithLength:sizes[i] options:MTLResourceStorageModeShared];if(!slices[i])return NULL;}
        snprintf(device_name, sizeof(device_name), "%s", dev.name.UTF8String);
        return device_name;
    }
}
void *gpu_buffer(unsigned i){return [slices[i] contents];}
size_t gpu_allocated(void){return dev.currentAllocatedSize;}
double gpu_batch(unsigned count){
    @autoreleasepool {
        id<MTLCommandBuffer> c=[queue commandBuffer];
        id<MTLComputeCommandEncoder> enc=[c computeCommandEncoder];
        [enc setComputePipelineState:pipeline];
        for(unsigned i=0;i<5;i++)[enc setBuffer:slices[i] offset:0 atIndex:i];
        [enc dispatchThreads:MTLSizeMake(width,heads,count) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
        [enc endEncoding];[c commit];[c waitUntilCompleted];
        if(c.status!=MTLCommandBufferStatusCompleted){fprintf(stderr,"%s\n",c.error.description.UTF8String);return -1;}
        return c.GPUEndTime-c.GPUStartTime;
    }
}
