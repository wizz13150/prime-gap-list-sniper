#include <cuda_runtime.h>
#include <cstdint>
#include "X26Square.cuh"
namespace x16_prp_detail {
template<int N> __global__ void single26(const uint32_t* input,uint8_t* flags,unsigned count){
    const unsigned i=blockIdx.x*128u+threadIdx.x;
    if(i<count)flags[i]=uint8_t(x26::screen<N>(input+i*N));
}
cudaError_t scalar26(unsigned bits,const uint32_t* input,uint8_t* flags,unsigned count,cudaStream_t stream){
    const unsigned blocks=(count+127u)/128u;
    switch(bits){
    #define X26_ONE(N) case 32*(N):single26<N><<<blocks,128,0,stream>>>(input,flags,count);break
        X26_ONE(16);X26_ONE(24);X26_ONE(32);X26_ONE(40);
    #undef X26_ONE
        default:return cudaErrorInvalidValue;
    }
    return cudaGetLastError();
}
}
