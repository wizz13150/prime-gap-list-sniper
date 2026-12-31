#include <cuda_runtime.h>
#include <cstdint>
#include "X29Square.cuh"
namespace x16_prp_detail {
template<int N> __global__ __launch_bounds__(128,3)
void single29(const uint32_t* __restrict__ input,uint8_t* __restrict__ flags,unsigned count){
    const unsigned i=blockIdx.x*128u+threadIdx.x;
    if(i<count)flags[i]=uint8_t(x29::screen<N>(input+i*N));
}
cudaError_t scalar29(unsigned bits,const uint32_t* input,uint8_t* flags,unsigned count,cudaStream_t stream){
    const unsigned blocks=(count+127u)/128u;
    if(bits==1024u)single29<32><<<blocks,128,0,stream>>>(input,flags,count);
    else if(bits==1280u)single29<40><<<blocks,128,0,stream>>>(input,flags,count);
    else return cudaErrorInvalidValue;
    return cudaGetLastError();
}
}

